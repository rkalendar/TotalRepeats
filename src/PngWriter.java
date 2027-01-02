import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.image.BufferedImage;
import java.awt.image.DataBufferInt;
import java.io.BufferedOutputStream;
import java.io.ByteArrayOutputStream;
import java.io.DataOutputStream;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.List;
import java.util.Queue;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicReferenceArray;
import java.util.function.IntFunction;
import java.util.stream.IntStream;
import java.util.zip.Adler32;
import java.util.zip.CRC32;
import java.util.zip.Deflater;

/**
 * Lossless PNG writer for the repeat figures: very wide drawings in a handful of
 * flat colours, where most rows repeat the row above.
 *
 * <p>The general writer of {@code javax.imageio} tries all five row filters on three
 * bytes per pixel, which took seconds per figure. Here an image of at most 256
 * colours is stored with a palette, at 1, 2, 4 or 8 bits per pixel, and a row equal to
 * the one above it is stored as "no difference" without looking at its pixels. An
 * image of more colours is stored as plain 24-bit RGB. The decoded pixels are the same.
 *
 * <p>The image never exists as a whole. It is drawn in horizontal strips. The strips are
 * independent, each is drawn and compressed by one thread, and the compressed strips are
 * joined in order into one stream. A strip itself is drawn in tiles of a few rows, so that the
 * pixels, four bytes each, stay in the cache of the processor; what is kept of a tile are its
 * pixels as they are stored, half a byte each in our figures. If the image has a colour the caller
 * did not announce, it is drawn twice: once to collect the colours, once to write the pixels.
 * Memory does not grow with the size of the figure, and the file does not depend on the
 * order in which the strips were done.
 *
 * <p>Most rows of the figure of a short sequence are blank. The painter tells which, and they
 * are neither drawn nor compared; {@link BlankRows} has the compressed bytes for any number of them.
 */
final class PngWriter {

    /** Draws the image; the clip and the arguments tell which rows are wanted. */
    interface Painter {

        /**
         * Called for several tiles at a time, from different threads. It must cover every
         * pixel of the tile: the buffer still holds another one. What it draws elsewhere is lost.
         *
         * @param g      graphics in the coordinates of the whole image
         * @param left   first column wanted
         * @param top    first row wanted
         * @param right  column after the last one wanted
         * @param bottom row after the last one wanted
         */
        void paint(Graphics2D g, int left, int top, int right, int bottom);

        /** The rows, of {@code h}, that may differ from the row above them. The others are not drawn, but for the first. */
        default BitSet changing(int h) {
            final BitSet all = new BitSet(h);
            all.set(0, h);
            return all;
        }
    }

    /** What is done with the rows [{@code top}, {@code bottom}) of the image, of which some may change. */
    private interface Rows<T> {

        /** @param b for the drawing; null = none of them changes */
        T run(Buffer b, int top, int bottom);
    }

    /** What is done with a tile once it is drawn. */
    private interface TileTask {

        /** @param px its pixels, {@link #stride} in a row; false when the other tiles are not needed any more */
        boolean run(int[] px, int left, int right);
    }

    /** What a thread needs to draw and compress some rows. */
    private final class Buffer {

        /** A tile, with the row above it. */
        private final BufferedImage image = new BufferedImage(stride, Math.min(h, BAND + 1), BufferedImage.TYPE_INT_RGB);
        /** The rows of a band as they are stored, with the filter byte, and the row above them. */
        private byte[] packed = new byte[0];
        private final Deflater deflater = new Deflater(Deflater.DEFAULT_COMPRESSION, true);
        private final byte[] bytes = new byte[1 << 13];

        /** Draws the rows [{@code first}, {@code bottom}) tile by tile; false when {@code task} stopped it. */
        boolean draw(int first, int bottom, TileTask task) {
            final int[] px = ((DataBufferInt) image.getRaster().getDataBuffer()).getData();
            for (int left = 0; left < w; left += stride) {
                final int right = Math.min(w, left + stride);
                final Graphics2D g = image.createGraphics();
                g.translate(-left, -first);
                painter.paint(g, left, first, right, bottom);
                g.dispose();
                if (!task.run(px, left, right)) {
                    return false;
                }
            }
            return true;
        }

        /** Takes what the deflater has for now into {@code out}. */
        void drain(ByteArrayOutputStream out, int flush) {
            int n;
            do {
                n = deflater.deflate(bytes, 0, bytes.length, flush);
                out.write(bytes, 0, n);
            } while (n == bytes.length);
        }
    }

    /** Some compressed rows, with the checksum and the number of the bytes compressed. */
    private record Packed(byte[] data, long adler, long length) {

        static final Packed NOTHING = new Packed(new byte[0], 1, 0);

        /** All in one. */
        static Packed join(List<Packed> pieces) {
            final ByteArrayOutputStream data = new ByteArrayOutputStream(pieces.stream().mapToInt(p -> p.data.length).sum());
            long adler = NOTHING.adler, length = 0;
            for (Packed p : pieces) {
                data.writeBytes(p.data);
                adler = joinAdler(adler, p.adler, p.length);
                length += p.length;
            }
            return new Packed(data.toByteArray(), adler, length);
        }
    }

    /** Pixels of the strips that all threads together are at. */
    private static final int BUFFER_PIXELS = 1 << 24;
    /** Columns of a tile, about, and its rows: a quarter of a megabyte. */
    private static final int TILE = 1 << 11, BAND = 35;
    /** From so many blank rows on, a block of their own is smaller or faster than to go on with the one begun. */
    private static final int MIN_BLANK = 32;
    /** Lower strips would cost more than they save: the painter goes through its data for each. */
    private static final int MIN_ROWS = 8;
    private static final int MAX_COLOURS = 256;
    private static final int ADLER_BASE = 65521;
    private static final byte[] SIGNATURE = {(byte) 0x89, 'P', 'N', 'G', '\r', '\n', 0x1A, '\n'};

    private final int w, h, rows;                             // rows in a strip
    private final int stride;                                 // pixels in a row of a tile, a multiple of 8 if there are several
    private final Painter painter;
    private final BitSet changing;                            // the rows to be drawn
    /** Buffers not in use; there are never more than threads. */
    private final Queue<Buffer> free = new ConcurrentLinkedQueue<>();

    private PngWriter(int w, int h, int rows, Painter painter) {
        this.w = w;
        this.h = h;
        this.rows = rows;
        final int tiles = Math.max(1, (w + TILE / 2) / TILE);
        this.stride = Math.min(w, ((w + tiles - 1) / tiles + 7) & ~7);
        this.painter = painter;
        this.changing = painter.changing(h);
        changing.set(0);
        changing.clear(h, Math.max(h, changing.length()));
    }

    /**
     * @param pixelsPerMeter resolution recorded in the file, for both axes
     * @param painter        draws the image; called for every tile, and must draw the same each time
     * @param colours        the colours the image is expected to have, at most 256; others cost time only
     */
    static void write(int w, int h, int pixelsPerMeter, File file, Painter painter, Color... colours)
            throws IOException {
        final int threads = ForkJoinPool.getCommonPoolParallelism() + 1;
        write(w, h, pixelsPerMeter, file, painter, Math.max(MIN_ROWS, BUFFER_PIXELS / threads / w - 1), colours);
    }

    static void write(int w, int h, int pixelsPerMeter, File file, Painter painter, int stripRows,
            Color... colours) throws IOException {
        final PngWriter writer = new PngWriter(w, h, Math.min(h, stripRows), painter);
        try {
            writer.write(pixelsPerMeter, file, new Palette(colours));
        } finally {
            writer.free.forEach(b -> b.deflater.end());
        }
    }

    private void write(int pixelsPerMeter, File file, Palette expected) throws IOException {
        Palette palette = expected;
        List<Packed> strips = (palette.size == 0) ? null : packAll(palette);
        if (strips == null) {                                 // other colours than expected
            palette = Palette.join(forEachStrip(this::colours));
            strips = packAll(palette);
        }
        final int bits = bits(palette);

        try (DataOutputStream out = new DataOutputStream(
                new BufferedOutputStream(new FileOutputStream(file), 1 << 16))) {
            out.write(SIGNATURE);
            byte[] ihdr = new byte[13];
            putInt(ihdr, 0, w);
            putInt(ihdr, 4, h);
            ihdr[8] = (byte) (palette == null ? 8 : bits);
            ihdr[9] = (byte) (palette == null ? 2 : 3);       // colour type: RGB or palette
            chunk(out, "IHDR", ihdr);
            byte[] phys = new byte[9];
            putInt(phys, 0, pixelsPerMeter);
            putInt(phys, 4, pixelsPerMeter);
            phys[8] = 1;                                      // unit: metre
            chunk(out, "pHYs", phys);
            if (palette != null) {
                byte[] plte = new byte[3 * palette.size];
                for (int i = 0; i < palette.size; i++) {
                    putRgb(plte, 3 * i, palette.colour[i]);
                }
                chunk(out, "PLTE", plte);
            }
            // one zlib stream: its header, the strips, an empty last block, the checksum of all rows
            chunk(out, "IDAT", new byte[]{0x78, (byte) 0x9C});
            long adler = Packed.NOTHING.adler;
            for (Packed s : strips) {
                chunk(out, "IDAT", s.data);
                adler = joinAdler(adler, s.adler, s.length);
            }
            byte[] end = {3, 0, 0, 0, 0, 0};
            putInt(end, 2, (int) adler);
            chunk(out, "IDAT", end);
            chunk(out, "IEND", new byte[0]);
        }
    }

    private static int bits(Palette p) {
        return (p == null) ? 24 : p.size <= 2 ? 1 : p.size <= 4 ? 2 : p.size <= 16 ? 4 : 8;
    }

    /** All strips compressed, or null when the palette lacks a colour of the image. */
    private List<Packed> packAll(Palette palette) {
        final AtomicBoolean lacking = new AtomicBoolean();
        List<Packed> strips = forEachStrip((b, top, bottom) -> {
            Packed s = lacking.get() ? null : pack(b, top, bottom, palette, bits(palette));
            if (s == null) {
                lacking.set(true);
            }
            return s;
        });
        return lacking.get() ? null : strips;
    }

    /**
     * Draws the strips on all threads and gives the results of {@code task} from top to bottom. The threads
     * take them one by one: the largest families are all at one end of the figure, and their strips take longest.
     */
    private <T> List<T> forEachStrip(Rows<T> task) {
        final IntFunction<T> strip = i -> {
            final int top = i * rows, bottom = Math.min(h, top + rows);
            if (nextChanging(top, bottom) == bottom) {
                return task.run(null, top, bottom);
            }
            Buffer b = free.poll();
            if (b == null) {
                b = new Buffer();
            }
            T result = task.run(b, top, bottom);
            free.add(b);
            return result;
        };
        final AtomicReferenceArray<T> results = new AtomicReferenceArray<>((h + rows - 1) / rows);
        SequencesClustering.forEachInTurn(results.length(), i -> results.setPlain(i, strip.apply(i)));
        return IntStream.range(0, results.length()).mapToObj(results::getPlain).toList();
    }

    /** The first row from {@code y} on that may differ from the one above it; {@code bottom} if none above that does. */
    private int nextChanging(int y, int bottom) {
        final int next = changing.nextSetBit(y);
        return (next < 0) ? bottom : Math.min(next, bottom);
    }

    /** The end of the rows that are drawn together with {@code y}. */
    private int endOfBand(int y, int bottom) {
        return Math.min(Math.min(y + BAND, bottom), changing.nextClearBit(y));
    }

    /** Whether the {@code n} pixels at {@code at}, in a row of a tile, equal those above them. */
    private boolean same(int[] px, int at, int n) {
        return at >= stride && Arrays.equals(px, at, at + n, px, at - stride, at - stride + n);
    }

    /** The colours of a strip; more than 256 leave the palette full. */
    private Palette colours(Buffer b, int top, int bottom) {
        final Palette p = new Palette();
        for (int y = nextChanging(top, bottom), end; y < bottom && !p.full; y = nextChanging(end, bottom)) {
            end = endOfBand(y, bottom);
            final int from = y, first = Math.max(0, y - 1), to = end;       // with the row above
            b.draw(first, to, (px, left, right) -> {
                for (int i = from; i < to; i++) {
                    final int at = (i - first) * stride;
                    if (!same(px, at, right - left) && !p.addAll(px, at, right - left)) {
                        return false;
                    }
                }
                return true;
            });
        }
        return p;
    }

    /** Compresses the rows of a strip. Null when the palette lacks a colour of the strip. */
    private Packed pack(Buffer b, int top, int bottom, Palette palette, int bits) {
        final int length = 1 + (int) (((long) w * bits + 7) / 8);           // filter byte + pixels
        final byte[] unchanged = new byte[b == null ? 0 : length];
        final List<Packed> pieces = new ArrayList<>();
        final ByteArrayOutputStream out = new ByteArrayOutputStream();
        final Adler32 adler = new Adler32();
        int start = top, done = top;                                        // of the rows in the deflater
        while (true) {
            final int y = nextChanging(done, bottom);
            if (y - done >= MIN_BLANK || y == bottom) {
                if (done > start) {
                    b.drain(out, Deflater.SYNC_FLUSH);                      // up to a whole byte, for what follows
                    pieces.add(new Packed(out.toByteArray(), adler.getValue(), (long) (done - start) * length));
                    b.deflater.reset();
                    out.reset();
                    adler.reset();
                }
                if (y > done) {
                    pieces.add(new Packed(BlankRows.compressed(length, y - done), BlankRows.adler(length, y - done), (long) (y - done) * length));
                }
                if (y == bottom) {
                    return Packed.join(pieces);
                }
                start = done = y;
            }
            final int end = endOfBand(y, bottom), first = Math.max(0, y - 1);
            final BitSet changed = packRows(b, first, end, palette, bits, length);
            if (changed == null) {
                b.deflater.reset();
                return null;
            }
            unchanged[0] = 2;                                               // filter "Up", and all differences are 0
            for (; done < end; done++) {
                final boolean own = done >= y && changed.get(done - first);
                final byte[] row = own ? b.packed : unchanged;
                final int at = own ? (done - first) * length : 0;
                adler.update(row, at, length);
                b.deflater.setInput(row, at, length);
                b.drain(out, Deflater.NO_FLUSH);
            }
        }
    }

    /** Draws the rows [{@code first}, {@code bottom}) as they are stored. The result are those not like the one above, counted from {@code first}. */
    private BitSet packRows(Buffer b, int first, int bottom, Palette palette, int bits, int length) {
        if (b.packed.length < (long) (bottom - first) * length) {
            b.packed = new byte[Math.multiplyExact(Math.min(h, BAND + 1), length)];
        }
        final byte[] packed = b.packed;
        final BitSet changed = new BitSet(bottom - first);
        final boolean known = b.draw(first, bottom, (px, left, right) -> {
            final int n = right - left;
            int at = 0, to = 1 + left / 8 * bits;                           // the tiles begin with whole bytes
            for (int y = first; y < bottom; y++, at += stride, to += length) {
                if (same(px, at, n)) {
                    System.arraycopy(packed, to - length, packed, to, (n * bits + 7) / 8);
                    continue;
                }
                changed.set(y - first);
                packed[(y - first) * length] = 0;                           // no filter
                if (palette == null) {
                    for (int x = 0; x < n; x++) {
                        putRgb(packed, to + 3 * x, px[at + x]);
                    }
                } else if (!palette.pack(px, at, n, bits, packed, to)) {
                    return false;
                }
            }
            return true;
        });
        return known ? changed : null;
    }

    /** The Adler-32 checksum of two pieces of data in a row, the second of {@code length} bytes. */
    static long joinAdler(long first, long second, long length) {
        final long a = first & 0xFFFF, b = first >>> 16;
        final long sumA = (a + (second & 0xFFFF) + ADLER_BASE - 1) % ADLER_BASE;
        final long n = length % ADLER_BASE;
        final long sumB = (b + (second >>> 16) + n * (a + ADLER_BASE - 1)) % ADLER_BASE;
        return sumB << 16 | sumA;
    }

    private static void chunk(DataOutputStream out, String type, byte[] data) throws IOException {
        byte[] name = type.getBytes(StandardCharsets.US_ASCII);
        CRC32 crc = new CRC32();
        crc.update(name);
        crc.update(data);
        out.writeInt(data.length);
        out.write(name);
        out.write(data);
        out.writeInt((int) crc.getValue());
    }

    private static void putInt(byte[] b, int at, int v) {
        b[at] = (byte) (v >>> 24);
        b[at + 1] = (byte) (v >>> 16);
        b[at + 2] = (byte) (v >>> 8);
        b[at + 3] = (byte) v;
    }

    private static void putRgb(byte[] b, int at, int rgb) {
        b[at] = (byte) (rgb >>> 16);
        b[at + 1] = (byte) (rgb >>> 8);
        b[at + 2] = (byte) rgb;
    }

    /** The distinct colours of an image, in order of appearance, with a small hash index. */
    private static final class Palette {

        private static final int SLOTS = 1024;                // at most a quarter full
        private final int[] colour = new int[MAX_COLOURS];
        private final int[] slot = new int[SLOTS];            // palette index + 1, 0 = free
        private int size;
        private boolean full;                                 // a colour found no place

        Palette(Color... colours) {
            for (Color c : colours) {
                add(c.getRGB() & 0xFFFFFF);
            }
        }

        /** The palette of the image from those of its strips, or null when it has more than 256 colours. */
        static Palette join(List<Palette> strips) {
            final Palette p = new Palette();
            for (Palette s : strips) {
                for (int i = 0; i < s.size; i++) {
                    p.add(s.colour[i]);
                }
                if (s.full || p.full) {
                    return null;
                }
            }
            return p;
        }

        /** The slot of a colour, or the free one where it belongs. */
        private int slotOf(int rgb) {
            int s = (rgb * 0x9E3779B9) >>> 22;
            while (slot[s] != 0 && colour[slot[s] - 1] != rgb) {
                s = (s + 1) & (SLOTS - 1);
            }
            return s;
        }

        /** Index of a colour, added if new; -1 when the palette is full. */
        private int add(int rgb) {
            final int s = slotOf(rgb);
            if (slot[s] != 0) {
                return slot[s] - 1;
            }
            if (size == MAX_COLOURS) {
                full = true;
                return -1;
            }
            colour[size++] = rgb;
            slot[s] = size;
            return size - 1;
        }

        /** Adds the colours of {@code n} pixels; false when there is no place for one. */
        private boolean addAll(int[] px, int at, int n) {
            int last = -1;                                    // no 24-bit colour
            for (int i = at; i < at + n; i++) {
                final int rgb = px[i] & 0xFFFFFF;
                if (rgb != last && add(rgb) < 0) {
                    return false;
                }
                last = rgb;
            }
            return true;
        }

        /**
         * Packs {@code n} pixels of a row, the leftmost in the high bits, into the bytes from {@code to} on.
         * False when a colour is not in the palette, which stays as it is: threads share it.
         */
        private boolean pack(int[] px, int at, int n, int bits, byte[] row, int to) {
            final int end = at + n;
            int o = to, acc = 0, have = 0;                    // bits of the byte begun
            for (int i = at; i < end;) {
                final int index = slot[slotOf(px[i] & 0xFFFFFF)] - 1;
                if (index < 0) {
                    return false;
                }
                // the pixels as far as each is like the one before it, most often thousands
                final int other = Arrays.mismatch(px, i + 1, end, px, i, end - 1);
                final int stop = (other < 0) ? end : i + 1 + other;
                for (; i < stop && have > 0; i++, have = (have + bits) & 7) {
                    acc = (acc << bits) | index;
                    if (have + bits == 8) {
                        row[o++] = (byte) acc;
                    }
                }
                final int whole = (stop - i) * bits / 8;
                Arrays.fill(row, o, o + whole, (byte) (index * (0xFF / ((1 << bits) - 1))));
                o += whole;
                for (i += whole * 8 / bits; i < stop; i++, have += bits) {
                    acc = (acc << bits) | index;
                }
            }
            if (have > 0) {
                row[o] = (byte) (acc << (8 - have));
            }
            return true;
        }
    }
}
