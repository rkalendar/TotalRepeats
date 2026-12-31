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
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Queue;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.atomic.AtomicBoolean;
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
 * joined in order into one stream. If the image has a colour the caller did not announce,
 * it is drawn twice: once to collect the colours, once to write the pixels. The drawing buffers of all threads together hold about
 * {@link #BUFFER_PIXELS} pixels, so memory does not grow with the size of the figure, and
 * the file does not depend on the order in which the strips were done.
 *
 * <p>Most strips of the figure of a short sequence are blank. They are neither drawn nor
 * compressed: all blank strips of one size are the same bytes, which are kept for the next.
 */
final class PngWriter {

    /** Draws the image; the clip and the arguments tell which rows are wanted. */
    interface Painter {

        /**
         * Called for several strips at a time, from different threads. It must cover every
         * pixel of the rows: the buffer still holds another strip.
         *
         * @param g      graphics in the coordinates of the whole image
         * @param top    first row wanted
         * @param bottom row after the last one wanted
         */
        void paint(Graphics2D g, int top, int bottom);

        /** Whether the rows are known to be all alike without drawing them; never of the first row of the image. */
        default boolean blank(int top, int bottom) {
            return false;
        }
    }

    /** What is done with the rows [{@code top}, {@code bottom}) of the image, once they are drawn. */
    private interface StripTask<T> {

        /** @param px the pixels of the strip, preceded by the row above it when {@code top > 0}; null = all rows are as that one */
        T run(int[] px, int top, int bottom);
    }

    /** The compressed rows of one strip, with the checksum and the number of the bytes compressed. */
    private record Packed(byte[] data, long adler, long length) {
    }

    /** The strips without a change from row to row, by their size: a kilobyte each. */
    private record Blank(int rowLength, int rows, boolean last) {
    }

    private static final Map<Blank, Packed> BLANK = new ConcurrentHashMap<>();
    private static final int MAX_BLANK = 1000;

    /** Size of the drawing buffers of all threads: 64 MB. */
    private static final int BUFFER_PIXELS = 1 << 24;
    /** Lower strips would cost more than they save: the painter goes through its data for each. */
    private static final int MIN_ROWS = 8;
    private static final int MAX_COLOURS = 256;
    private static final int ADLER_BASE = 65521;
    private static final byte[] SIGNATURE = {(byte) 0x89, 'P', 'N', 'G', '\r', '\n', 0x1A, '\n'};

    private final int w, h, rows;                             // rows in a strip
    private final Painter painter;
    /** Drawing buffers not in use; there are never more than threads. */
    private final Queue<BufferedImage> free = new ConcurrentLinkedQueue<>();

    private PngWriter(int w, int h, int rows, Painter painter) {
        this.w = w;
        this.h = h;
        this.rows = rows;
        this.painter = painter;
    }

    /**
     * @param pixelsPerMeter resolution recorded in the file, for both axes
     * @param painter        draws the image; called for every strip, and must draw the same each time
     * @param colours        the colours the image is expected to have, at most 256; others cost time only
     */
    static void write(int w, int h, int pixelsPerMeter, File file, Painter painter, Color... colours)
            throws IOException {
        final int threads = ForkJoinPool.getCommonPoolParallelism() + 1;
        write(w, h, pixelsPerMeter, file, painter, Math.max(MIN_ROWS, BUFFER_PIXELS / threads / w - 1), colours);
    }

    static void write(int w, int h, int pixelsPerMeter, File file, Painter painter, int stripRows,
            Color... colours) throws IOException {
        new PngWriter(w, h, Math.min(h, stripRows), painter).write(pixelsPerMeter, file, new Palette(colours));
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
            // one zlib stream: its header, the strips, the checksum of all rows
            chunk(out, "IDAT", new byte[]{0x78, (byte) 0x9C});
            long adler = 1;                                   // of no bytes
            for (Packed s : strips) {
                chunk(out, "IDAT", s.data);
                adler = joinAdler(adler, s.adler, s.length);
            }
            byte[] sum = new byte[4];
            putInt(sum, 0, (int) adler);
            chunk(out, "IDAT", sum);
            chunk(out, "IEND", new byte[0]);
        }
    }

    private static int bits(Palette p) {
        return (p == null) ? 24 : p.size <= 2 ? 1 : p.size <= 4 ? 2 : p.size <= 16 ? 4 : 8;
    }

    /** All strips compressed, or null when the palette lacks a colour of the image. */
    private List<Packed> packAll(Palette palette) {
        final AtomicBoolean lacking = new AtomicBoolean();
        List<Packed> strips = forEachStrip((px, top, bottom) -> {
            Packed s = lacking.get() ? null : pack(px, top, bottom, palette, bits(palette));
            if (s == null) {
                lacking.set(true);
            }
            return s;
        });
        return lacking.get() ? null : strips;
    }

    /** Draws the strips on all threads and gives the results of {@code task} from top to bottom. */
    private <T> List<T> forEachStrip(StripTask<T> task) {
        final IntFunction<T> strip = i -> {
            final int top = i * rows, bottom = Math.min(h, top + rows);
            final int first = Math.max(0, top - 1);           // with the row above
            if (top > 0 && painter.blank(first, bottom)) {
                return task.run(null, top, bottom);
            }
            BufferedImage image = free.poll();
            if (image == null) {
                image = new BufferedImage(w, Math.min(h, rows + 1), BufferedImage.TYPE_INT_RGB);
            }
            final int[] px = ((DataBufferInt) image.getRaster().getDataBuffer()).getData();
            Graphics2D g = image.createGraphics();
            g.translate(0, -first);
            painter.paint(g, first, bottom);
            g.dispose();
            T result = task.run(px, top, bottom);
            free.add(image);
            return result;
        };
        return IntStream.range(0, (h + rows - 1) / rows).parallel().mapToObj(strip).toList();
    }

    /** Whether the row at {@code at} equals the one above it. */
    private boolean same(int[] px, int at) {
        return at >= w && Arrays.equals(px, at, at + w, px, at - w, at);
    }

    /** The colours of a strip; more than 256 leave the palette full. */
    private Palette colours(int[] px, int top, int bottom) {
        final Palette p = new Palette();
        int at = (top > 0) ? w : 0;
        for (int y = top; px != null && y < bottom; y++, at += w) {
            if (same(px, at)) {
                continue;
            }
            int last = -1;                                    // no 24-bit colour
            for (int i = at; i < at + w; i++) {
                int rgb = px[i] & 0xFFFFFF;
                if (rgb != last) {
                    if (p.add(rgb) < 0) {
                        return p;
                    }
                    last = rgb;
                }
            }
        }
        return p;
    }

    /**
     * Compresses the rows of a strip; the last strip ends the compressed stream. Null
     * when the palette lacks a colour of the strip.
     */
    private Packed pack(int[] px, int top, int bottom, Palette palette, int bits) {
        final int length = 1 + (int) (((long) w * bits + 7) / 8);               // filter byte + pixels
        final int from = (top > 0) ? w : 0;
        int same = 0;                                         // rows at the beginning as the one above
        while (px != null && same < bottom - top && same(px, from + same * w)) {
            same++;
        }
        if (px == null || same == bottom - top) {
            final Blank size = new Blank(length, bottom - top, bottom == h);
            Packed blank = BLANK.get(size);
            if (blank == null) {
                final byte[] unchanged = unchanged(length);
                blank = compress(size.rows, length, size.last, y -> unchanged);
                if (BLANK.size() < MAX_BLANK) {
                    BLANK.put(size, blank);
                }
            }
            return blank;
        }
        final byte[] row = new byte[length];
        final byte[] unchanged = unchanged(length);
        return compress(bottom - top, length, bottom == h, y -> {
            final int at = from + y * w;
            if (same(px, at)) {
                return unchanged;
            }
            if (palette == null) {
                for (int x = 0; x < w; x++) {
                    putRgb(row, 1 + 3 * x, px[at + x]);
                }
                return row;
            }
            return palette.pack(px, at, w, bits, row) ? row : null;
        });
    }

    /** A row equal to the one above it: filter "Up", all differences 0. */
    private static byte[] unchanged(int length) {
        final byte[] row = new byte[length];
        row[0] = 2;
        return row;
    }

    /** Compresses rows of {@code length} bytes; null as soon as {@code rowAt} gives one. */
    private static Packed compress(int rows, int length, boolean last, IntFunction<byte[]> rowAt) {
        final byte[] buf = new byte[1 << 16];
        final ByteArrayOutputStream out = new ByteArrayOutputStream();
        final Adler32 adler = new Adler32();
        final Deflater deflater = new Deflater(Deflater.DEFAULT_COMPRESSION, true);
        try {
            for (int y = 0; y < rows; y++) {
                final byte[] bytes = rowAt.apply(y);
                if (bytes == null) {
                    return null;
                }
                adler.update(bytes);
                deflater.setInput(bytes);
                while (!deflater.needsInput()) {
                    out.write(buf, 0, deflater.deflate(buf));
                }
            }
            if (last) {
                deflater.finish();
                while (!deflater.finished()) {
                    out.write(buf, 0, deflater.deflate(buf));
                }
            } else {                                          // up to a whole byte, for the next strip
                int n;
                do {
                    n = deflater.deflate(buf, 0, buf.length, Deflater.SYNC_FLUSH);
                    out.write(buf, 0, n);
                } while (n == buf.length);
            }
        } finally {
            deflater.end();
        }
        return new Packed(out.toByteArray(), adler.getValue(), (long) rows * length);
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

        /**
         * Packs one row, leftmost pixel in the high bits, after an unset filter byte.
         * False when a colour is not in the palette, which stays as it is: threads share it.
         */
        boolean pack(int[] px, int at, int w, int bits, byte[] row) {
            int last = -1, index = 0, acc = 0, have = 0, o = 1;
            for (int i = at; i < at + w; i++) {
                int rgb = px[i] & 0xFFFFFF;
                if (rgb != last) {
                    index = slot[slotOf(rgb)] - 1;
                    if (index < 0) {
                        return false;
                    }
                    last = rgb;
                }
                acc = (acc << bits) | index;
                have += bits;
                if (have == 8) {
                    row[o++] = (byte) acc;
                    acc = 0;
                    have = 0;
                }
            }
            if (have > 0) {
                row[o] = (byte) (acc << (8 - have));
            }
            return true;
        }
    }
}
