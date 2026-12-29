import java.awt.Graphics2D;
import java.awt.image.BufferedImage;
import java.awt.image.DataBufferInt;
import java.io.BufferedOutputStream;
import java.io.DataOutputStream;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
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
 * <p>The image never exists as a whole. It is drawn in horizontal strips of at most
 * {@link #STRIP_PIXELS} pixels, twice: once to collect the colours, once to write
 * the pixels. Memory therefore does not grow with the size of the figure.
 */
final class PngWriter {

    /** Draws the image; the clip and the arguments tell which rows are wanted. */
    interface Painter {

        /**
         * @param g      graphics in the coordinates of the whole image
         * @param top    first row wanted
         * @param bottom row after the last one wanted
         */
        void paint(Graphics2D g, int top, int bottom);
    }

    private interface RowVisitor {

        /** @param same the row equals the one above it; returns false to stop */
        boolean row(int[] px, int at, boolean same) throws IOException;
    }

    /** Size of the drawing buffer: 32 MB. */
    static final int STRIP_PIXELS = 1 << 23;
    private static final int MAX_COLOURS = 256;
    private static final byte[] SIGNATURE = {(byte) 0x89, 'P', 'N', 'G', '\r', '\n', 0x1A, '\n'};

    private PngWriter() {
    }

    /**
     * @param pixelsPerMeter resolution recorded in the file, for both axes
     * @param painter        draws the image; called for every strip, and must draw the same each time
     */
    static void write(int w, int h, int pixelsPerMeter, File file, Painter painter) throws IOException {
        write(w, h, pixelsPerMeter, file, painter, Math.max(1, STRIP_PIXELS / w));
    }

    static void write(int w, int h, int pixelsPerMeter, File file, Painter painter, int stripRows)
            throws IOException {
        final BufferedImage strip = new BufferedImage(w, Math.min(h, stripRows), BufferedImage.TYPE_INT_RGB);
        final Palette palette = Palette.of(strip, h, painter);
        final int bits = (palette == null) ? 24
                : palette.size <= 2 ? 1 : palette.size <= 4 ? 2 : palette.size <= 16 ? 4 : 8;

        try (DataOutputStream out = new DataOutputStream(
                new BufferedOutputStream(new FileOutputStream(file), 1 << 16))) {
            out.write(SIGNATURE);
            byte[] ihdr = new byte[13];
            putInt(ihdr, 0, w);
            putInt(ihdr, 4, h);
            ihdr[8] = (byte) (palette == null ? 8 : bits);
            ihdr[9] = (byte) (palette == null ? 2 : 3);       // colour type: RGB or palette
            chunk(out, "IHDR", ihdr, ihdr.length);
            byte[] phys = new byte[9];
            putInt(phys, 0, pixelsPerMeter);
            putInt(phys, 4, pixelsPerMeter);
            phys[8] = 1;                                      // unit: metre
            chunk(out, "pHYs", phys, phys.length);
            if (palette != null) {
                byte[] plte = new byte[3 * palette.size];
                for (int i = 0; i < palette.size; i++) {
                    putRgb(plte, 3 * i, palette.colour[i]);
                }
                chunk(out, "PLTE", plte, plte.length);
            }
            writePixels(out, strip, h, painter, palette, bits);
            chunk(out, "IEND", new byte[0], 0);
        }
    }

    /** Draws the image strip by strip and hands over its rows from top to bottom. */
    private static void forEachRow(BufferedImage strip, int h, Painter painter, RowVisitor visitor)
            throws IOException {
        final int w = strip.getWidth(), rows = strip.getHeight();
        final int[] px = ((DataBufferInt) strip.getRaster().getDataBuffer()).getData();
        final int[] above = new int[w];                       // last row of the previous strip
        for (int top = 0; top < h; top += rows) {
            final int n = Math.min(rows, h - top);
            if (top > 0) {
                System.arraycopy(px, (rows - 1) * w, above, 0, w);
            }
            Arrays.fill(px, 0);
            Graphics2D g = strip.createGraphics();
            g.translate(0, -top);
            painter.paint(g, top, top + n);
            g.dispose();
            for (int y = 0; y < n; y++) {
                final int at = y * w;
                final boolean same = (y > 0) ? Arrays.equals(px, at, at + w, px, at - w, at)
                        : top > 0 && Arrays.equals(px, 0, w, above, 0, w);
                if (!visitor.row(px, at, same)) {
                    return;
                }
            }
        }
    }

    private static void writePixels(DataOutputStream out, BufferedImage strip, int h, Painter painter,
            Palette palette, int bits) throws IOException {
        final int w = strip.getWidth();
        final byte[] row = new byte[1 + (int) (((long) w * bits + 7) / 8)];     // filter byte + pixels
        final byte[] unchanged = new byte[row.length];
        unchanged[0] = 2;                                     // filter "Up", all differences 0
        final byte[] buf = new byte[1 << 16];
        final Deflater deflater = new Deflater();
        try {
            forEachRow(strip, h, painter, (px, at, same) -> {
                if (same) {
                    deflater.setInput(unchanged);
                } else {
                    if (palette == null) {
                        for (int x = 0; x < w; x++) {
                            putRgb(row, 1 + 3 * x, px[at + x]);
                        }
                    } else {
                        palette.pack(px, at, w, bits, row);
                    }
                    deflater.setInput(row);
                }
                while (!deflater.needsInput()) {
                    drain(out, deflater, buf);
                }
                return true;
            });
            deflater.finish();
            while (!deflater.finished()) {
                drain(out, deflater, buf);
            }
        } finally {
            deflater.end();
        }
    }

    private static void drain(DataOutputStream out, Deflater deflater, byte[] buf) throws IOException {
        int n = deflater.deflate(buf);
        if (n > 0) {
            chunk(out, "IDAT", buf, n);
        }
    }

    private static void chunk(DataOutputStream out, String type, byte[] data, int n) throws IOException {
        byte[] name = type.getBytes(StandardCharsets.US_ASCII);
        CRC32 crc = new CRC32();
        crc.update(name);
        crc.update(data, 0, n);
        out.writeInt(n);
        out.write(name);
        out.write(data, 0, n);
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

        /** The palette of the image, or null when it has more than 256 colours. */
        static Palette of(BufferedImage strip, int h, Painter painter) throws IOException {
            final int w = strip.getWidth();
            final Palette p = new Palette();
            final boolean[] full = {false};
            forEachRow(strip, h, painter, (px, at, same) -> {
                if (same) {
                    return true;
                }
                int last = -1;                                // no 24-bit colour
                for (int i = at; i < at + w; i++) {
                    int rgb = px[i] & 0xFFFFFF;
                    if (rgb != last) {
                        if (p.indexOf(rgb) < 0) {
                            full[0] = true;
                            return false;
                        }
                        last = rgb;
                    }
                }
                return true;
            });
            return full[0] ? null : p;
        }

        /** Index of a colour, added if new; -1 when the palette is full. */
        private int indexOf(int rgb) {
            int s = (rgb * 0x9E3779B9) >>> 22;
            while (slot[s] != 0) {
                if (colour[slot[s] - 1] == rgb) {
                    return slot[s] - 1;
                }
                s = (s + 1) & (SLOTS - 1);
            }
            if (size == MAX_COLOURS) {
                return -1;
            }
            colour[size++] = rgb;
            slot[s] = size;
            return size - 1;
        }

        /** Packs one row, leftmost pixel in the high bits, after an unset filter byte. */
        void pack(int[] px, int at, int w, int bits, byte[] row) {
            int last = -1, index = 0, acc = 0, have = 0, o = 1;
            for (int i = at; i < at + w; i++) {
                int rgb = px[i] & 0xFFFFFF;
                if (rgb != last) {
                    index = indexOf(rgb);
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
        }
    }
}
