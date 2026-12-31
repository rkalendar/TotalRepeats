import java.awt.Color;
import java.awt.Font;
import java.awt.Graphics2D;
import java.awt.GraphicsEnvironment;
import java.awt.image.BufferedImage;
import java.awt.image.DataBufferInt;
import java.io.ByteArrayOutputStream;
import java.io.File;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.Arrays;
import java.util.Random;
import java.util.concurrent.CyclicBarrier;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.zip.CRC32;
import java.util.zip.Inflater;
import javax.imageio.ImageIO;

/** The PNG writer of the figures, read back with the JDK's own PNG reader. */
final class PngWriterTest {

    private PngWriterTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("PngWriter");
        firstUseOfFonts();
        blankStrips();
        File file = File.createTempFile("totalrepeats", ".png");
        try {
            Random rnd = new Random(9);
            // every bit depth and the step from palette to 24-bit colour
            int[] colours = {1, 2, 3, 4, 5, 16, 17, 256, 257, 3000};
            int[] depth = {1, 1, 2, 2, 4, 4, 8, 8, 24, 24};
            boolean sound = true;
            for (int t = 0; t < colours.length; t++) {
                BufferedImage image = image(rnd, 131, 60, colours[t]);
                write(image, file, 1 + t * 7);      // strips of 1, 8, 15 ... 64 rows
                BufferedImage back = ImageIO.read(file);
                TestRunner.eq(colours[t] + " colours: pixels read back", 0, differing(image, back));
                TestRunner.eq(colours[t] + " colours: bits per pixel", depth[t], back.getColorModel().getPixelSize());
                sound &= sound(file);
            }
            TestRunner.ok("the compressed data and its checksum are sound at every depth", sound);

            // colours announced by the caller: all of them, and one too few
            BufferedImage image = image(rnd, 131, 60, 6);
            Color[] known = new Color[6];
            for (int i = 0; i < known.length; i++) {
                known[i] = new Color(i * 5003 + 77);
            }
            int[] calls = {0, 0};
            for (int t = 0; t < 2; t++) {
                AtomicInteger n = new AtomicInteger();
                PngWriter.write(131, 60, 47244, file, (g, top, bottom) -> {
                    n.incrementAndGet();
                    g.drawImage(image, 0, 0, null);
                }, 7, Arrays.copyOf(known, 6 - t));
                calls[t] = n.get();
                TestRunner.eq((6 - t) + " of 6 colours announced: pixels read back", 0, differing(image, ImageIO.read(file)));
                sound &= sound(file);
            }
            TestRunner.eq("with all colours announced each strip is drawn once", 9, calls[0]);
            TestRunner.ok("both files are sound", sound);

            BufferedImage dot = image(rnd, 1, 1, 1);
            write(dot, file, 5);
            TestRunner.eq("a single pixel", 0, differing(dot, ImageIO.read(file)));

            byte[] b = Files.readAllBytes(file.toPath());
            int at = new String(b, StandardCharsets.ISO_8859_1).indexOf("pHYs") + 4;
            TestRunner.eq("resolution, 1200 dpi in pixels per metre", 47244, ByteBuffer.wrap(b).getInt(at));
            TestRunner.eq("resolution unit is the metre", 1, (int) b[at + 8]);
        } finally {
            Files.deleteIfExists(file.toPath());
        }
    }

    /** Strips known to be blank are not drawn; the file is the same to the byte. */
    private static void blankStrips() throws Exception {
        File drawn = File.createTempFile("totalrepeats", ".png");
        File known = File.createTempFile("totalrepeats", ".png");
        try {
            int differing = 0;
            int calls = 0;
            AtomicInteger n = new AtomicInteger();
            int[] colours = {2, 6, 40, 700};                  // 1, 4, 8 and 24 bits per pixel
            for (int t = 0; t < 24; t++) {
                BufferedImage image = new BufferedImage(90 + t, 200, BufferedImage.TYPE_INT_RGB);
                Graphics2D g = image.createGraphics();
                g.setColor(Color.WHITE);
                g.fillRect(0, 0, 200, 200);
                g.drawImage(image(new Random(t), 60, 20, colours[t % 4]), 5, 3, null);
                g.setColor(Color.WHITE);
                g.fillRect(0, 22, 200, 1);
                if (t % 3 > 0) {
                    g.setColor(Color.BLACK);
                    g.drawLine(9, 100 * (t % 3) - 1, 50, 100 * (t % 3) - 1);     // the last row of a strip, or of the image
                }
                g.dispose();
                int line = t % 3 > 0 ? 100 * (t % 3) - 1 : -9;
                write(image, drawn, 20);
                PngWriter.write(image.getWidth(), 200, 47244, known, new PngWriter.Painter() {
                    @Override
                    public void paint(Graphics2D to, int top, int bottom) {
                        n.incrementAndGet();
                        to.drawImage(image, 0, 0, null);
                    }

                    @Override
                    public boolean blank(int top, int bottom) {
                        return top >= 22 && (line < top || line >= bottom);
                    }
                }, 20);
                differing += Arrays.equals(Files.readAllBytes(drawn.toPath()), Files.readAllBytes(known.toPath())) ? 0 : 1;
                differing += differing(image, ImageIO.read(known));
            }
            calls = n.get();
            TestRunner.eq("strips known to be blank: the same files", 0, differing);
            TestRunner.ok("most strips were not drawn: " + calls + " of 480 were", calls < 200);
        } finally {
            Files.deleteIfExists(drawn.toPath());
            Files.deleteIfExists(known.toPath());
        }
    }

    private static void write(BufferedImage image, File file, int stripRows) throws java.io.IOException {
        PngWriter.write(image.getWidth(), image.getHeight(), 47244, file,
                (g, top, bottom) -> g.drawImage(image, 0, 0, null), stripRows);
    }

    /** Whether the image data of the file is one complete zlib stream, with the right checksum, of all rows. */
    private static boolean sound(File file) throws Exception {
        ByteBuffer b = ByteBuffer.wrap(Files.readAllBytes(file.toPath())).position(8);
        ByteArrayOutputStream data = new ByteArrayOutputStream();
        long expected = 0;
        while (b.hasRemaining()) {
            byte[] chunk = new byte[b.getInt()], name = new byte[4];
            b.get(name).get(chunk);
            CRC32 crc = new CRC32();
            crc.update(name);
            crc.update(chunk);
            if ((int) crc.getValue() != b.getInt()) {
                return false;
            }
            switch (new String(name, StandardCharsets.US_ASCII)) {
                case "IHDR" -> {
                    int bits = chunk[8] * (chunk[9] == 2 ? 3 : 1);
                    ByteBuffer size = ByteBuffer.wrap(chunk);
                    int w = size.getInt(), h = size.getInt();
                    expected = h * (1 + (w * (long) bits + 7) / 8);
                }
                case "IDAT" -> data.write(chunk);
                default -> {
                }
            }
        }
        Inflater inflater = new Inflater();                   // throws on a wrong checksum
        try {
            inflater.setInput(data.toByteArray());
            byte[] buf = new byte[1 << 16];
            while (!inflater.finished() && inflater.inflate(buf) > 0) {
            }
            return inflater.finished() && inflater.getRemaining() == 0 && inflater.getBytesWritten() == expected;
        } finally {
            inflater.end();
        }
    }

    /** Exactly {@code colours} colours; every third row repeats the one above. */
    private static BufferedImage image(Random rnd, int w, int h, int colours) {
        BufferedImage image = new BufferedImage(w, h, BufferedImage.TYPE_INT_RGB);
        int next = 0;
        for (int y = 0; y < h; y++) {
            for (int x = 0; x < w; x++) {
                int c = (next < colours) ? next++ : rnd.nextInt(colours);
                image.setRGB(x, y, (y % 3 == 2) ? image.getRGB(x, y - 1) : c * 5003 + 77);
                if (y % 3 == 2 && next < colours) {
                    next--;                     // this colour was not drawn
                }
            }
        }
        return image;
    }

    private static int differing(BufferedImage a, BufferedImage b) {
        if (a.getWidth() != b.getWidth() || a.getHeight() != b.getHeight()) {
            return -1;
        }
        int n = 0;
        for (int y = 0; y < a.getHeight(); y++) {
            for (int x = 0; x < a.getWidth(); x++) {
                n += (a.getRGB(x, y) == b.getRGB(x, y)) ? 0 : 1;
            }
        }
        return n;
    }

    /**
     * Regression: labels of 4.8.1 were now and then drawn as empty boxes, because several
     * threads were the first to use the font. It happened with one font of some 250, so many are tried.
     */
    private static void firstUseOfFonts() throws Exception {
        String[] names = GraphicsEnvironment.getLocalGraphicsEnvironment().getAvailableFontFamilyNames();
        final int fonts = Math.min(200, names.length), threads = 8;
        CyclicBarrier start = new CyclicBarrier(threads);
        int[][][] drawn = new int[fonts][threads][];
        Thread[] thread = new Thread[threads];
        for (int f = 0; f < fonts; f++) {
            final int[][] out = drawn[f];
            final Font font = new Font(names[f], Font.PLAIN, 13);
            RepeatFigure.makeReady(font, "0123456789");
            for (int t = 0; t < threads; t++) {
                final int own = t;
                thread[t] = new Thread(() -> {
                    try {
                        start.await();
                    } catch (Exception e) {
                        throw new IllegalStateException(e);
                    }
                    out[own] = digits(font);
                });
                thread[t].start();
            }
            for (Thread t : thread) {
                t.join();
            }
        }
        int wrong = 0;
        for (int f = 0; f < fonts; f++) {
            int[] want = digits(new Font(names[f], Font.PLAIN, 13));
            for (int[] got : drawn[f]) {
                wrong += Arrays.equals(want, got) ? 0 : 1;
            }
        }
        TestRunner.eq("a font that was made ready is drawn right by all threads", 0, wrong);
    }

    private static int[] digits(Font font) {
        BufferedImage image = new BufferedImage(160, 30, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = image.createGraphics();
        g.setFont(font);
        g.drawString("0123456789", 5, 20);
        g.dispose();
        return ((DataBufferInt) image.getRaster().getDataBuffer()).getData();
    }
}

