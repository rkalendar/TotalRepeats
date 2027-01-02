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
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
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
        blankRows();
        wideImages();
        figureInTiles();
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
                PngWriter.write(131, 60, 47244, file, (g, left, top, right, bottom) -> {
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

    /** Images wider than the tiles in which they are drawn, whose painter draws what it is asked for and nothing else. */
    private static void wideImages() throws Exception {
        File file = File.createTempFile("totalrepeats", ".png");
        StringBuilder bad = new StringBuilder();
        try {
            Random rnd = new Random(77);
            int[] widths = {2047, 2048, 2049, 4096, 4099, 6151};
            for (int colours : new int[]{1, 2, 3, 4, 5, 16, 17, 256, 257, 3000}) {
                for (int w : widths) {
                    BufferedImage image = image(rnd, w, 11, colours);
                    for (int lines = 0; lines < 40; lines++) {        // runs of a colour, as in the figures
                        int y = rnd.nextInt(11), rgb = image.getRGB(rnd.nextInt(w), 0);
                        for (int x = rnd.nextInt(w), end = Math.min(w, x + rnd.nextInt(3000)); x < end; x++) {
                            image.setRGB(x, y, rgb);
                        }
                    }
                    if (colours < 257) {                              // one colour is only at the end of the last row
                        image.setRGB(w - 1, 10, 0xABCDEF);
                    }
                    Color[] most = new Color[Math.min(colours, 256)];
                    for (int i = 0; i < most.length; i++) {
                        most[i] = new Color(i * 5003 + 77);
                    }
                    for (int t = 0; t < 2; t++) {                     // no colour is announced, or all but that one
                        PngWriter.write(w, 11, 47244, file, (g, left, top, right, bottom)
                                -> g.drawImage(image.getSubimage(left, top, right - left, bottom - top), left, top, null), 1 + rnd.nextInt(11), t == 0 ? new Color[0] : most);
                        bad.append(differing(image, ImageIO.read(file)) == 0 && sound(file) ? "" : colours + "/" + w + "/" + t + " ");
                    }
                }
            }
        } finally {
            Files.deleteIfExists(file.toPath());
        }
        TestRunner.eq("images of several tiles that are wrong: colours/width/announced", "", bad.toString());
    }

    /** Any part of a figure is drawn as it is in the whole figure. */
    private static void figureInTiles() {
        Random rnd = new Random(8);
        ArrayList<int[]> rows = new ArrayList<>();
        int len = 300_000;
        for (int i = 0; i < 130; i++) {
            int[] blocks = new int[2 * (i == 7 ? 0 : 1 + rnd.nextInt(i < 3 ? 40 : 6))];
            for (int j = 0; j < blocks.length; j += 2) {
                int l = 1 + rnd.nextInt(rnd.nextInt(8) == 0 ? 90_000 : 900);
                blocks[j] = rnd.nextInt(len - l);
                blocks[j + 1] = rnd.nextBoolean() ? l : -l;
            }
            rows.add(blocks);
        }
        RepeatFigure.makeReady(new String[]{"name"});
        String wrong = "";
        for (int[] ends : new int[][]{{}, {100_000, 180_000, len}}) {
            for (float line : new float[]{2, 10, 20}) {
                int w = 6100, h = 180 + 130 * 11 + 200;
                PngWriter.Painter figure = new RepeatFigure(rows, new String[]{"name of the first record", "second", "third"}, "", 1)
                        .painter(20, 0, len, 130, 11, w - 100, line, ends);
                BufferedImage whole = new BufferedImage(w, h, BufferedImage.TYPE_INT_RGB);
                figure.paint(whole.createGraphics(), 0, 0, w, h);
                int drawn = 0, parts = 0;
                BitSet changing = figure.changing(h);
                for (int t = 0; t < 400; t++) {
                    int left = rnd.nextInt(w), top = rnd.nextInt(t % 4 == 0 ? 100 : h);
                    int wide = Math.min(w - left, 1 + rnd.nextInt(300)), high = Math.min(h - top, 1 + rnd.nextInt(40));
                    BufferedImage part = new BufferedImage(wide, high, BufferedImage.TYPE_INT_RGB);
                    Graphics2D g = part.createGraphics();
                    g.translate(-left, -top);
                    figure.paint(g, left, top, left + wide, top + high);
                    g.dispose();
                    int[] want = whole.getRGB(left, top, wide, high, null, 0, wide);
                    parts += Arrays.equals(want, part.getRGB(0, 0, wide, high, null, 0, wide)) ? 0 : 1;
                    drawn += Arrays.stream(want).anyMatch(p -> p != -1) ? 1 : 0;
                    for (int y = Math.max(1, top); y < top + high; y++) {
                        parts += changing.get(y) || Arrays.equals(whole.getRGB(0, y, w, 1, null, 0, w), whole.getRGB(0, y - 1, w, 1, null, 0, w)) ? 0 : 1;
                    }
                }
                wrong += parts == 0 && drawn > 100 ? "" : ends.length + "/" + line + ": " + parts + " of " + drawn + " ";
            }
        }
        TestRunner.eq("parts of a figure that are drawn otherwise than in the whole figure", "", wrong);
    }

    /** Rows known to be blank are not drawn; the picture is the same. */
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
                    public void paint(Graphics2D to, int left, int top, int right, int bottom) {
                        n.incrementAndGet();
                        to.drawImage(image, 0, 0, null);
                    }

                    @Override
                    public BitSet changing(int h) {
                        BitSet rows = new BitSet();
                        rows.set(0, 23);
                        if (line >= 0) {
                            rows.set(line, line + 2);
                        }
                        return rows;
                    }
                }, 20);
                differing += sound(known) ? 0 : 1;
                differing += differing(image, ImageIO.read(drawn)) + differing(image, ImageIO.read(known));
            }
            calls = n.get();
            TestRunner.eq("rows known to be blank: the same pictures", 0, differing);
            TestRunner.ok("most strips were not drawn: " + calls + " tiles of 480 were", calls < 200);
        } finally {
            Files.deleteIfExists(drawn.toPath());
            Files.deleteIfExists(known.toPath());
        }
    }

    /** Pictures with blank rows of every number between the others, in strips of every height. */
    private static void blankRows() throws Exception {
        File file = File.createTempFile("totalrepeats", ".png");
        StringBuilder bad = new StringBuilder();
        long asked = 0, rows = 0;
        AtomicInteger drawn = new AtomicInteger();
        try {
            Random rnd = new Random(12);
            int[] colours = {2, 4, 6, 40, 700};
            for (int t = 0; t < 120; t++) {
                int w = 1 + rnd.nextInt(t % 2 == 0 ? 5000 : 300), h = 1 + rnd.nextInt(700);
                BufferedImage some = image(rnd, w, 30, colours[t % 5]);
                BufferedImage image = new BufferedImage(w, h, BufferedImage.TYPE_INT_RGB);
                BitSet changing = new BitSet();
                int from = -1;                                // the row of the other picture that is there; -1 = none
                for (int y = 0; y < h; y++) {
                    if (from >= 0 || rnd.nextInt(t % 3 == 0 ? 8 : 90) == 0) {
                        changing.set(y);                      // in some of these rows nothing does
                        from = rnd.nextInt(6) == 0 ? -1 : rnd.nextInt(30);
                    }
                    int[] row = new int[w];
                    Arrays.fill(row, 0xFFFFFF);
                    image.setRGB(0, y, w, 1, from < 0 ? row : some.getRGB(0, from, w, 1, row, 0, w), 0, w);
                }
                changing.set(h, h + rnd.nextInt(40));         // what is below the picture does not matter
                Color[] known = new Color[t % 4 == 0 ? 0 : Math.min(256, colours[t % 5]) + 1];
                for (int i = 0; i < known.length; i++) {
                    known[i] = (i == 0) ? Color.WHITE : new Color((i - 1) * 5003 + 77);
                }
                final boolean once = known.length > 0 && known.length <= 256;      // all colours are announced, and not too many
                asked += once ? changing.get(1, h).cardinality() + 1 : 0;
                rows += once ? h : 0;
                PngWriter.write(w, h, 47244, file, new PngWriter.Painter() {
                    @Override
                    public void paint(Graphics2D g, int left, int top, int right, int bottom) {
                        drawn.addAndGet(once && left == 0 ? bottom - top : 0);
                        g.drawImage(image.getSubimage(left, top, right - left, bottom - top), left, top, null);
                    }

                    @Override
                    public BitSet changing(int height) {
                        return (BitSet) changing.clone();
                    }
                }, 1 + rnd.nextInt(t % 7 == 0 ? 9 : 400), known);
                bad.append(differing(image, ImageIO.read(file)) == 0 && sound(file) ? "" : t + ":" + w + "x" + h + " ");
            }
        } finally {
            Files.deleteIfExists(file.toPath());
        }
        TestRunner.eq("pictures with blank rows that are wrong", "", bad.toString());
        TestRunner.ok("rows drawn: " + drawn + " for " + asked + " of " + rows, drawn.get() >= asked && drawn.get() < 2 * asked && asked < rows / 2);
    }

    private static void write(BufferedImage image, File file, int stripRows) throws java.io.IOException {
        PngWriter.write(image.getWidth(), image.getHeight(), 47244, file,
                (g, left, top, right, bottom) -> g.drawImage(image, 0, 0, null), stripRows);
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

