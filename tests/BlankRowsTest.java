import java.io.ByteArrayOutputStream;
import java.util.Arrays;
import java.util.Random;
import java.util.zip.Adler32;
import java.util.zip.DataFormatException;
import java.util.zip.Deflater;
import java.util.zip.Inflater;

/** The compressed blank rows of the figures, read back with the JDK's own inflater. */
final class BlankRowsTest {

    private BlankRowsTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("BlankRows");
        StringBuilder wrong = new StringBuilder();
        StringBuilder sums = new StringBuilder();
        for (int length = 2; length < 1100; length++) {       // every length of the rest of a row, without and with long matches
            for (int rows : new int[]{1, 2, 7}) {
                check(length, rows, wrong, sums);
            }
        }
        Random rnd = new Random(3);
        for (int t = 0; t < 300; t++) {
            check(2 + rnd.nextInt(t % 3 == 0 ? 360_000 : 5_000), 1 + rnd.nextInt(t % 3 == 0 ? 20 : 600), wrong, sums);
        }
        TestRunner.eq("rows that are not read back: length x number", "", wrong.toString());
        TestRunner.eq("checksums that are wrong", "", sums.toString());

        Adler32 adler = new Adler32();
        byte[] row = new byte[3];
        row[0] = 2;
        for (int y = 0; y < 200_000; y++) {
            adler.update(row);
        }
        TestRunner.eq("the checksum of very many rows", adler.getValue(), BlankRows.adler(3, 200_000));

        int ours = BlankRows.compressed(2051, 5000).length;
        int usual = deflated(2051, 5000);
        TestRunner.ok("not larger than with the usual compressor: " + ours + " and " + usual + " bytes", ours < 1.15 * usual);

        // behind and before the output of a compressor
        Deflater d = new Deflater(6, true);
        byte[] text = "what comes before the rows, what comes behind the rows".getBytes();
        ByteArrayOutputStream all = new ByteArrayOutputStream();
        byte[] buf = new byte[1000];
        for (int part = 0; part < 2; part++) {
            d.setInput(text, part * 27, 27);
            all.write(buf, 0, d.deflate(buf, 0, buf.length, Deflater.SYNC_FLUSH));
            d.reset();
            all.writeBytes(BlankRows.compressed(700, 40 + part));
        }
        d.end();
        ByteArrayOutputStream want = new ByteArrayOutputStream();
        want.write(text, 0, 27);
        want.writeBytes(rows(700, 40));
        want.write(text, 27, 27);
        want.writeBytes(rows(700, 41));
        TestRunner.ok("between other compressed data", Arrays.equals(want.toByteArray(), inflated(all.toByteArray(), want.size())));
    }

    private static void check(int length, int rows, StringBuilder wrong, StringBuilder sums) {
        byte[] want = rows(length, rows);
        byte[] got = inflated(BlankRows.compressed(length, rows), want.length);
        wrong.append(Arrays.equals(want, got) ? "" : length + "x" + rows + " ");
        Adler32 adler = new Adler32();
        adler.update(want);
        sums.append(adler.getValue() == BlankRows.adler(length, rows) ? "" : length + "x" + rows + " ");
    }

    private static byte[] rows(int length, int rows) {
        byte[] b = new byte[length * rows];
        for (int y = 0; y < rows; y++) {
            b[y * length] = 2;
        }
        return b;
    }

    /** The bytes, or null if there are others than {@code expected}, or the data does not end with a whole byte. */
    private static byte[] inflated(byte[] data, int expected) {
        Inflater inflater = new Inflater(true);
        try {
            byte[] b = new byte[expected + 1];
            inflater.setInput(data);
            int n = inflater.inflate(b);
            if (n != expected || inflater.getRemaining() > 0) {
                return null;
            }
            inflater.setInput(new byte[]{3, 0});              // the empty last block that the figure has in the end
            return inflater.inflate(b, n, 1) == 0 && inflater.finished() && inflater.getRemaining() == 0 ? Arrays.copyOf(b, n) : null;
        } catch (DataFormatException e) {
            return null;
        } finally {
            inflater.end();
        }
    }

    private static int deflated(int length, int rows) {
        Deflater d = new Deflater(Deflater.DEFAULT_COMPRESSION, true);
        try {
            d.setInput(rows(length, rows));
            return d.deflate(new byte[1 << 20], 0, 1 << 20, Deflater.SYNC_FLUSH);
        } finally {
            d.end();
        }
    }
}
