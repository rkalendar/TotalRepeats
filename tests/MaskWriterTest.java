import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Random;

/** The mask files of the combined runs, against a line-by-line definition of the format. */
final class MaskWriterTest {

    private MaskWriterTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("MaskWriter");
        Path file = Files.createTempFile("totalrepeats", ".msk");
        String base = file.toString().replaceFirst("\\.msk$", "");
        PrintStream out = System.out;
        String wrong = "";
        String part;
        byte[] c = bases(200_000);
        MaskWriter w = new MaskWriter(base, null, new String[]{"first", "second"}, 2, 0);
        try {
            System.setOut(new PrintStream(OutputStream.nullOutputStream()));
            // around one line and around the 64 KB in which the file is written
            for (int l : new int[]{0, 1, 69, 70, 71, 140, 64_500, 64_600, 64_610, 64_620, 64_630, 129_220, 200_000}) {
                w.bytes(1, c, 0, l).write();
                if (!Files.readString(file, StandardCharsets.US_ASCII).equals(plain("second", c, 0, l))) {
                    wrong += l + " ";
                }
            }
            w.bytes(0, c, 33, 1_000).write();
            part = Files.readString(file, StandardCharsets.US_ASCII);
        } finally {
            System.setOut(out);
            Files.deleteIfExists(file);
        }
        TestRunner.eq("lengths at which the mask file is wrong", "", wrong);
        TestRunner.eq("a part of a sequence", plain("first", c, 33, 1_000), part);
    }

    private static byte[] bases(int l) {
        Random rnd = new Random(12);
        byte[] c = new byte[l];
        for (int i = 0; i < l; i++) {
            c[i] = (byte) "ACGTNacgt".charAt(rnd.nextInt(9));
        }
        return c;
    }

    private static String plain(String name, byte[] c, int from, int to) {
        StringBuilder sb = new StringBuilder(">" + name + " TotalRepeats mask\n");
        for (int i = from; i < to; i++) {
            sb.append((char) c[i]);
            if ((i - from) % 70 == 69 || i == to - 1) {
                sb.append('\n');
            }
        }
        return sb.toString();
    }
}
