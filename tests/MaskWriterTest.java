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
        String masks;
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
            String lower = new String(bases(2_300_000), StandardCharsets.US_ASCII).toLowerCase();
            masks = blocks(new MaskWriter(base, new String[]{new String(c, StandardCharsets.US_ASCII), lower},
                    new String[]{"first", "\u0434\u043d\u043a"}, 1, 12.345), file, c);
        } finally {
            System.setOut(out);
            Files.deleteIfExists(file);
        }
        TestRunner.eq("lengths at which the mask file is wrong", "", wrong);
        TestRunner.eq("repeats and STRs are in lower case, all else in upper case", "", masks);
        TestRunner.eq("a part of a sequence", plain("first", c, 33, 1_000), part);
    }

    /** The masks of a short and a long sequence, the second one changed by all threads, with blocks that overlap: which are wrong. */
    private static String blocks(MaskWriter w, Path file, byte[] c) throws Exception {
        String wrong = "";
        for (int n = 0; n < 2; n++) {
            byte[] s = (n == 0) ? c : bases(2_300_000);
            int[] m = {0, 1, 5, 200, 1000, 60_000, s.length - 7, 7};
            int[] ssr = {3, 4, 150, 100, (1 << 20) % s.length, 50, s.length - 90_000, 11};
            byte[] lower = new byte[s.length];
            for (int[] z : new int[][]{m, ssr}) {
                for (int j = 0; j < z.length; j += 2) {
                    for (int i = z[j]; i < z[j] + z[j + 1]; i++) {
                        lower[i] = 1;
                    }
                }
            }
            StringBuilder plain = new StringBuilder(n == 0 ? ">first" : ">\u0434\u043d\u043a").append(" TotalRepeats: Share = 12.35%\n");
            for (int i = 0; i < s.length; i++) {
                char x = Character.toUpperCase((char) s[i]);
                plain.append(lower[i] == 1 ? Character.toLowerCase(x) : x).append(i % 70 == 69 || i == s.length - 1 ? "\n" : "");
            }
            w.writeMaskTo("", n, m, ssr, "Share");
            boolean same = Files.readString(file).contentEquals(plain);
            w.mask(n, m, ssr).write();
            wrong += same && Files.readString(file).equals(plain.toString().replaceFirst("Share", "Sequence coverage by repeats")) ? "" : n + " ";
        }
        return wrong;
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
