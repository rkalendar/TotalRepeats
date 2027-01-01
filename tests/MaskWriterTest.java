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
        String any;
        byte[] c = bases(200_000);
        String s = new String(c, StandardCharsets.US_ASCII);
        int[] none = {};
        try {
            System.setOut(new PrintStream(OutputStream.nullOutputStream()));
            // around one line and around the 71680 bases that are written at once
            for (int l : new int[]{0, 1, 69, 70, 71, 140, 71_609, 71_610, 71_611, 71_679, 71_680, 71_681, 71_750, 143_360, 143_361, 200_000}) {
                MaskWriter w = new MaskWriter(base, new String[]{"acgt", s.substring(0, l)}, new String[]{"first", "second"}, 2, 0);
                w.ownMask(1, none, none).write();
                boolean same = Files.readString(file, StandardCharsets.US_ASCII).equals(plain("second", s.substring(0, l).toUpperCase()));
                w.ownMask(1, none, new int[]{0, l}).write();
                same &= Files.readString(file, StandardCharsets.US_ASCII).equals(plain("second", s.substring(0, l).toLowerCase()));
                wrong += same ? "" : l + " ";
            }
            masks = blocks(file, base, s);
            any = anyBlocks(file, base, s);
        } finally {
            System.setOut(out);
            Files.deleteIfExists(file);
        }
        TestRunner.eq("lengths at which the mask file is wrong", "", wrong);
        TestRunner.eq("repeats and STRs are in lower case, all else in upper case", "", masks);
        TestRunner.eq("so are they when the blocks overlap, in any order, across the pieces in which it is written", "", any);
    }

    /** The masks of two sequences, with a percentage in the header and with blocks that overlap: which are wrong. */
    private static String blocks(Path file, String base, String s) throws Exception {
        String wrong = "";
        String[] seq = {s, new String(bases(2_300_000), StandardCharsets.US_ASCII).toLowerCase()};
        MaskWriter w = new MaskWriter(base, seq, new String[]{"first", "\u0434\u043d\u043a"}, 1, 12.345);
        for (int n = 0; n < 2; n++) {
            int l = seq[n].length();
            int[] m = {0, 1, 5, 200, 1000, 60_000, l - 7, 7};
            int[] ssr = {3, 4, 150, 100, l / 3, 50, l - 90_000, 11};
            String plain = plain(n == 0 ? "first" : "\u0434\u043d\u043a", masked(seq[n], m, ssr));
            w.ownMask(n, m, ssr, "Share").write();
            boolean same = Files.readString(file).equals(plain.replaceFirst("TotalRepeats mask", "TotalRepeats: Share = 12.35%"));
            w.mask(n, m, ssr).write();
            wrong += same && Files.readString(file).equals(plain.replaceFirst("TotalRepeats mask",
                    "TotalRepeats: Sequence coverage by repeats = 12.35%")) ? "" : n + " ";
        }
        return wrong;
    }

    /** Masks of many blocks in no order, short and very long ones, some of the reverse strand: which are wrong. */
    private static String anyBlocks(Path file, String base, String s) throws Exception {
        Random rnd = new Random(3);
        String wrong = "";
        MaskWriter w = new MaskWriter(base, new String[]{s}, new String[]{"any"}, 1, 0);
        for (int t = 0; t < 40; t++) {
            int[][] blocks = {new int[2 * rnd.nextInt(60)], new int[2 * rnd.nextInt(5)]};
            for (int[] b : blocks) {
                for (int j = 0; j < b.length; j += 2) {
                    b[j] = rnd.nextInt(4) == 0 ? 71_680 * (1 + rnd.nextInt(2)) - 1 + rnd.nextInt(3) : rnd.nextInt(s.length());
                    int l = Math.min(1 + rnd.nextInt(rnd.nextInt(20) == 0 ? 150_000 : 300), s.length() - b[j]);
                    b[j + 1] = rnd.nextBoolean() ? l : -l;
                }
            }
            w.ownMask(0, blocks[0], blocks[1]).write();
            wrong += Files.readString(file).equals(plain("any", masked(s, blocks))) ? "" : t + " ";
        }
        return wrong;
    }

    private static String masked(String s, int[]... blocks) {
        char[] c = s.toUpperCase().toCharArray();
        for (int[] b : blocks) {
            for (int j = 0; j < b.length; j += 2) {
                for (int i = b[j]; i < b[j] + Math.abs(b[j + 1]); i++) {
                    c[i] = Character.toLowerCase(c[i]);
                }
            }
        }
        return new String(c);
    }

    private static byte[] bases(int l) {
        Random rnd = new Random(12);
        byte[] c = new byte[l];
        for (int i = 0; i < l; i++) {
            c[i] = (byte) "ACGTNacgt".charAt(rnd.nextInt(9));
        }
        return c;
    }

    private static String plain(String name, String s) {
        StringBuilder sb = new StringBuilder(">" + name + " TotalRepeats mask\n");
        for (int i = 0; i < s.length(); i += 70) {
            sb.append(s, i, Math.min(s.length(), i + 70)).append('\n');
        }
        return sb.toString();
    }
}
