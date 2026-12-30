import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

/** The second part of -split: borders that show in the members of a family. */
final class FamilyBordersTest {

    private FamilyBordersTest() {
    }

    private static final Random RND = new Random(17);
    private static final String ONE = dna(700);
    private static final String TWO = dna(600);

    static void run() {
        TestRunner.suite("FamilyBorders");
        intervals();
        families();
        pieces();
    }

    private static void intervals() {
        borders("some end and some begin", new int[]{500}, 0, 500, 100, 498, 503, 900, 500, 1000);
        borders("the middle of the ends", new int[]{498}, 0, 490, 100, 498, 200, 510);
        borders("two are too few on one side", new int[0], 0, 500, 100, 498);
        borders("ends far apart are no border", new int[0], 0, 400, 100, 500, 200, 600, 250, 700);
        borders("a copy that goes over", new int[0], 0, 500, 100, 498, 503, 900, 500, 1000, 200, 800);
        borders("one of many that goes over", new int[]{500}, 200, 800, 0, 500, 0, 500, 0, 500, 0, 500, 0, 500,
                500, 1000, 500, 1000, 500, 1000, 500, 1000, 500, 1000);
        borders("an element within another", new int[]{300, 700}, 0, 300, 0, 300, 300, 700, 300, 700, 700, 1000, 700, 1000);
        borders("close to the end of the block", new int[0], 0, 80, 0, 80, 0, 80, 80, 1000, 80, 1000, 80, 1000);
        borders("nothing", new int[0]);
    }

    private static void borders(String what, int[] want, int... z) {
        List<int[]> a = new ArrayList<>();
        for (int i = 0; i < z.length; i += 2) {
            a.add(new int[]{z[i], z[i + 1]});
        }
        TestRunner.eq(what, Arrays.toString(want), Arrays.toString(FamilyBorders.borders(a, 1000, 100)));
    }

    private static SeqStore store;

    /** The blocks one after another, each between unique sequence: start, length (negative for the other strand). */
    private static long[] row(String... blocks) {
        StringBuilder s = new StringBuilder();
        long[] z = new long[2 * blocks.length];
        for (int i = 0; i < blocks.length; i++) {
            s.append(dna(400));
            boolean minus = blocks[i].startsWith("-");
            String b = minus ? Dna.ComplementDNA(blocks[i].substring(1)) : blocks[i];
            z[2 * i] = 300 + s.length();
            z[2 * i + 1] = minus ? -b.length() : b.length();
            s.append(b);
        }
        store = new SeqStore(new String[]{dna(300), s.append(dna(400)).toString()});
        return z;
    }

    private static long[] find(long[] z) {
        long[][] rows = {{}, z};
        long[] a = new FamilyBorders(store, 100).find(rows, true);
        TestRunner.eq("the same on one thread", Arrays.toString(a), Arrays.toString(new FamilyBorders(store, 100).find(rows, false)));
        return a;
    }

    /** One cut within 12 bases of the place in each block; -1: none. */
    private static void near(String what, long[] z, int... places) {
        long[] a = find(z);
        List<Long> want = new ArrayList<>();
        for (int i = 0; i < places.length; i++) {
            if (places[i] >= 0) {
                want.add(z[2 * i + 1] < 0 ? z[2 * i] - z[2 * i + 1] - places[i] : z[2 * i] + places[i]);
            }
        }
        boolean ok = a.length == want.size();
        for (int i = 0; ok && i < a.length; i++) {
            ok = Math.abs(a[i] - want.get(i)) <= 12;
        }
        TestRunner.eq(what, want.toString(), ok ? want.toString() : Arrays.toString(a));
    }

    private static void families() {
        String both = ONE + TWO;
        near("two elements in the longest block", row(both, old(ONE), "-" + old(ONE.substring(200)), old(TWO), old(TWO.substring(0, 400))), 700, -1, -1, -1, -1);
        near("the longest block on the other strand", row("-" + both, old(ONE), "-" + old(ONE.substring(200)), old(TWO), old(TWO.substring(0, 400))), 700, -1, -1, -1, -1);
        near("duplicates of the block are no evidence, but are cut", row(both, mutate(both, 0.02), "-" + mutate(both, 0.01), old(ONE), old(ONE.substring(100)), old(TWO), old(TWO)),
                700, 700, 700, -1, -1, -1, -1);
        near("a block may end before its element", withFlank(), -1, -1, -1, -1, -1);
        near("an element alone", row(ONE, old(ONE), old(ONE), old(ONE.substring(0, 400)), old(ONE.substring(300))), -1, -1, -1, -1, -1);
        String gap = ONE.substring(0, 300) + ONE.substring(340);
        near("copies without 40 bases go over them", row(ONE, old(gap), old(gap), old(gap), old(gap)), -1, -1, -1, -1, -1);
        near("a small family", row(both, old(ONE), old(TWO)), -1, -1, -1);
        near("members without anything in common", row(both, dna(300), dna(300), dna(300), dna(300)), -1, -1, -1, -1, -1);
        near("unknown bases", row(both, "n".repeat(300), old(ONE), old(ONE), old(TWO), old(TWO)), 700, -1, -1, -1, -1, -1);
        TestRunner.eq("no rows", 0, new FamilyBorders(store, 100).find(new long[][]{{}, {}}, true).length);
    }

    /** All blocks but the first end at 350 or begin there, although their elements go on. */
    private static long[] withFlank() {
        long[] z = row(ONE, old(ONE), old(ONE), old(ONE), old(ONE));
        for (int i = 1; i < 5; i++) {
            z[2 * i] += (i < 3) ? 0 : 350;
            z[2 * i + 1] = 350;
        }
        return z;
    }

    /** The pieces are cut at the borders, and pieces that come into one family again are joined. */
    private static void pieces() {
        long[] z = row(ONE + TWO, old(ONE), old(ONE), old(TWO), old(TWO));
        BlockSplitter s = new BlockSplitter(store, 80, true);
        long[] p = s.cut(z, new long[][]{{}, z});
        TestRunner.eq("one piece more", z.length + 2, p.length);
        TestRunner.eq("the pieces make up the block", z[1], p[1] + p[3]);
        TestRunner.eq("and follow each other", p[0] + p[1], p[2]);
        long[] rest = Arrays.copyOfRange(p, 4, p.length);
        TestRunner.eq("the other blocks are whole", Arrays.toString(Arrays.copyOfRange(z, 2, z.length)), Arrays.toString(rest));
        TestRunner.eq("they are joined in one family", Arrays.deepToString(new long[][]{{}, {z[0], z[1], z[2], z[3]}}),
                Arrays.deepToString(s.join(new long[][]{{}, {p[0], p[1], p[2], p[3], z[2], z[3]}}, r -> false)));
        TestRunner.eq("a family that did not change is not looked at again", Arrays.toString(z), Arrays.toString(s.cut(z, new long[][]{{}, z})));
        TestRunner.eq("no border, the same pieces", Arrays.toString(rest), Arrays.toString(s.cut(rest, new long[][]{{}, rest})));
    }

    private static String old(String s) {
        return mutate(s, 0.24);
    }

    private static String dna(int n) {
        StringBuilder b = new StringBuilder(n);
        for (int i = 0; i < n; i++) {
            b.append("acgt".charAt(RND.nextInt(4)));
        }
        return b.toString();
    }

    private static String mutate(String s, double share) {
        StringBuilder b = new StringBuilder(s);
        for (int i = 0; i < b.length(); i++) {
            if (RND.nextDouble() < share) {
                b.setCharAt(i, "acgt".charAt(RND.nextInt(4)));
            }
        }
        return b.toString();
    }
}
