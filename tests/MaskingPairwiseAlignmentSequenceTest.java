import java.util.Arrays;
import java.util.Random;

/** The -amask masker: every copy in full, exact ends, and the rules shared with the default masker. */
final class MaskingPairwiseAlignmentSequenceTest {

    private static final int K = 19;
    private static final int MIN = 80;
    private static final int GAP = 2 * K;

    private MaskingPairwiseAlignmentSequenceTest() {
    }

    static void run() {
        TestRunner.suite("MaskingPairwiseAlignmentSequence");
        Random rnd = new Random(11);
        exactCopies(rnd);
        divergedCopies(rnd);
        gapsAndStrs(rnd);
        combined(rnd);
        palindrome(rnd);
    }

    private static void exactCopies(Random rnd) {
        // The bases around the copies differ, so each repeat is exactly 100 bp.
        String a = dna(rnd, 100);
        String rc = Dna.ComplementDNA(a);
        String three = dna(rnd, 296) + "aaaa" + a + "aaaa" + dna(rnd, 292) + "cccc" + a + "cccc" + dna(rnd, 292) + "gggg" + a
                + "gggg" + dna(rnd, 296);
        TestRunner.eq("three direct copies, first to last base", new int[]{300, 100, 700, 100, 1100, 100}, mask(three, GAP));
        String inverted = dna(rnd, 300) + "aa" + a + "aa" + dna(rnd, 300) + "aa" + rc + "aa" + dna(rnd, 300);
        TestRunner.eq("an inverted copy maps back to its own place", new int[]{302, 100, 706, 100}, mask(inverted, GAP));
        String ends = a + "c" + dna(rnd, 300) + "g" + a;
        TestRunner.eq("copies at both ends of the sequence", new int[]{0, 100, 402, 100}, mask(ends, GAP));
        TestRunner.eq("a unique sequence has no blocks", new int[0], mask(dna(rnd, 3000), GAP));
        TestRunner.eq("a sequence shorter than the k-mer", new int[0], mask("acgt", GAP));
        TestRunner.eq("an empty sequence", new int[0], mask("", GAP));
    }

    private static void divergedCopies(Random rnd) {
        // Regression: the match was extended to the right only, so a diverged part left of
        // the shared k-mers stayed unmasked.
        double[] covered = new double[2];
        for (int rep = 0; rep < 60; rep++) {
            for (int side = 0; side < 2; side++) {
                String core = dna(rnd, 200), part = dna(rnd, 200), other = diverge(rnd, part, 0.12);
                String s = dna(rnd, 300) + (side == 0 ? part + core : core + part) + dna(rnd, 300)
                        + (side == 0 ? other + core : core + other) + dna(rnd, 300);
                int from = 300 + (side == 0 ? 0 : 200);
                int[] b = mask(s, GAP);
                covered[side] += (covered(b, from, 200) + covered(b, from + 700, 200)) / (60 * 400.0);
            }
        }
        TestRunner.ok("a diverged part is masked left of the shared k-mers: " + covered[0], covered[0] > 0.9);
        TestRunner.ok("and right of them: " + covered[1], covered[1] > 0.9);

        // Regression: once one copy was masked, its pairs with further copies were skipped.
        int bases = 0;
        for (int rep = 0; rep < 20; rep++) {
            String unit = dna(rnd, 1000);
            StringBuilder s = new StringBuilder(dna(rnd, 500));
            for (int i = 0; i < 6; i++) {
                String copy = diverge(rnd, unit, 0.05);
                s.append(i % 2 == 0 ? copy : Dna.ComplementDNA(copy)).append(dna(rnd, 500));
            }
            int[] b = mask(s.toString(), GAP);
            for (int i = 0; i < 6; i++) {
                bases += covered(b, 500 + i * 1500, 1000);
            }
        }
        TestRunner.ok("all copies of a diverged family are masked: " + bases / 120000.0, bases > 0.97 * 120000);
    }

    private static void gapsAndStrs(Random rnd) {
        // Regression: -gap was ignored; runs up to the block length apart were always merged.
        String a = dna(rnd, 100), b = dna(rnd, 100);
        String s = dna(rnd, 300) + "a" + a + "aa" + dna(rnd, 26) + "aa" + b + "aa"
                + dna(rnd, 300) + "c" + a + "cc" + dna(rnd, 26) + "cc" + b + "cc" + dna(rnd, 300);
        TestRunner.eq("runs further apart than gap stay separate",
                new int[]{301, 100, 431, 100, 834, 100, 964, 100}, mask(s, 29));
        TestRunner.eq("runs exactly gap bases apart are merged", new int[]{301, 230, 834, 230}, mask(s, 30));

        // Regression: STR bases were reported as a repeat block as well.
        String str = dna(rnd, 500) + "ca".repeat(100) + dna(rnd, 500);
        int[] ssr = {500, 200};
        TestRunner.eq("an STR is no repeat block", new int[0],
                new MaskingPairwiseAlignmentSequence().mask(str, ssr, K, MIN, GAP));

        // Regression: every run of N inside the sequence counted k-1 bases too many.
        String n = dna(rnd, 200) + "n".repeat(50) + dna(rnd, 200) + "n".repeat(69) + "r" + dna(rnd, 200);
        MaskingPairwiseAlignmentSequence m = new MaskingPairwiseAlignmentSequence();
        m.mask(n, NO_STR, K, MIN, GAP);
        TestRunner.eq("gap and ambiguous bases are counted once", 120L, m.gapsLength());
        m.mask(s, NO_STR, K, MIN, 30);
        TestRunner.eq("repeat length is the sum of the blocks", 460L, m.repeatLength());
    }

    private static void combined(Random rnd) {
        String a = dna(rnd, 100);
        String[] seqs = {dna(rnd, 300) + "aa" + a + "aa" + dna(rnd, 300), dna(rnd, 200) + "cc" + a + "cc" + dna(rnd, 200)};
        int[][] ssr = {NO_STR, NO_STR};
        TestRunner.eq("a copy in another sequence makes a repeat", new long[]{302, 100, 704 + 202, 100},
                new MaskingPairwiseAlignmentSequence().maskCombined(seqs, ssr, K, MIN, GAP));

        // the two halves meet at the junction, yet no block may cross it
        String[] halves = {dna(rnd, 200) + "c" + a, a + "g" + dna(rnd, 200)};
        TestRunner.eq("no block crosses from one sequence into the next", new long[]{201, 100, 301, 100},
                new MaskingPairwiseAlignmentSequence().maskCombined(halves,
                        new int[][]{NO_STR, NO_STR}, K, MIN, GAP));
        // With groups only copies of two groups count: own stands twice in the first, other in both, twice twice in the second.
        String own = dna(rnd, 100), other = dna(rnd, 100), twice = dna(rnd, 100);
        String[] genomes = {"g" + own + "t" + dna(rnd, 98) + "a" + own + "c" + dna(rnd, 99), dna(rnd, 199) + "a" + other + "c" + dna(rnd, 100),
            dna(rnd, 99) + "t" + Dna.ComplementDNA(other) + "g" + dna(rnd, 98) + "a" + twice + "c" + dna(rnd, 98) + "g" + twice + "t"};
        int[][] no = {{}, {}, {}};
        TestRunner.eq("without groups every copy is a repeat", new long[]{1, 100, 201, 100, 601, 100, 902, 100, 1102, 100, 1302, 100},
                new MaskingPairwiseAlignmentSequence().maskCombined(genomes, no, K, MIN, 2 * K));
        TestRunner.eq("with groups only what two of them have", new long[]{601, 100, 902, 100},
                new MaskingPairwiseAlignmentSequence(new int[]{0, 0, 1}).maskCombined(genomes, no, K, MIN, 2 * K));
        TestRunner.eq("one group has nothing in common with another", new long[0],
                new MaskingPairwiseAlignmentSequence(new int[]{0, 0, 0}).maskCombined(genomes, no, K, MIN, 2 * K));
        TestRunner.ok("the size limit of one comparison", MaskingPairwiseAlignmentSequence.fits(2_000_000_000L, 5)
                && !MaskingPairwiseAlignmentSequence.fits(2_147_483_600L, 60));
    }

    private static void palindrome(Random rnd) {
        // an inverted repeat without a spacer: with an even k its middle k-mer is its own complement
        String arm = dna(rnd, 60);
        String s = dna(rnd, 300) + "a" + arm + Dna.ComplementDNA(arm) + "a" + dna(rnd, 300);
        for (int k : new int[]{18, 19}) {
            TestRunner.eq("an inverted repeat without a spacer, k=" + k, new int[]{301, 120},
                    new MaskingPairwiseAlignmentSequence().mask(s, NO_STR, k, MIN, GAP));
        }
    }

    private static final int[] NO_STR = {};

    private static int[] mask(String s, int gap) {
        return new MaskingPairwiseAlignmentSequence().mask(s, NO_STR, K, MIN, gap);
    }

    private static int covered(int[] blocks, int from, int length) {
        int n = 0;
        for (int i = 0; i < blocks.length; i += 2) {
            n += Math.max(0, Math.min(blocks[i] + blocks[i + 1], from + length) - Math.max(blocks[i], from));
        }
        return n;
    }

    private static String diverge(Random rnd, String s, double rate) {
        char[] c = s.toCharArray();
        for (int i = 0; i < c.length; i++) {
            if (rnd.nextDouble() < rate) {
                c[i] = "acgt".charAt(("acgt".indexOf(c[i]) + 1 + rnd.nextInt(3)) % 4);
            }
        }
        return new String(c);
    }

    private static String dna(Random rnd, int n) {
        StringBuilder sb = new StringBuilder(n);
        for (int i = 0; i < n; i++) {
            sb.append("acgt".charAt(rnd.nextInt(4)));
        }
        return sb.toString();
    }
}
