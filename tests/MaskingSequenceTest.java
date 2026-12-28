import java.util.Random;

/** Block coordinates of the k-mer masker: exact ends and the effect of -gap. */
final class MaskingSequenceTest {

    private static final int K = 19;
    private static final int MIN = 80;

    private MaskingSequenceTest() {
    }

    static void run() {
        TestRunner.suite("MaskingSequence");
        Random rnd = new Random(5);
        String a = dna(rnd, 100);
        String b = dna(rnd, 100);

        // Regression: every block used to run kmer-1 bases past the end of the repeat.
        // The bases around the two copies differ, so the repeat is exactly 100 bp.
        String s = dna(rnd, 300) + "a" + a + "c" + dna(rnd, 300) + "g" + a + "t" + dna(rnd, 300);
        TestRunner.eq("a repeat is reported from its first to its last base",
                new int[]{301, 100, 703, 100}, mask(s, 2 * K));
        TestRunner.eq("the pairwise masker does not run past the repeat either", 0,
                overrun(new MaskingPairwiseAlignmentSequence().mask(s, K, MIN), 401, 803));

        // a repeat that ends with the sequence
        String tail = dna(rnd, 300) + "a" + a + "c" + dna(rnd, 300) + "g" + a;
        TestRunner.eq("a repeat at the very end", new int[]{301, 100, 703, 100}, mask(tail, 2 * K));

        // Regression: -gap was ignored. Two shared stretches lie 30 unique bases apart.
        String g = dna(rnd, 300) + "a" + a + "c" + dna(rnd, 28) + "a" + b + "c"
                + dna(rnd, 300) + "g" + a + "t" + dna(rnd, 28) + "g" + b + "t" + dna(rnd, 300);
        int[] split = {301, 100, 431, 100, 833, 100, 963, 100};
        int[] joined = {301, 230, 833, 230};
        TestRunner.eq("runs further apart than gap stay separate", split, mask(g, 29));
        TestRunner.eq("runs exactly gap bases apart are merged", joined, mask(g, 30));
        long[] global = new MaskingSequence().maskCombined(new String[]{g}, new byte[][]{new byte[g.length()]}, K, MIN, 30);
        TestRunner.eq("the shared-table masker follows gap too", new long[]{301, 230, 833, 230}, global);
    }

    private static int[] mask(String s, int gap) {
        return new MaskingSequence().mask(s, new byte[s.length()], K, MIN, gap);
    }

    /** Blocks ending more than the 4 bases of mismatch tolerance after the true ends. */
    private static int overrun(int[] blocks, int end1, int end2) {
        int bad = (blocks.length == 4) ? 0 : 1;
        for (int i = 0; i + 1 < blocks.length; i += 2) {
            int end = blocks[i] + blocks[i + 1];
            bad += (end - (i == 0 ? end1 : end2) > 4) ? 1 : 0;
        }
        return bad;
    }

    private static String dna(Random rnd, int n) {
        StringBuilder sb = new StringBuilder(n);
        for (int i = 0; i < n; i++) {
            sb.append("acgt".charAt(rnd.nextInt(4)));
        }
        return sb.toString();
    }
}
