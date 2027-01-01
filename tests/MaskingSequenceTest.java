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
        long[] global = new MaskingSequence().maskCombined(new String[]{g}, new int[][]{{}}, K, MIN, 30);
        TestRunner.eq("the shared-table masker follows gap too", new long[]{301, 230, 833, 230}, global);
        // With groups only copies of two groups count: own stands twice in the first, other in both, twice twice in the second.
        String own = dna(rnd, 100), other = dna(rnd, 100), twice = dna(rnd, 100);
        String[] genomes = {"g" + own + "t" + dna(rnd, 98) + "a" + own + "c" + dna(rnd, 99), dna(rnd, 199) + "a" + other + "c" + dna(rnd, 100),
            dna(rnd, 99) + "t" + Dna.ComplementDNA(other) + "g" + dna(rnd, 98) + "a" + twice + "c" + dna(rnd, 98) + "g" + twice + "t"};
        int[][] no = {{}, {}, {}};
        TestRunner.eq("without groups every copy is a repeat", new long[]{1, 100, 201, 100, 601, 100, 902, 100, 1102, 100, 1302, 100},
                new MaskingSequence().maskCombined(genomes, no, K, MIN, 2 * K));
        TestRunner.eq("with groups only what two of them have", new long[]{601, 100, 902, 100},
                new MaskingSequence(new int[]{0, 0, 1}).maskCombined(genomes, no, K, MIN, 2 * K));
        TestRunner.eq("one group has nothing in common with another", new long[0],
                new MaskingSequence(new int[]{0, 0, 0}).maskCombined(genomes, no, K, MIN, 2 * K));
        againstBothStrands(rnd);
        borders(rnd, a, b);
    }

    /** Blocks are built in stretches of 2^17 bases; nothing may change where two of them meet. */
    private static void borders(Random rnd, String a, String b) {
        int border = 1 << 17;
        String before = dna(rnd, border);
        String two = "a" + a + "c" + dna(rnd, 28) + "a" + b + "c";
        String after = dna(rnd, 300) + "g" + a + "t" + dna(rnd, 28) + "g" + b + "t" + dna(rnd, 300);
        StringBuilder bad = new StringBuilder();
        for (int d = 0; d <= two.length(); d++) {
            String s = before.substring(d) + two + after;
            int p = border - d + 1, q = p + two.length() + 300;
            if (!java.util.Arrays.equals(mask(s, 29), new int[]{p, 100, p + 130, 100, q, 100, q + 130, 100})
                    || !java.util.Arrays.equals(mask(s, 30), new int[]{p, 230, q, 230})) {
                bad.append(d).append(' ');
            }
        }
        TestRunner.eq("places of a border within two repeats at which their blocks are wrong", "", bad.toString());

        // an STR that lies over the border, begins behind it, or ends before it
        String tail = a + b + dna(rnd, 200) + b + a + dna(rnd, 50);
        for (int at : new int[]{border - 30, border, border - 64}) {
            String s = before.substring(150) + tail + tail;
            int[] str = {5, 20, at, 64, at + 90, 12, s.length() - 9, 9};
            byte[] ssr = new byte[s.length()];
            for (int i = 0; i < str.length; i += 2) {
                java.util.Arrays.fill(ssr, str[i], str[i] + str[i + 1], (byte) 1);
            }
            int[] fast = new MaskingSequence().mask(s, str, K, 20, 10);
            TestRunner.ok("an STR at " + (at - border) + " from a border", fast.length > 4
                    && java.util.Arrays.equals(slowMask(s, ssr, K, 20, 10), fast));
        }
    }

    /** The canonical one-strand masker against a plain count of both strands. */
    private static void againstBothStrands(Random rnd) {
        StringBuilder sb = new StringBuilder();
        String[] unit = {dna(rnd, 200), dna(rnd, 150)};
        for (int i = 0; i < 12; i++) {
            String u = unit[i % 2];
            char[] copy = (i % 3 == 0 ? Dna.ComplementDNA(u) : u).toCharArray();
            copy[rnd.nextInt(copy.length)] = 'r';                 // an ambiguous base
            copy[rnd.nextInt(copy.length)] = 'a';
            sb.append(dna(rnd, rnd.nextInt(200))).append(copy);
            if (i % 4 == 0) {
                sb.append("n".repeat(i + 1));
            }
        }
        String s = sb.append("acgt".repeat(30)).toString();       // palindromes at even k
        byte[] ssr = new byte[s.length()];
        int[] str = {0, 3, 40, 7, 47, 1, 400, 90, 1000, 64, s.length() - 60, 40, s.length() - 5, 5};
        for (int i = 0; i < str.length; i += 2) {
            java.util.Arrays.fill(ssr, str[i], str[i] + str[i + 1], (byte) 1);
        }
        StringBuilder bad = new StringBuilder();
        for (int k = 9; k <= 21; k++) {
            int[] fast = new MaskingSequence().mask(s, str, k, 60, 10);
            if (fast.length == 0 || !java.util.Arrays.equals(slowMask(s, ssr, k, 60, 10), fast)) {
                bad.append(k).append(' ');
            }
        }
        TestRunner.eq("same blocks as counting both strands, k = 9..21", "", bad.toString());
        TestRunner.eq("a sequence shorter than k has no blocks", 0, mask("acgt", 0).length);
    }

    private static int[] slowMask(String s, byte[] ssr, int k, int min, int gap) {
        java.util.Map<String, Integer> count = new java.util.HashMap<>();
        String[] strands = {s, Dna.ComplementDNA(s)};
        for (String t : strands) {
            for (int i = 0; i + k <= t.length(); i++) {
                count.merge(t.substring(i, i + k), 1, Integer::sum);
            }
        }
        int n = s.length();
        int[] cov = new int[n];
        for (int strand = 0; strand < 2; strand++) {
            for (int i = 0; i + k <= n; i++) {
                String w = strands[strand].substring(i, i + k);
                if (count.get(w) < 2 || w.indexOf('n') >= 0 || w.indexOf('r') >= 0 || w.indexOf('y') >= 0) {
                    continue;
                }
                int from = (strand == 0) ? i : n - i - k;
                for (int j = from; j < from + k; j++) {
                    cov[j] += (ssr[j] == 0) ? 1 : 0;
                }
            }
        }
        java.util.List<int[]> runs = new java.util.ArrayList<>();
        for (int i = 0; i < n; i++) {
            int start = i, high = 0;
            while (i < n && cov[i] > 1) {
                high += (cov[i++] > k / 2 - 1) ? 1 : 0;
            }
            if (high > 1) {
                int[] last = runs.isEmpty() ? null : runs.get(runs.size() - 1);
                if (last != null && start - last[1] <= gap) {
                    last[1] = i;
                } else {
                    runs.add(new int[]{start, i});
                }
            }
        }
        return runs.stream().filter(r -> r[1] - r[0] > min)
                .flatMapToInt(r -> java.util.stream.IntStream.of(r[0], r[1] - r[0])).toArray();
    }

    private static int[] mask(String s, int gap) {
        return new MaskingSequence().mask(s, new int[0], K, MIN, gap);
    }

    private static String dna(Random rnd, int n) {
        StringBuilder sb = new StringBuilder(n);
        for (int i = 0; i < n; i++) {
            sb.append("acgt".charAt(rnd.nextInt(4)));
        }
        return sb.toString();
    }
}
