import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;
import java.util.Random;

/** The windows with repeated k-mers against a plain count of both strands. */
final class RepeatedKmersTest {

    private RepeatedKmersTest() {
    }

    static void run() {
        TestRunner.suite("RepeatedKmers");
        Random rnd = new Random(31);
        String unit = dna(rnd, 700);
        String[] seqs = {
            dna(rnd, 9000) + unit + "n" + dna(rnd, 200) + "acgt".repeat(50),
            "", "acg",
            Dna.ComplementDNA(unit) + "rry" + dna(rnd, 5000) + "a".repeat(300),
            dna(rnd, 30000) + unit.substring(0, 350) + "nn" + unit.substring(351)};

        StringBuilder bad = new StringBuilder();
        long found = 0;
        for (int k : new int[]{1, 4, 9, 12, 19, 20, 21}) {
            Map<Long, Integer> count = plain(seqs, k);
            long[][] expected = windows(seqs, k, count);
            found += bits(expected);
            // in one pass, and in 2, 8 and 64 of them
            for (long perPass : new long[]{1 << 20, 40000, 6000, 800}) {
                boolean same = Arrays.deepEquals(expected, RepeatedKmers.windows(seqs, null, k, perPass));
                bad.append(same ? "" : k + "/" + perPass + " ");
            }
        }
        TestRunner.eq("windows repeated on both strands, in one or more passes", "", bad.toString());
        TestRunner.ok("the fixture has repeated windows: " + found, found > 1000);
        groups(seqs);
        contigs(rnd, unit);
        crowded(rnd);
        TestRunner.eq("no sequence", 0, RepeatedKmers.windows(new String[0], null, 19).length);
        TestRunner.eq("sequences shorter than k have no such window", 0L, bits(RepeatedKmers.windows(new String[]{"acgt", "", "acgt"}, null, 19)));
        TestRunner.eq("no k-mer runs from one sequence into the next", 0L,
                bits(RepeatedKmers.windows(new String[]{"cattgacca", "ttgcagt", "cattgacca", "ttgcagt"}, null, 12)));
        String far = "acgtacgtacgtacgtacg";
        TestRunner.ok("a copy in another sequence counts",
                Arrays.deepEquals(new long[][]{{1}, {1}}, RepeatedKmers.windows(new String[]{far, far}, null, 19)));

        strWindows(rnd);
        // A microsatellite across the border of two stretches (65536 windows each) is one block.
        LowComplexitySequence2 str = new LowComplexitySequence2();
        str.FindAllSSRs(dna(rnd, 131000) + "ca".repeat(100) + dna(rnd, 70000), 23, true);
        int[] blocks = str.IntBlocks();
        boolean whole = false;
        for (int i = 0; i < blocks.length; i += 2) {
            whole |= blocks[i] <= 131000 && blocks[i] + blocks[i + 1] >= 131200;
        }
        TestRunner.ok("an STR across two stretches is found whole", whole);
        simpleRepeats(rnd);
    }

    /** What the STR scan says of a window, from any start and for any number of them, against the words counted one by one. */
    private static void strWindows(Random rnd) {
        StringBuilder sb = new StringBuilder(dna(rnd, 300)).append("ca".repeat(40)).append("aag".repeat(30)).append("t".repeat(70));
        for (int i = 0; i < 20; i++) {                              // little diversity, just above the threshold and below it
            String unit = dna(rnd, 5 + rnd.nextInt(15));
            sb.append(unit.repeat(1 + 60 / unit.length())).append(dna(rnd, rnd.nextInt(40)));
        }
        String s = sb.append(dna(rnd, 300)).toString(), gaps = s.substring(0, 900) + "n" + s.substring(900, 1300) + "nnnn" + s.substring(1300);
        int wrong = 0;
        long[] seen = new long[3];
        for (String text : new String[]{s, gaps, "n".repeat(400), "n".repeat(90) + "a".repeat(9) + dna(rnd, 30) + "n".repeat(90) + "acgtt" + "n".repeat(99)}) {
            byte[] k2 = new byte[text.length() - 17];
            for (int i = 0; i < k2.length; i++) {
                java.util.Set<String> words = new java.util.HashSet<>();
                for (int j = i; j < i + 17; j++) {
                    words.add(text.substring(j, j + 2));
                    if (j < i + 16) {
                        words.add(text.substring(j, j + 3));
                    }
                }
                k2[i] = (byte) words.size();
            }
            for (int t = 0; t < 1500; t++) {
                int from = rnd.nextInt(k2.length), n = Math.min(k2.length - from, 1 + rnd.nextInt(t % 2 == 0 ? 70 : 2048));
                int threshold = (t % 3 == 0) ? 23 : 1 + rnd.nextInt(35), word = rnd.nextInt(3);
                long[] low = new long[word + (n + 63 >>> 6)], stop = new long[low.length];
                byte[] letters = text.substring(from, from + n + 17).getBytes(java.nio.charset.StandardCharsets.US_ASCII);
                LowComplexitySequence2.judge(letters, n, threshold, low, stop, word);
                for (int i = 0; i < low.length * 64; i++) {
                    int w = i - 64 * word;                          // no bit is set outside of these windows
                    boolean any = w >= 0 && w < n, gap = any && text.charAt(from + w) == 'n';
                    boolean isLow = any && !gap && k2[from + w] < threshold, isStop = any && (gap || k2[from + w] > threshold);
                    wrong += (low[i >>> 6] >>> i & 1) == (isLow ? 1 : 0) && (stop[i >>> 6] >>> i & 1) == (isStop ? 1 : 0) ? 0 : 1;
                    seen[isLow ? 0 : isStop ? 1 : 2]++;
                }
            }
        }
        TestRunner.eq("windows of the STR scan that are judged wrong", 0, wrong);
        TestRunner.ok("there are low ones, high ones, and others: " + Arrays.toString(seen), Arrays.stream(seen).min().getAsLong() > 10000);
    }

    /** The k-mers that occur in two groups of sequences, against a plain count of every group. */
    private static void groups(String[] seqs) {
        StringBuilder bad = new StringBuilder();
        long between = 0;
        long within = 0;
        for (int[] group : new int[][]{{0, 1, 2, 3, 4}, {0, 0, 0, 1, 1}, {0, 0, 1, 1, 0}, {0, 0, 0, 0, 0}}) {
            for (int k : new int[]{1, 4, 9, 12, 19, 21}) {
                Map<Long, Integer> groups = new HashMap<>();
                for (int g = 0; g < 5; g++) {
                    final int own = g;
                    String[] its = java.util.stream.IntStream.range(0, 5).filter(i -> group[i] == own).mapToObj(i -> seqs[i]).toArray(String[]::new);
                    plain(its, k).keySet().forEach(code -> groups.merge(code, 1, Integer::sum));
                }
                long[][] expected = windows(seqs, k, groups);
                between += bits(expected);
                for (long perPass : new long[]{1 << 20, 6000, 800}) {
                    boolean same = Arrays.deepEquals(expected, RepeatedKmers.windows(seqs, group, k, perPass));
                    bad.append(same ? "" : k + "/" + perPass + " ");
                }
                within += bits(RepeatedKmers.windows(seqs, null, k)) - bits(expected);
            }
        }
        TestRunner.eq("windows whose k-mer is in at least two groups, in one or more passes", "", bad.toString());
        TestRunner.ok("the fixture has windows of two groups and of one: " + between + ", " + within, between > 1000 && within > 1000);
    }

    /** Thousands of short sequences, many of them empty, so that the stretches of the threads begin in any of them. */
    private static void contigs(Random rnd, String unit) {
        String[] seqs = new String[3000];
        for (int i = 0; i < seqs.length; i++) {
            int from = rnd.nextInt(unit.length() - 80);
            seqs[i] = (i % 3 == 0) ? "" : (i % 7 == 0) ? unit.substring(from, from + rnd.nextInt(80)) : dna(rnd, rnd.nextInt(70));
        }
        StringBuilder bad = new StringBuilder();
        for (int k : new int[]{8, 15}) {
            long[][] expected = windows(seqs, k, plain(seqs, k));
            for (long perPass : new long[]{1 << 20, 9000}) {
                bad.append(Arrays.deepEquals(expected, RepeatedKmers.windows(seqs, null, k, perPass)) ? "" : k + "/" + perPass + " ");
            }
        }
        TestRunner.eq("windows of thousands of short sequences", "", bad.toString());
    }

    /** K-mers that are spread unevenly: a few very frequent ones, and thousands whose hash begins alike. */
    private static void crowded(Random rnd) {
        // These are dealt once more, and still more of them come together than the table has room for.
        long inverse = 0x9E3779B97F4A7C15L;
        for (int i = 0; i < 6; i++) {
            inverse *= 2 - 0x9E3779B97F4A7C15L * inverse;
        }
        String[] alike = new String[30000];
        for (int n = 0; n < alike.length;) {
            long code = (rnd.nextLong() & (1L << 27) - 1) * inverse & (1L << 42) - 1;
            StringBuilder w = new StringBuilder();
            for (int b = 40; b >= 0; b -= 2) {
                w.append("atcg".charAt((int) (code >>> b) & 3));
            }
            if (code < code(Dna.ComplementDNA(w.toString()))) {
                alike[n] = (n % 5 == 4) ? alike[rnd.nextInt(n)] : (n % 2 == 0) ? w.toString() : Dna.ComplementDNA(w.toString());
                n++;
            }
        }
        int[] group = new int[alike.length];
        Arrays.setAll(group, i -> i / 10000);
        Map<Long, Integer> groups = new HashMap<>();
        for (int g = 0; g < 3; g++) {
            plain(Arrays.copyOfRange(alike, 10000 * g, 10000 * g + 10000), 21).keySet().forEach(code -> groups.merge(code, 1, Integer::sum));
        }
        long[][] expected = windows(alike, 21, plain(alike, 21)), between = windows(alike, 21, groups);
        StringBuilder bad = new StringBuilder();
        for (long perPass : new long[]{1 << 20, 90000}) {
            bad.append(Arrays.deepEquals(expected, RepeatedKmers.windows(alike, null, 21, perPass)) ? "" : perPass + " ");
            bad.append(Arrays.deepEquals(between, RepeatedKmers.windows(alike, group, 21, perPass)) ? "" : "groups/" + perPass + " ");
        }
        TestRunner.eq("thousands of k-mers whose hash begins alike", "", bad.toString());
        TestRunner.ok("some of them repeated: " + bits(expected) + ", between groups: " + bits(between), bits(expected) > 8000 && bits(between) > 4000);

        // Two parts that are dealt once more, one after the other: nothing of the first may be left for the second.
        String[] two = {"a".repeat(10000) + dna(rnd, 6000) + "c".repeat(10000) + dna(rnd, 6000)};
        TestRunner.ok("two parts with a very frequent k-mer each",
                Arrays.deepEquals(windows(two, 19, plain(two, 19)), RepeatedKmers.windows(two, null, 19)));

        // More of one k-mer than are dealt once more.
        int many = (1 << 22) + 5000;
        String[] one = {dna(rnd, 40) + "c", "a".repeat(many) + "c" + dna(rnd, 40), "t".repeat(19)};
        long[][] got = RepeatedKmers.windows(one, null, 19);
        long alone = many - 19 + 1;
        TestRunner.eq("millions of one k-mer", "0 " + alone + " " + (alone - 1) + " 1",
                bits(new long[][]{got[0]}) + " " + bits(new long[][]{got[1]}) + " " + (63 - Long.numberOfLeadingZeros(got[1][(int) alone / 64]) + alone / 64 * 64) + " " + bits(new long[][]{got[2]}));
        got = RepeatedKmers.windows(one, new int[]{0, 0, 0}, 19);
        TestRunner.eq("they are of one group", 0L, bits(got));
        boolean refused = false;
        try {
            RepeatedKmers.windows(one, null, RepeatedKmers.MAX_KMER + 1);
        } catch (IllegalArgumentException e) {
            refused = true;
        }
        TestRunner.ok("longer k-mers are refused", refused);
    }

    /** The simple repeats of sequences with arrays, gaps and borders of stretches anywhere, against the plain way from base to base. */
    private static void simpleRepeats(Random rnd) {
        StringBuilder bad = new StringBuilder();
        int found = 0;
        for (int t = 0; t < 212; t++) {
            int size = (t < 200) ? rnd.nextInt(900) : 65000 + rnd.nextInt(70000), telomer = 10 + rnd.nextInt(20);
            StringBuilder s = new StringBuilder();
            while (s.length() < size) {
                switch (rnd.nextInt(6)) {
                    case 0 -> s.append(dna(rnd, 1 + rnd.nextInt(5)).repeat(1 + rnd.nextInt(40)));
                    case 1 -> s.append("n".repeat(1 + rnd.nextInt(rnd.nextBoolean() ? 2 : 90)));
                    default -> s.append(dna(rnd, rnd.nextInt(t < 200 ? 60 : 900)));
                }
            }
            LowComplexitySequence2 str = new LowComplexitySequence2();
            str.FindAllSSRs(s.toString(), telomer, true);
            int[] want = plainRepeats(s.toString(), telomer);
            found += want.length / 2;
            boolean same = Arrays.equals(want, str.IntBlocks());
            int bases = 0;
            for (int i = 1; i < want.length; i += 2) {
                bases += want[i];
            }
            bad.append(same && str.GetTotalRepeats() == bases && str.MapBytes().length == s.length() ? "" : t + " ");
        }
        TestRunner.eq("simple repeats against the plain way", "", bad.toString());
        TestRunner.ok("the fixture has simple repeats: " + found, found > 1000);
        LowComplexitySequence2 off = new LowComplexitySequence2();
        off.FindAllSSRs("ca".repeat(100), 23, false);
        TestRunner.eq("none when they are not asked for", 0, off.IntBlocks().length);
    }

    /** Starts and lengths of the simple repeats: masks the runs of windows with few words, then joins the masked bases. */
    private static int[] plainRepeats(String s, int telomer) {
        final int l = s.length(), windows = l - 17;
        final int[] words = new int[Math.max(0, windows)];
        for (int i = 0; i < windows; i++) {
            java.util.BitSet seen = new java.util.BitSet();
            for (int j = i; j < i + 17; j++) {
                seen.set(5 * "acgtn".indexOf(s.charAt(j)) + "acgtn".indexOf(s.charAt(j + 1)));
                if (j < i + 16) {
                    seen.set(25 + 25 * "acgtn".indexOf(s.charAt(j)) + 5 * "acgtn".indexOf(s.charAt(j + 1)) + "acgtn".indexOf(s.charAt(j + 2)));
                }
            }
            words[i] = seen.cardinality();
        }
        final boolean[] masked = new boolean[l];
        for (int i = 0; l >= 20 && i < windows; i++) {
            if (words[i] < telomer && s.charAt(i) != 'n' && !masked[i]) {
                int e = i + 1;
                for (int high = 0; e < windows; e++) {
                    if ((words[e] > telomer || s.charAt(e) == 'n') && ++high > 17) {
                        break;
                    }
                }
                if (e - i > 30) {
                    Arrays.fill(masked, Math.max(0, i - 1), Math.min(l, e + 17), true);
                }
                i = e - 1;
            }
        }
        final java.util.List<Integer> blocks = new java.util.ArrayList<>();
        for (int i = 0; i < l; i++) {
            if (masked[i]) {
                int e = i + 1;
                for (int gap = 0; e < l && (masked[e] || gap < telomer); e++) {
                    gap = masked[e] ? 0 : gap + 1;
                }
                if (e - i >= 50) {
                    blocks.add(i);
                    blocks.add(e - i);
                }
                i = e;
            }
        }
        return blocks.stream().mapToInt(Integer::intValue).toArray();
    }

    /** The windows whose k-mer is counted more than once. */
    private static long[][] windows(String[] seqs, int k, Map<Long, Integer> count) {
        long[][] w = new long[seqs.length][];
        for (int s = 0; s < seqs.length; s++) {
            w[s] = new long[(seqs[s].length() + 63) / 64];
            for (int i = 0; i + k <= seqs[s].length(); i++) {
                String x = seqs[s].substring(i, i + k);
                if (x.matches("[acgt]+") && count.getOrDefault(Math.min(code(x), code(Dna.ComplementDNA(x))), 0) > 1) {
                    w[s][i / 64] |= 1L << (i % 64);
                }
            }
        }
        return w;
    }

    private static long bits(long[][] windows) {
        return Arrays.stream(windows).flatMapToLong(Arrays::stream).map(Long::bitCount).sum();
    }

    /** The canonical code of every window without a gap, with the number of times it stands on either strand. */
    private static Map<Long, Integer> plain(String[] seqs, int k) {
        Map<Long, Integer> count = new HashMap<>();
        for (String s : seqs) {
            for (int i = 0; i + k <= s.length(); i++) {
                String w = s.substring(i, i + k);
                if (w.matches("[acgt]+")) {
                    long f = code(w), r = code(Dna.ComplementDNA(w));
                    count.merge(Math.min(f, r), f == r ? 2 : 1, Integer::sum);
                }
            }
        }
        return count;
    }

    private static long code(String w) {
        long x = 0;
        for (char c : w.toCharArray()) {
            x = x << 2 | "atcg".indexOf(c);
        }
        return x;
    }

    private static String dna(Random rnd, int n) {
        return SequencesClusteringTest.dna(rnd, n);
    }
}
