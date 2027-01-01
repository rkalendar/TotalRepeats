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
        for (int k : new int[]{1, 4, 9, 12, 19, 21, 30}) {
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
        TestRunner.ok("the fixture has repeated windows: " + found, found > 3000);
        groups(seqs);
        contigs(rnd, unit);
        TestRunner.eq("no sequence", 0, RepeatedKmers.windows(new String[0], null, 19).length);
        TestRunner.eq("sequences shorter than k have no such window", 0L, bits(RepeatedKmers.windows(new String[]{"acgt", "", "acgt"}, null, 19)));
        TestRunner.eq("no k-mer runs from one sequence into the next", 0L,
                bits(RepeatedKmers.windows(new String[]{"cattgacca", "ttgcagt", "cattgacca", "ttgcagt"}, null, 12)));
        String far = "acgtacgtacgtacgtacg";
        TestRunner.ok("a copy in another sequence counts",
                Arrays.deepEquals(new long[][]{{1}, {1}}, RepeatedKmers.windows(new String[]{far, far}, null, 19)));

        // The diversity of the STR scan, counted from any window on, is that of the window alone.
        String s = dna(rnd, 300) + "ca".repeat(40) + "n" + "aag".repeat(30) + dna(rnd, 300);
        byte[] b = s.getBytes(java.nio.charset.StandardCharsets.US_ASCII);
        for (int i = 0; i < b.length; i++) {
            b[i] = Tables.dx2[b[i]];
        }
        int wrong = 0;
        for (int from = 0; from < b.length - 17; from += 1 + rnd.nextInt(60)) {
            byte[] k2 = new byte[b.length - 17];
            LowComplexitySequence2.diversity(b, k2, from, k2.length);
            for (int i = from; i < k2.length; i++) {
                java.util.Set<String> words = new java.util.HashSet<>();
                for (int j = i; j < i + 17; j++) {
                    words.add(s.substring(j, j + 2));
                    if (j < i + 16) {
                        words.add(s.substring(j, j + 3));
                    }
                }
                wrong += (words.size() == k2[i]) ? 0 : 1;
            }
        }
        TestRunner.eq("diversity of the STR windows, from any start", 0, wrong);
        // A microsatellite across the border of two stretches (131072 windows each) is one block.
        LowComplexitySequence2 str = new LowComplexitySequence2();
        str.FindAllSSRs(dna(rnd, 131000) + "ca".repeat(100) + dna(rnd, 70000), 23, true);
        int[] blocks = str.IntBlocks();
        boolean whole = false;
        for (int i = 0; i < blocks.length; i += 2) {
            whole |= blocks[i] <= 131000 && blocks[i] + blocks[i + 1] >= 131200;
        }
        TestRunner.ok("an STR across two stretches is found whole", whole);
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
