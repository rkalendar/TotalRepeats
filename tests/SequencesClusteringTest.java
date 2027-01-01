import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

/** The fast paths of the clustering against their plain definitions. */
final class SequencesClusteringTest {

    private static final int DIMS = 238;

    private SequencesClusteringTest() {
    }

    static void run() {
        TestRunner.suite("SequencesClustering");
        Random rnd = new Random(3);
        sharing(rnd);
        windowScan(rnd);
        containment(rnd);
        manyBlocks(rnd);
        divergedCopies(rnd);
        defaultMeasure(rnd);
        again();
        votes();
        familyRows();
        longestFirst(rnd);
    }

    /** The blocks are clustered by length, and those of the same length as they stand in the list. */
    private static void longestFirst(Random rnd) {
        String text = dna(rnd, 60000);
        long[] blocks = new long[800];
        for (int i = 0; i < blocks.length; i += 2) {
            blocks[i] = (i * 7919L) % 50000;                     // not in the order of the sequence
            blocks[i + 1] = 30 + 10 * rnd.nextInt(12);
        }
        long[][] want = java.util.stream.IntStream.range(0, blocks.length / 2).mapToObj(i -> new long[]{blocks[2 * i], blocks[2 * i + 1]})
                .sorted(java.util.Comparator.comparingLong(b -> -b[1])).toArray(long[][]::new);
        long[][] got = new SequencesClustering(new SeqStore(new String[]{text}), null, blocks.clone(), true,
                SequencesClustering.MODE_CONTAIN).getSequenceOffsets();
        TestRunner.ok("longest blocks first, equal ones as they come", Arrays.deepEquals(want, got));
    }

    /** Which calibration windows hold a common k-mer. */
    private static void sharing(Random rnd) {
        final int windows = 130;                       // three words of the bit rows
        final int perWindow = 40;
        long[][] key = new long[windows][perWindow];
        long[][] tagged = new long[windows][perWindow];
        for (int w = 0; w < windows; w++) {
            for (int i = 0; i < perWindow; i++) {
                key[w][i] = (i < 2) ? w % 3 : rnd.nextInt(60000);     // a few shared, some repeated
                if (w % 5 == 0 && i < 2) {
                    key[w][i] = 100000 + w;                           // twice in one window only
                }
                if (i > 30) {
                    key[w][i] <<= 34;                                 // other partitions of the sort
                }
                tagged[w][i] = key[w][i] << SequencesClustering.WINDOW_BITS | w;
            }
        }
        long[][] got = SequencesClustering.markSharing(windows, windows * perWindow, w -> tagged[w].clone());
        int wrong = 0, yes = 0;
        for (int a = 0; a < windows; a++) {
            for (int b = 0; b < windows; b++) {
                if (a == b) {
                    continue;
                }
                final long[] other = key[b];
                boolean want = Arrays.stream(key[a]).anyMatch(x -> Arrays.stream(other).anyMatch(y -> x == y));
                boolean is = (got[a][b >>> 6] >>> b & 1L) != 0;
                wrong += (want == is) ? 0 : 1;
                yes += want ? 1 : 0;
            }
        }
        TestRunner.eq("windows sharing a k-mer are found by the sort", 0, wrong);
        TestRunner.ok("the fixture has both kinds of pairs", yes > 100 && yes < windows * (windows - 1) - 100);
    }

    /** The scan with early rejection decides as the full cosine, also right at the floor. */
    private static void windowScan(Random rnd) {
        int differ = 0, hits = 0, atFloor = 0;
        for (int t = 0; t < 600; t++) {
            int scale = (t % 4 == 0) ? 60000 : 6;          // large counts leave the int range
            int nWin = (t % 3 == 0) ? 1 + rnd.nextInt(2) : 9;   // sparse and dense route
            int[][] windows = new int[nWin][DIMS];
            for (int[] w : windows) {
                fill(rnd, w, scale);
            }
            int[] cand = new int[DIMS];
            fill(rnd, cand, scale);
            if (t % 5 == 0) {
                Arrays.fill(cand, rnd.nextInt(200), DIMS, 0);           // no counts beyond some slot
            }
            int[][] c = sparse(cand);
            if (c[0].length < 8) {
                continue;
            }
            double best = 0;
            for (int[] w : windows) {
                int[][] s = sparse(w);
                best = Math.max(best, SequencesClustering.cosineMerge(s[0], s[1], 0, s[0].length, norm(w),
                        c[0], c[1], 0, c[0].length, norm(cand)));
            }
            SequencesClustering.Windows fast = new SequencesClustering.Windows(windows);
            double floor = 0.45 + 0.3 * rnd.nextDouble();
            boolean got = matches(fast, c, cand, floor);
            differ += (got == (best > floor)) ? 0 : 1;
            hits += got ? 1 : 0;
            // the score itself is not above the floor, the next smaller number is
            atFloor += (!matches(fast, c, cand, best) && matches(fast, c, cand, Math.nextDown(best))) ? 0 : 1;
        }
        TestRunner.eq("early rejection decides as the full cosine", 0, differ);
        TestRunner.eq("also when the floor is the score itself", 0, atFloor);
        TestRunner.ok("the fixture has hits and misses", hits > 50 && hits < 500);
    }

    private static boolean matches(SequencesClustering.Windows windows, int[][] c, int[] cand, double floor) {
        return SequencesClustering.anyWindowMatches(windows, c[0], c[1], 0, c[0].length, norm(cand), floor);
    }

    private static void fill(Random rnd, int[] v, int scale) {
        for (int i = 0; i < v.length; i++) {
            v[i] = (rnd.nextInt(3) == 0) ? 0 : rnd.nextInt(scale);
        }
    }

    private static double norm(int[] v) {
        long acc = 0;
        for (int x : v) {
            acc += (long) x * x;
        }
        return Math.sqrt((double) acc);
    }

    private static int[][] sparse(int[] v) {
        int[] idx = new int[v.length], val = new int[v.length];
        int n = 0;
        for (int i = 0; i < v.length; i++) {
            if (v[i] > 0) {
                idx[n] = i;
                val[n++] = v[i];
            }
        }
        return new int[][]{Arrays.copyOf(idx, n), Arrays.copyOf(val, n)};
    }

    /** -contain through the k-mer index against the pairwise comparison of the k-mer sets. */
    private static void containment(Random rnd) {
        String[] unit = new String[14];
        for (int i = 0; i < unit.length; i++) {
            unit[i] = dna(rnd, 150 + rnd.nextInt(900));
        }
        List<String> refs = new ArrayList<>();
        for (int i = 0; i < unit.length; i += 2) {
            refs.add(mutate(rnd, unit[i], 3));
            refs.add(Dna.ComplementDNA(unit[i]));
            refs.add(unit[i] + dna(rnd, 40));
            refs.add(unit[i]);                             // ties: the shorter, then the earlier entry
            refs.add(dna(rnd, 60));                        // too short to be used
        }
        StringBuilder sb = new StringBuilder();
        List<Long> blocks = new ArrayList<>();
        for (int i = 0; i < 700; i++) {
            String u = unit[rnd.nextInt(unit.length)];
            int from = rnd.nextInt(u.length() / 2), len = 60 + rnd.nextInt(u.length() / 2 - 40);
            String copy = (i % 10 == 0) ? dna(rnd, 100) : mutate(rnd, u.substring(from, Math.min(u.length(), from + len)), rnd.nextInt(25));
            if (i % 3 == 0) {
                copy = Dna.ComplementDNA(copy);
            }
            if (i % 50 == 0) {
                copy = copy + unit[(i / 50) % unit.length] + "nn" + Dna.ComplementDNA(copy);   // both strands of a k-mer
            }
            blocks.add((long) sb.length());
            blocks.add((long) copy.length());
            sb.append(copy).append(dna(rnd, 20));
        }
        long[] offsets = blocks.stream().mapToLong(Long::longValue).toArray();
        SeqStore store = new SeqStore(new String[]{sb.toString()});
        String[] lib = refs.toArray(new String[0]);

        SequencesClustering index = contain(store, lib, offsets, KmerIndex.MAX_WORDS);
        SequencesClustering pairs = contain(store, lib, offsets, -1);
        TestRunner.eq("containment by index: same number of clusters", pairs.getClusterCount(), index.getClusterCount());
        TestRunner.eq("same blocks, strands and ids", Arrays.toString(pairs.getClusterIds()), Arrays.toString(index.getClusterIds()));
        TestRunner.eq("same library names", Arrays.toString(pairs.getReferenceIds()), Arrays.toString(index.getReferenceIds()));
        long negative = Arrays.stream(index.getClusterIds()).filter(c -> c < 0).count();
        long named = Arrays.stream(index.getReferenceIds()).filter(r -> r > 0).count();
        TestRunner.ok("the fixture has families, both strands and library names",
                index.getClusterCount() > 8 && negative > 50 && named > 3);
    }

    /** More blocks than the index counts at a time, in families whose members stand in all stretches. */
    private static void manyBlocks(Random rnd) {
        final int families = 25, n = 2 * KmerIndex.STRETCH + 500;
        String[] unit = new String[families];
        StringBuilder sb = new StringBuilder();
        long[] at = new long[families];
        for (int f = 0; f < families; f++) {
            unit[f] = dna(rnd, 400);
            at[f] = sb.length();
            sb.append(unit[f]).append(Dna.ComplementDNA(unit[f]));
        }
        // The blocks overlap: the longest of a family is all of it, the others are parts of either strand.
        long[] offsets = new long[2 * n];
        int[] family = new int[n];
        for (int i = 0; i < n; i++) {
            int f = (i < families) ? i : rnd.nextInt(families), len = (i < families) ? 400 : 60 + rnd.nextInt(330);
            family[i] = f;
            offsets[2 * i] = at[f] + (i < families ? 0 : 400 * rnd.nextInt(2) + rnd.nextInt(400 - len));
            offsets[2 * i + 1] = len;
        }
        SeqStore store = new SeqStore(new String[]{sb.toString()});
        SequencesClustering c = contain(store, new String[0], offsets, KmerIndex.MAX_WORDS);
        long[][] block = c.getSequenceOffsets();
        int[] ids = c.getClusterIds();
        int wrong = 0;
        for (int j = 0; j < n; j++) {
            long in = block[j][0] % 800;
            int f = (int) (block[j][0] / 800);
            wrong += (Math.abs(ids[j]) == Math.abs(ids[f]) && (ids[j] < 0) == (in >= 400)) ? 0 : 1;
        }
        TestRunner.eq("every block of several stretches is in its family, with its strand", 0, wrong);
        TestRunner.eq("and there are no other families", families + 3, c.getClusterCount());
    }

    /**
     * Regression: a copy joined its family only when half of its k-mers were intact, which
     * copies more than some 6 % apart do not have. Both routes must gather them, with the
     * strand and the library name, and leave out a block that shares only a part.
     */
    private static void divergedCopies(Random rnd) {
        String unit = dna(rnd, 1200);
        StringBuilder sb = new StringBuilder(unit);
        List<Long> blocks = new ArrayList<>(List.of(0L, 1200L));
        for (int i = 1; i <= 20; i++) {
            String copy = mutate(rnd, unit.substring(0, 1200 - 20 * i), 18);         // 13.5 % of the bases change
            if (i % 2 == 0) {
                copy = Dna.ComplementDNA(copy);
            }
            if (i == 20) {
                copy = unit.substring(0, 250) + dna(rnd, 550);
            }
            sb.append(dna(rnd, 50));
            blocks.add((long) sb.length());
            blocks.add((long) copy.length());
            sb.append(copy);
        }
        long[] offsets = blocks.stream().mapToLong(Long::longValue).toArray();
        SeqStore store = new SeqStore(new String[]{sb.toString()});
        String[] lib = {dna(rnd, 1500), Dna.ComplementDNA(mutate(rnd, unit, 18))};
        int[] want = new int[21];
        for (int i = 0; i < 20; i++) {
            want[i] = (i > 0 && i % 2 == 0) ? -3 : 3;
        }
        for (long limit : new long[]{KmerIndex.MAX_WORDS, -1}) {
            SequencesClustering c = contain(store, lib, offsets, limit);
            String how = limit < 0 ? " (pairwise)" : " (index)";
            TestRunner.eq("diverged copies join with their strand, a partial one does not" + how, want, c.getClusterIds());
            TestRunner.eq("a diverged library entry names them" + how, 2, c.getReferenceIds()[3]);
        }
        for (boolean parallel : new boolean[]{true, false}) {
            SequencesClustering c = new SequencesClustering(store, lib, offsets.clone(), parallel, SequencesClustering.MODE_PROFILE);
            String how = parallel ? "" : " (one thread)";
            TestRunner.eq("the default measure gathers them too" + how, want, c.getClusterIds());
            TestRunner.eq("and gives them the library name" + how, 2, c.getReferenceIds()[3]);
        }
    }

    /** The default measure goes by k-mers, and by composition alone when there is no index for them. */
    private static void defaultMeasure(Random rnd) {
        StringBuilder sb = new StringBuilder();
        List<Long> blocks = new ArrayList<>();
        String[] unit = {dna(rnd, 1500), dna(rnd, 1400)};
        for (int i = 0; i < 24; i++) {
            sb.append(dna(rnd, 600));
            blocks.add((long) sb.length());
            String copy = mutate(rnd, unit[i % 2], 4);
            blocks.add((long) copy.length());
            sb.append(i % 3 == 0 ? Dna.ComplementDNA(copy) : copy);
        }
        long[] offsets = blocks.stream().mapToLong(Long::longValue).toArray();
        SeqStore store = new SeqStore(new String[]{sb.toString()});
        long before = SequencesClustering.containmentIndexLimit;
        for (long limit : new long[]{before, -1}) {
            SequencesClustering.containmentIndexLimit = limit;
            try {
                SequencesClustering c = new SequencesClustering(store, unit, offsets.clone(), true, SequencesClustering.MODE_PROFILE);
                String how = limit < 0 ? " (composition alone)" : "";
                int[] ids = c.getClusterIds();
                long[][] at = c.getSequenceOffsets();
                int members = 0, mixed = 0;
                for (int i = 0; i < ids.length; i++) {
                    members += (ids[i] != 0) ? 1 : 0;
                    for (int j = 0; j < i; j++) {        // copies of the two units alternate
                        mixed += (ids[i] != 0 && Math.abs(ids[i]) == Math.abs(ids[j])
                                && (blocks.indexOf(at[i][0]) / 2 + blocks.indexOf(at[j][0]) / 2) % 2 != 0) ? 1 : 0;
                    }
                }
                TestRunner.ok("most copies have a family" + how + ": " + members, members >= (limit < 0 ? 18 : 24));
                if (limit >= 0) {                  // composition may join unrelated blocks of so small an input
                    TestRunner.eq("no family holds both units", 0, mixed);
                    int[] names = c.getReferenceIds();
                    TestRunner.ok("the families are named", names.length == 5 && names[3] == 1 && names[4] == 2);
                    SequencesClustering k = contain(store, unit, offsets, before);
                    TestRunner.eq("the default finds the families of -contain", k.getClusterIds(), ids);
                    TestRunner.eq("and names them alike", k.getReferenceIds(), names);
                }
            } finally {
                SequencesClustering.containmentIndexLimit = before;
            }
        }
    }

    /** After some blocks were cut only a part is clustered again; here that must give the same as all of them anew. */
    private static void again() {
        Random rnd = new Random(41);
        String u = dna(rnd, 700), v = dna(rnd, 1400), w = dna(rnd, 900), x = dna(rnd, 800);
        List<String> blocks = new ArrayList<>(List.of(
                v + dna(rnd, 700),                               // takes the next one, which has all of v too
                v + u, w + x));                                  // these two are cut
        for (int i = 0; i < 5; i++) {
            String copy = mutate(rnd, u.substring(0, 600 - 10 * i), 3);          // a family that the piece u takes over
            blocks.add(i % 2 == 0 ? Dna.ComplementDNA(copy) : copy);
            blocks.add(mutate(rnd, w.substring(20 * i), 3));                     // their seed is cut
            blocks.add(i < 3 ? mutate(rnd, x.substring(20 * i), 3) : Dna.ComplementDNA(mutate(rnd, x, 3)));
            blocks.add(dna(rnd, 500 + i));                                       // alone
        }
        String y = dna(rnd, 1000);                                               // a family that stays as it is
        for (int i = 0; i < 6; i++) {
            blocks.add(i % 3 == 1 ? Dna.ComplementDNA(y.substring(30 * i)) : mutate(rnd, y.substring(30 * i), 3));
        }
        StringBuilder sb = new StringBuilder();
        List<Long> before = new ArrayList<>(), after = new ArrayList<>();
        for (int i = 0; i < blocks.size(); i++) {
            sb.append(dna(rnd, 100));
            long at = sb.length(), length = blocks.get(i).length(), cut = (i == 1) ? v.length() : (i == 2) ? w.length() : length;
            before.addAll(List.of(at, length));
            after.addAll(List.of(at, cut));
            if (cut < length) {
                after.addAll(List.of(at + cut, length - cut));
            }
            sb.append(blocks.get(i));
        }
        SeqStore store = new SeqStore(new String[]{sb.toString()});
        String[] lib = {dna(rnd, 900), y, u};
        long[] old = before.stream().mapToLong(Long::longValue).toArray(), now = after.stream().mapToLong(Long::longValue).toArray();
        long limit = SequencesClustering.containmentIndexLimit;
        for (int way = 0; way < 3; way++) {
            String how = new String[]{"", " (one thread)", " (pairwise)"}[way];
            int mode = (way == 2) ? SequencesClustering.MODE_CONTAIN : SequencesClustering.MODE_PROFILE;
            SequencesClustering.containmentIndexLimit = (way == 2) ? -1 : limit;
            try {
                SequencesClustering first = new SequencesClustering(store, lib, old.clone(), way != 1, mode);
                SequencesClustering part = first.again(now);
                SequencesClustering all = new SequencesClustering(store, lib, now.clone(), way != 1, mode);
                TestRunner.eq("four families before the cuts, five after" + how, "4 5", (first.getClusterCount() - 3) + " " + (all.getClusterCount() - 3));
                TestRunner.eq("the blocks in the same order" + how, Arrays.deepToString(all.getSequenceOffsets()), Arrays.deepToString(part.getSequenceOffsets()));
                TestRunner.eq("the same families and strands" + how, all.getClusterIds(), part.getClusterIds());
                TestRunner.eq("the same number of families" + how, all.getClusterCount(), part.getClusterCount());
                TestRunner.eq("the same names" + how, all.getReferenceIds(), part.getReferenceIds());
                TestRunner.eq("nothing cut, nothing changed" + how, all.getClusterIds(), part.again(now).getClusterIds());
            } finally {
                SequencesClustering.containmentIndexLimit = limit;
            }
        }
        SequencesClustering.containmentIndexLimit = -1;
        try {
            SequencesClustering part = new SequencesClustering(store, lib, old.clone(), true, SequencesClustering.MODE_PROFILE).again(now);
            TestRunner.eq("by composition: every block once", now.length / 2, part.getClusterIds().length);
            TestRunner.eq("by composition: a name for every family", part.getClusterCount(), part.getReferenceIds().length);
        } finally {
            SequencesClustering.containmentIndexLimit = limit;
        }
    }

    /** The name of the family that these blocks make up, as the number of the library entry; -1 if they are not one family. */
    private static String name(Random rnd, String[] lib, List<String> blocks) {
        StringBuilder sb = new StringBuilder();
        long[] offsets = new long[2 * blocks.size()];
        for (int i = 0; i < blocks.size(); i++) {
            sb.append(dna(rnd, 100));
            offsets[2 * i] = sb.length();
            offsets[2 * i + 1] = blocks.get(i).length();
            sb.append(blocks.get(i));
        }
        SeqStore store = new SeqStore(new String[]{sb.toString()});
        StringBuilder names = new StringBuilder();
        for (SequencesClustering c : new SequencesClustering[]{contain(store, lib, offsets, KmerIndex.MAX_WORDS), contain(store, lib, offsets, -1)}) {
            boolean one = c.getClusterCount() == 4 && Arrays.stream(c.getClusterIds()).allMatch(id -> Math.abs(id) == 3);
            names.append(one ? c.getReferenceIds()[3] : -1).append(' ');
        }
        return names.toString().trim();
    }

    /** A family is named by its members, not by the longest one that is like some library entry. */
    private static void votes() {
        Random rnd = new Random(59);
        String a = dna(rnd, 900), b = dna(rnd, 700), u = dna(rnd, 1000);
        List<String> blocks = new ArrayList<>(List.of(a + b));
        for (int i = 0; i < 5; i++) {
            blocks.add(mutate(rnd, b.substring(10 * i), 3));
        }
        TestRunner.eq("most of the family outvote its longest block", "2 2", name(rnd, new String[]{a, b}, blocks));
        TestRunner.eq("the longest block alone, if the others are like nothing", "1 1", name(rnd, new String[]{a, dna(rnd, 700)}, blocks));

        blocks = new ArrayList<>(List.of(dna(rnd, 1100) + b));
        for (int i = 0; i < 3; i++) {
            blocks.add(Dna.ComplementDNA(mutate(rnd, b.substring(10 * i), 3)));
        }
        TestRunner.eq("members of the other strand vote too", "1 1", name(rnd, new String[]{b}, blocks));

        String stray = u.substring(300, 420);
        String[] lib = {stray + dna(rnd, 180)};                  // the short member is like it, the others are not
        for (int n : new int[]{3, 60}) {
            blocks = new ArrayList<>(List.of(u, stray));
            for (int i = 1; i < n; i++) {
                blocks.add(mutate(rnd, u.substring(i), 3));
            }
            TestRunner.eq("one short member among " + n, n == 3 ? "1 1" : "0 0", name(rnd, lib, blocks));
        }

        String unit = dna(rnd, 300);
        blocks = new ArrayList<>(List.of(unit.repeat(200)));
        for (int i = 0; i < 3; i++) {
            blocks.add(mutate(rnd, unit.substring(i), 3));
        }
        TestRunner.eq("a long tandem array does not count for more than its unit", "1 1", name(rnd, new String[]{unit}, blocks));

        blocks = new ArrayList<>(List.of(a + b));
        for (int i = 0; i < 2500; i++) {
            blocks.add(b.substring(i % 300, i % 300 + 200));
        }
        TestRunner.eq("a large family votes by some of its members", "2 2", name(rnd, new String[]{a, b}, blocks));
    }

    private static SequencesClustering contain(SeqStore store, String[] lib, long[] offsets, long limit) {
        long before = SequencesClustering.containmentIndexLimit;
        SequencesClustering.containmentIndexLimit = limit;
        try {
            return new SequencesClustering(store, lib, offsets.clone(), true, SequencesClustering.MODE_CONTAIN);
        } finally {
            SequencesClustering.containmentIndexLimit = before;
        }
    }

    private static String mutate(Random rnd, String s, int percent) {
        char[] c = s.toCharArray();
        for (int i = 0; i < c.length; i++) {
            if (rnd.nextInt(100) < percent) {
                c[i] = "acgt".charAt(rnd.nextInt(4));
            }
        }
        return new String(c);
    }

    /** The rows of the family table, against one search per cluster. */
    private static void familyRows() {
        Random rnd = new Random(77);
        int bad = 0;
        for (int t = 0; t < 50; t++) {
            int ncl = 3 + rnd.nextInt(12);
            int[] q = rnd.ints(rnd.nextInt(80), 0, ncl).map(id -> id < 3 ? 0 : rnd.nextBoolean() ? id : -id).toArray();
            long[][] d = new long[q.length][];
            for (int i = 0; i < d.length; i++) {
                d[i] = new long[]{rnd.nextLong(1L << 40), 1 + rnd.nextInt(5000)};
            }
            long[][] rows = TotalRepeatsSearching.familyRows(d, q, ncl);
            bad += (rows.length == ncl - 1) ? 0 : 1;
            for (int j = 2; j <= ncl; j++) {
                java.util.List<Long> want = new java.util.ArrayList<>();
                for (int i = 0; i < q.length; i++) {
                    if (Math.abs(q[i] == 0 ? 2 : q[i]) == j) {
                        want.add(d[i][0]);
                        want.add(q[i] < 0 ? -d[i][1] : d[i][1]);
                    }
                }
                bad += want.equals(java.util.Arrays.stream(rows[j - 2]).boxed().toList()) ? 0 : 1;
            }
        }
        TestRunner.eq("the family table lists every cluster in block order", 0, bad);
    }

    static String dna(Random rnd, int n) {
        StringBuilder sb = new StringBuilder(n);
        for (int i = 0; i < n; i++) {
            sb.append("acgt".charAt(rnd.nextInt(4)));
        }
        return sb.toString();
    }
}
