import java.util.Arrays;
import java.util.Random;
import java.util.TreeSet;

/** The k-mer index of -contain against plain set intersections. */
final class KmerIndexTest {

    private KmerIndexTest() {
    }

    static void run() {
        TestRunner.suite("KmerIndex");
        Random rnd = new Random(17);

        int wrong = 0;
        for (int t = 0; t < 2000; t++) {
            int k = 1 + rnd.nextInt(31);
            long code = rnd.nextLong() & ((1L << (2 * k)) - 1), want = 0;
            for (int i = 0; i < k; i++) {
                want = want << 2 | (3 - (code >>> (2 * i) & 3));
            }
            wrong += (KmerIndex.reverseComplement(code, k) == want) ? 0 : 1;
        }
        TestRunner.eq("reverse complement of packed k-mers", 0, wrong);

        // k = 5 gives few distinct k-mers, so sets overlap a lot; k = 21 spreads the keys
        for (int k : new int[]{5, 21}) {
            long[][] sets = new long[90][];
            long total = 0;
            long[] pool = rnd.longs(400, 0, 1L << (2 * k)).toArray();
            for (int i = 0; i < sets.length; i++) {
                TreeSet<Long> s = new TreeSet<>();
                for (int j = (i % 9 == 0) ? 0 : rnd.nextInt(80); j > 0; j--) {
                    long x = pool[rnd.nextInt(pool.length)];
                    s.add(rnd.nextBoolean() ? x : KmerIndex.reverseComplement(x, k));
                }
                sets[i] = s.stream().mapToLong(Long::longValue).toArray();
                total += sets[i].length;
            }
            KmerIndex index = KmerIndex.build(sets.length, k, 1, total, i -> sets[i]);
            KmerIndex.Tally tally = new KmerIndex.Tally(sets.length);
            int bad = 0;
            for (int q = 0; q < sets.length; q++) {
                index.count(index.locate(sets[q]), tally);
                bad += differing(tally, sets, q, k, 0);
                tally.clear();
            }
            TestRunner.eq("shared k-mers in both orientations, k = " + k, 0, bad);

            // items leave for good, in two steps; k-mers held once are not in the index
            KmerIndex live = KmerIndex.build(sets.length, k, 2, total, i -> sets[i]);
            bad = 0;
            for (int q = 0; q < sets.length; q++) {
                final int first = q / 30 * 30;
                live.countLive(live.locate(sets[q]), tally, item -> item >= first);
                for (int i = first; i < sets.length; i++) {
                    bad += (i == q || tally.same[i] == shared(sets[q], sets[i], k, false)) ? 0 : 1;
                    bad += (i == q || tally.opposite[i] == shared(sets[q], sets[i], k, true)) ? 0 : 1;
                }
                for (int i = 0; i < first; i++) {
                    bad += tally.same[i] + tally.opposite[i];
                }
                tally.clear();
            }
            TestRunner.eq("the same while items are being removed, k = " + k, 0, bad);
            TestRunner.eq("set sizes count every k-mer, k = " + k, sets[1].length, live.size(1));
        }
        // Many k-mers, most of them in a few narrow ranges, the sets in no order.
        long[][] sets = new long[40][];
        for (int i = 0; i < sets.length; i++) {
            long[] codes = new long[3000];
            for (int j = 0; j < codes.length; j++) {
                codes[j] = (j % 4 == 0) ? rnd.nextLong(1L << 22) : (1L << 21) + rnd.nextInt(6000);
            }
            sets[i] = SequencesClustering.hashDedup(codes, codes.length);
        }
        KmerIndex skewed = KmerIndex.build(sets.length, 11, 2, 120000, i -> sets[i]);
        KmerIndex.Tally tally = new KmerIndex.Tally(sets.length);
        int bad = 0;
        for (int q = 0; q < sets.length; q++) {
            skewed.count(skewed.locate(sets[q]), tally);
            for (int i = 0; i < sets.length; i++) {
                long[] sorted = sets[i].clone();
                Arrays.sort(sorted);
                bad += (i == q || tally.same[i] == shared(sets[q], sorted, 11, false)) ? 0 : 1;
                bad += (i == q || tally.opposite[i] == shared(sets[q], sorted, 11, true)) ? 0 : 1;
            }
            tally.clear();
        }
        TestRunner.eq("unevenly spread k-mers are found", 0, bad);

        bad = 0;
        for (int m : new int[]{0, 1, 2, 15, 16, 17, 1000, 4096, 50, SequencesClustering.MAX_HASHED, SequencesClustering.MAX_HASHED + 1}) {
            for (int range : new int[]{1, 1 + m / 3, 1 << 22}) {
                long[] a = rnd.longs(m, 0, range).toArray();
                long[] want = Arrays.stream(a).sorted().distinct().toArray();
                long[] got = SequencesClustering.hashDedup(a, m);
                Arrays.sort(got);
                bad += Arrays.equals(want, got) ? 0 : 1;
            }
        }
        TestRunner.eq("distinct k-mers without sorting", 0, bad);
        TestRunner.ok("an index of no k-mers finds nothing",
                KmerIndex.build(3, 11, 1, 0, i -> new long[0]).locate(new long[]{1, 2, 3}).length == 0);
        TestRunner.ok("k-mers and items that do not fit in a word are refused",
                KmerIndex.build(100000, 23, 1, 10, i -> new long[0]) == null);
        TestRunner.ok("more words than an array holds are refused",
                KmerIndex.build(3, 11, 1, 1L << 31, i -> new long[0]) == null);
    }

    private static int differing(KmerIndex.Tally tally, long[][] sets, int q, int k, int from) {
        int bad = 0;
        for (int i = from; i < sets.length; i++) {
            bad += (tally.same[i] == shared(sets[q], sets[i], k, false)) ? 0 : 1;
            bad += (tally.opposite[i] == shared(sets[q], sets[i], k, true)) ? 0 : 1;
        }
        return bad;
    }

    private static int shared(long[] a, long[] b, int k, boolean opposite) {
        return (int) Arrays.stream(a).map(x -> opposite ? KmerIndex.reverseComplement(x, k) : x)
                .filter(x -> Arrays.binarySearch(b, x) >= 0).count();
    }
}
