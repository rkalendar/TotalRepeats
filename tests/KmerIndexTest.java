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

        // k = 5 gives few distinct k-mers, so sets overlap a lot; k = 21 spreads the keys; k = 27 leaves no bits for the parts
        for (int k : new int[]{5, 21, 27}) {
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
            total = (k == 5) ? 1 << 12 : total;                     // enough for a list per code
            KmerIndex index = KmerIndex.build(sets.length, k, 1, total, i -> sets[i]);
            KmerIndex.Tally tally = new KmerIndex.Tally(sets.length);
            int bad = 0;
            for (int q = 0; q < sets.length; q++) {
                index.count(index.locate(sets[q]), tally);
                bad += differing(tally, sets, q, k, 0);
                tally.clear();
            }
            TestRunner.eq("shared k-mers in both orientations, k = " + k, 0, bad);

            // the same in stretches of the items, from any item on
            bad = 0;
            for (int q = 0; q < sets.length; q++) {
                bad += inStretches(index, tally, sets, q, k, q % 7 * 11, 0, 1 + q % 40);
            }
            TestRunner.eq("the same in stretches, k = " + k, 0, bad);

            // items leave for good; k-mers held once are not in the index
            KmerIndex live = KmerIndex.build(sets.length, k, 2, total, i -> sets[i]);
            bad = 0;
            int before = 0;                                      // items that are gone from the index: the others moved up
            for (int q = 0; q < sets.length; q++) {
                final int first = q / 30 * 30;
                if (q == 60) {
                    int[] former = live.keep(item -> item >= first);
                    bad += (former.length == sets.length - first && former[0] == first && live.items() == former.length) ? 0 : 1;
                    before = first;
                }
                final int now = before;
                bad += inStretches(live, tally, sets, q, k, first, now, 1 + q % 40);
                for (int i = now; i < sets.length; i++) {
                    bad += live.size(i - now) == sets[i].length ? 0 : 1;
                }
            }
            TestRunner.eq("the same while items are being removed, k = " + k, 0, bad);
            TestRunner.eq("set sizes count every k-mer, k = " + k, sets[61].length, live.size(1));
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
                bad += (i == q || tally.same(i) == shared(sets[q], sorted, 11, false)) ? 0 : 1;
                bad += (i == q || tally.opposite(i) == shared(sets[q], sorted, 11, true)) ? 0 : 1;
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
        // The parts: every place of a k-mer must be in a part that the tally reports.
        String text = SequencesClusteringTest.dna(rnd, 900) + "acgtacggtca".repeat(20);
        int positions = text.length() - 11 + 1, partLength = SharedRuns.partLength(positions);
        long[] inParts = SequencesClustering.inParts(text, 0, positions, 11);
        // Few k-mers are sorted, many are listed by their code. The bound on their number decides.
        for (long total : new long[]{2 * positions, 1 << 24}) {
            String how = (total == 1 << 24) ? ", listed" : ", sorted";
            KmerIndex parts = KmerIndex.build(2, 11, 1, total, i -> inParts);
            bad = 0;
            for (long word : inParts) {
                long code = word & (1L << 22) - 1;
                KmerIndex.Tally one = new KmerIndex.Tally(2);
                parts.count(parts.locate(new long[]{code}), one);
                StringBuilder kmer = new StringBuilder();
                for (int b = 20; b >= 0; b -= 2) {
                    kmer.append("acgt".charAt((int) (code >>> b) & 3));
                }
                int want = 0;
                for (int p = text.indexOf(kmer.toString()); p >= 0; p = text.indexOf(kmer.toString(), p + 1)) {
                    want |= 1 << p / partLength;
                }
                int got = one.parts(1, false);
                bad += (want != 0 && got == (Integer.bitCount(want) == 1 ? want : (1 << KmerIndex.PARTS) - 1)) ? 0 : 1;
            }
            TestRunner.eq("a k-mer is reported in its part of the item" + how, 0, bad);
        }
        TestRunner.eq("the k-mers in parts are the distinct k-mers",
                java.util.stream.IntStream.range(0, positions).mapToObj(p -> text.substring(p, p + 11)).distinct().count(), (long) inParts.length);

        // More shared k-mers than 16 bits count, in an item that is not the first.
        long[] many = java.util.stream.LongStream.range(0, 1 << 22).filter(c -> c < KmerIndex.reverseComplement(c, 11)).limit(150000).toArray();
        long[] mixed = Arrays.stream(many).map(c -> (c % 3 == 0) ? KmerIndex.reverseComplement(c, 11) : c).toArray();
        for (long total : new long[]{400000, 1 << 24}) {
            String how = (total == 1 << 24) ? ", listed" : ", sorted";
            KmerIndex large = KmerIndex.build(3, 11, 1, total, i -> (i == 1) ? mixed : Arrays.copyOf(many, 70000 * (i / 2) + 5));
            KmerIndex.Tally big = new KmerIndex.Tally(3);
            large.count(large.locate(many), big);
            long turned = Arrays.stream(many).filter(c -> c % 3 == 0).count();
            TestRunner.eq("large counts are exact" + how, (many.length - turned) + " " + turned + " 5 70005",
                    big.same(1) + " " + big.opposite(1) + " " + big.same(0) + " " + big.same(2));
            big.clear();
            TestRunner.eq("and cleared" + how, 0, big.same(1) + big.opposite(1) + big.same(2));
            int[] found = large.locate(many);
            large.count(found, large.from(found, 1), big, 1, 3);
            TestRunner.eq("and exact from a later item on" + how, (many.length - turned) + " " + turned + " 70005",
                    big.same(0) + " " + big.opposite(0) + " " + big.same(1));
        }

        TestRunner.ok("an index of no k-mers finds nothing",
                KmerIndex.build(3, 11, 1, 0, i -> new long[0]).locate(new long[]{1, 2, 3}).length == 0);
        TestRunner.ok("k-mers and items that do not fit in a word are refused",
                KmerIndex.build(100000, 23, 1, 10, i -> new long[0]) == null);
        TestRunner.ok("more words than an array holds are refused",
                KmerIndex.build(3, 11, 1, 1L << 31, i -> new long[0]) == null);
    }

    /**
     * Wrong counts of set q over the sets first .. end, a stretch at a time. The first {@code gone} sets
     * have left the index. The count of a set with itself is not looked at: it may have k-mers no other has.
     */
    private static int inStretches(KmerIndex index, KmerIndex.Tally tally, long[][] sets, int q, int k,
            int first, int gone, int stretch) {
        int bad = 0;
        int[] located = index.locate(sets[q]), next = index.from(located, first - gone);
        for (int lo = first - gone; lo < index.items(); lo += stretch) {
            int hi = Math.min(index.items(), lo + stretch);
            index.count(located, next, tally, lo, hi);
            bad += Arrays.stream(tally.touched, 0, tally.n).distinct().count() == tally.n ? 0 : 1;
            int any = 0;
            for (int i = lo; i < hi; i++) {
                int same = tally.same(i - lo), opposite = tally.opposite(i - lo), set = i + gone;
                bad += (set == q || same == shared(sets[q], sets[set], k, false)) ? 0 : 1;
                bad += (set == q || opposite == shared(sets[q], sets[set], k, true)) ? 0 : 1;
                any += (same + opposite > 0) ? 1 : 0;
            }
            bad += (any == tally.n) ? 0 : 1;
            tally.clear();
            for (int i = 0; i < hi - lo; i++) {
                bad += tally.same(i) + tally.opposite(i) + tally.parts(i, false) + tally.parts(i, true);
            }
        }
        return bad;
    }

    private static int differing(KmerIndex.Tally tally, long[][] sets, int q, int k, int from) {
        int bad = 0;
        for (int i = from; i < sets.length; i++) {
            bad += (tally.same(i) == shared(sets[q], sets[i], k, false)) ? 0 : 1;
            bad += (tally.opposite(i) == shared(sets[q], sets[i], k, true)) ? 0 : 1;
        }
        return bad;
    }

    private static int shared(long[] a, long[] b, int k, boolean opposite) {
        return (int) Arrays.stream(a).map(x -> opposite ? KmerIndex.reverseComplement(x, k) : x)
                .filter(x -> Arrays.binarySearch(b, x) >= 0).count();
    }
}
