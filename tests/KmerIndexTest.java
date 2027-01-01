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

        // k = 5 gives few distinct k-mers, so sets overlap a lot; with k = 7 few codes have a list, and the lists are numbered;
        // k = 21 spreads the keys; k = 27 leaves no bits for the parts
        for (int k : new int[]{5, 7, 21, 27}) {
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
            total = (k == 5) ? 1 << 12 : (k == 7) ? 1 << 13 : total;     // enough for a list per code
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
        int bad = 0;
        for (long total : new long[]{120000, 1 << 21}) {             // sorted, and dealt into numbered lists
            KmerIndex skewed = KmerIndex.build(sets.length, 11, 2, total, i -> sets[i]);
            KmerIndex.Tally tally = new KmerIndex.Tally(sets.length);
            bad = 0;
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
            TestRunner.eq("unevenly spread k-mers are found, of up to " + total, 0, bad);
        }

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
        // The parts: the tally reports those from the first place of a k-mer to the last one.
        String twice = SequencesClusteringTest.dna(rnd, 150), text = twice + SequencesClusteringTest.dna(rnd, 400) + twice
                + SequencesClusteringTest.dna(rnd, 200) + "acgtacggtca".repeat(20);
        int positions = text.length() - 11 + 1, partLength = SharedRuns.partLength(positions);
        long[] inParts = SequencesClustering.inParts(text, 0, positions, 11);
        int turn = 0;
        long atOnce = KmerIndex.dealtAtOnce;
        // Few k-mers are sorted, many are listed by their code. The bound on their number decides.
        // With millions of items an entry has fewer bits for the parts: some are not known then.
        // The k-mers of the first look are kept for the second one, or asked for again.
        for (int items : new int[]{2, 2, 2, 1 << 23, 1 << 23}) {
            boolean listed = turn++ > 0, many = items > 2, twiceAsked = turn % 2 == 0;
            KmerIndex.dealtAtOnce = twiceAsked ? 1 << 20 : 1 << 26;
            KmerIndex parts = KmerIndex.build(items, 11, 1, listed ? 1 << 24 : 2 * positions, i -> (i < items - 2) ? new long[0] : inParts);
            bad = 0;
            int unknown = 0, several = 0;
            for (long word : inParts) {
                long code = word & (1L << 22) - 1;
                KmerIndex.Tally one = new KmerIndex.Tally(2);
                KmerIndex.Located found = parts.from(parts.locate(new long[]{code}), items - 2);
                parts.count(found, one, items - 2, items);
                StringBuilder kmer = new StringBuilder();
                for (int b = 20; b >= 0; b -= 2) {
                    kmer.append("acgt".charAt((int) (code >>> b) & 3));
                }
                int first = text.indexOf(kmer.toString()) / partLength, last = text.lastIndexOf(kmer.toString()) / partLength;
                int want = (2 << last) - (1 << first), got = one.parts(1, false);
                several += (first < last) ? 1 : 0;
                unknown += (got != want && got == KmerIndex.ALL_PARTS) ? 1 : 0;
                bad += (got == want || (many && last > first + 1 && got == KmerIndex.ALL_PARTS)) ? 0 : 1;
            }
            String which = (many ? ", many items" : listed ? ", listed" : ", sorted") + (listed && twiceAsked ? ", asked twice" : "");
            TestRunner.eq("a k-mer is reported in its parts of the item" + which, 0, bad);
            TestRunner.ok("k-mers in several parts: " + several + ", not known: " + unknown, several > 100 && (unknown > 50) == many);
        }
        KmerIndex.dealtAtOnce = atOnce;
        TestRunner.eq("the k-mers in parts are the distinct k-mers",
                java.util.stream.IntStream.range(0, positions).mapToObj(p -> text.substring(p, p + 11)).distinct().count(), (long) inParts.length);

        // The same table serves one text after another, and must be clear for each.
        bad = 0;
        for (int t = 0; t < 400; t++) {
            String s = SequencesClusteringTest.dna(rnd, 11 + rnd.nextInt(t % 20 == 0 ? 9000 : 400)) + "ac".repeat(rnd.nextInt(40));
            s = (t % 3 == 0) ? s.replace("gt", "gn") + s : s;
            int n = s.length() - 10 - t % 2, length = SharedRuns.partLength(n);
            java.util.Map<Long, int[]> want = new java.util.HashMap<>();
            for (int p = 0; p < n; p++) {
                long code = 0;
                for (int i = p; i < p + 11 && code >= 0; i++) {
                    int b = "acgt".indexOf(s.charAt(i));
                    code = (b < 0) ? -1 : code << 2 | b;
                }
                if (code >= 0) {
                    want.computeIfAbsent(code, c -> new int[]{0, 0});
                    int[] parts = want.get(code);
                    parts[0] = (parts[1] == 0) ? p / length : parts[0];
                    parts[1] = p / length + 1;
                }
            }
            long[] got = SequencesClustering.inParts(s, 0, n, 11);
            bad += (got.length == want.size()) ? 0 : 1;
            for (long w : got) {
                int[] parts = want.remove(w & (1L << 22) - 1);
                bad += (parts != null && KmerIndex.partsUpTo((int) (w >>> 22), parts[1] - 1) == (int) (w >>> 22)
                        && KmerIndex.partsUpTo(parts[0] + 1, parts[1] - 1) == (int) (w >>> 22)) ? 0 : 1;
            }
        }
        TestRunner.eq("the parts of every k-mer of one text after another", 0, bad);
        inTurns(rnd);
        fromAnyItem(rnd);
        fewerAndFewer(rnd);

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
            KmerIndex.Located found = large.from(large.locate(many), 1);
            large.count(found, big, 1, 3);
            TestRunner.eq("and exact from a later item on" + how, (many.length - turned) + " " + turned + " 70005",
                    big.same(0) + " " + big.opposite(0) + " " + big.same(1));
            big.clear();
            large.count(large.locate(Arrays.stream(many).map(c -> KmerIndex.reverseComplement(c, 11)).toArray()), big);
            TestRunner.eq("and exact for the other strand" + how, turned + " " + (many.length - turned) + " 0 5 70005",
                    big.same(1) + " " + big.opposite(1) + " " + big.same(0) + " " + big.opposite(0) + " " + big.opposite(2));
            StringBuilder each = new StringBuilder();
            found = large.locate(many);
            for (int i = 0; i < 3; i++) {
                big.clear();
                large.count(found, big, i, i + 1);
                each.append(big.same(0)).append(' ').append(big.opposite(0)).append(' ');
            }
            TestRunner.eq("and exact one item after another" + how, "5 0 " + (many.length - turned) + " " + turned + " 70005 0 ", each.toString());
        }

        TestRunner.ok("an index of no k-mers finds nothing",
                KmerIndex.build(3, 11, 1, 0, i -> new long[0]).locate(new long[]{1, 2, 3}).lists() == 0);
        TestRunner.ok("k-mers and items that do not fit in a word are refused",
                KmerIndex.build(100000, 23, 1, 10, i -> new long[0]) == null);
        TestRunner.ok("more words than an array holds are refused",
                KmerIndex.build(3, 11, 1, 1L << 31, i -> new long[0]) == null);
    }

    /** The lists are the same when their entries are dealt a few at a time, or all at once. */
    private static void inTurns(Random rnd) {
        long[][] sets = new long[700][];
        java.util.Map<Long, TreeSet<Integer>> holders = new java.util.HashMap<>();
        for (int i = 0; i < sets.length; i++) {
            sets[i] = rnd.longs(rnd.nextInt(90), 0, (i % 3 == 0) ? 300 : 1 << 14).distinct().toArray();
            for (long code : sets[i]) {
                holders.computeIfAbsent(Math.min(code, KmerIndex.reverseComplement(code, 7)), c -> new TreeSet<>()).add(2 * i);
                holders.get(Math.min(code, KmerIndex.reverseComplement(code, 7))).add(2 * i + 1);
            }
        }
        long before = KmerIndex.dealtAtOnce;
        StringBuilder bad = new StringBuilder();
        int lone = 0;
        for (long atOnce : new long[]{before, 3000, 1}) {
            KmerIndex.dealtAtOnce = atOnce;
            KmerIndex index = KmerIndex.build(sets.length, 7, 2, 1 << 16, i -> sets[i]);
            int wrong = 0;
            lone = 0;
            for (long code = 0; code < 1 << 14; code++) {
                if (KmerIndex.reverseComplement(code, 7) < code) {
                    continue;
                }
                KmerIndex.Tally tally = new KmerIndex.Tally(sets.length);
                index.count(index.locate(new long[]{code}), tally);
                TreeSet<Integer> items = new TreeSet<>();
                int entries = 0;
                for (int t = 0; t < tally.n; t++) {
                    int item = tally.touched[t];
                    items.add(2 * item);
                    items.add(2 * item + 1);
                    entries += tally.same(item) + tally.opposite(item);
                }
                TreeSet<Integer> want = holders.getOrDefault(code, new TreeSet<>());
                if (want.size() == 2 && entries == 0) {
                    lone++;                                  // held once: not in the index
                } else {
                    wrong += items.equals(want) ? 0 : 1;
                }
            }
            bad.append(wrong == 0 ? "" : atOnce + ": " + wrong + " ");
        }
        KmerIndex.dealtAtOnce = before;
        TestRunner.eq("the lists do not depend on how many entries are dealt at a time", "", bad.toString());
        TestRunner.ok("k-mers held once are left out: " + lone, lone > 500);
    }

    /** Long lists and many of them, in both orientations, from every item on, also from behind the last one. */
    private static void fromAnyItem(Random rnd) {
        // A list for each code, numbered lists, sorted k-mers, and these without a bit for the parts.
        for (int k : new int[]{5, 7, 21, 27}) {
            long[] pool = rnd.longs(900, 0, 1L << 2 * k).map(c -> Math.min(c, KmerIndex.reverseComplement(c, k))).distinct().toArray();
            // The k-mer j of the pool is held by every j-th item or so: the lists have one to hundreds of entries.
            long[][] sets = new long[250][];
            long total = 0;
            for (int i = 0; i < sets.length; i++) {
                final int item = i;
                sets[i] = java.util.stream.IntStream.range(0, pool.length).filter(j -> rnd.nextInt(1 + j % 40) == 0 || item == 249 - j % 7)
                        .mapToLong(j -> rnd.nextBoolean() ? pool[j] : KmerIndex.reverseComplement(pool[j], k)).sorted().toArray();
                total += sets[i].length;
            }
            KmerIndex index = KmerIndex.build(sets.length, k, 1, k == 7 ? 1 << 13 : total, i -> sets[i]);
            long[] query = Arrays.stream(pool).map(c -> rnd.nextBoolean() ? c : KmerIndex.reverseComplement(c, k)).toArray();
            KmerIndex.Tally tally = new KmerIndex.Tally(sets.length);
            int[] same = Arrays.stream(sets).mapToInt(s -> shared(query, s, k, false)).toArray();
            int[] opposite = Arrays.stream(sets).mapToInt(s -> shared(query, s, k, true)).toArray();
            int bad = 0, left = 0;
            final KmerIndex.Located whole = index.locate(query);
            for (int from = 0; from <= sets.length; from++) {
                // In two steps. What is counted below must not change the lists that others begin with.
                KmerIndex.Located located = index.from(index.from(whole, from / 2), from);
                left = located.lists();
                int lo = from;
                for (int hi : new int[]{Math.min(sets.length, from + 1), (from + sets.length) / 2, sets.length}) {
                    if (hi <= lo) {
                        continue;
                    }
                    index.count(located, tally, lo, hi);
                    for (int i = lo; i < hi; i++) {
                        bad += (tally.same(i - lo) == same[i] && tally.opposite(i - lo) == opposite[i]) ? 0 : 1;
                    }
                    tally.clear();
                    lo = hi;
                }
            }
            TestRunner.eq("counts from any item on, k = " + k, 0, bad);
            TestRunner.ok("no list is left behind the last item, k = " + k + ": " + left, left <= (k > 11 ? 0 : 1 << 10));
        }
    }

    /** Items leave again and again, until none is left. */
    private static void fewerAndFewer(Random rnd) {
        for (int k : new int[]{5, 7, 21}) {
            long[] pool = rnd.longs(600, 0, 1L << 2 * k).toArray();
            long[][] sets = new long[400][];
            long total = 0;
            for (int i = 0; i < sets.length; i++) {
                sets[i] = Arrays.stream(pool).filter(c -> rnd.nextInt(12) == 0).distinct().sorted().toArray();
                total += sets[i].length;
            }
            KmerIndex index = KmerIndex.build(sets.length, k, 2, k == 7 ? 1 << 13 : total, i -> sets[i]);
            KmerIndex.Tally tally = new KmerIndex.Tally(sets.length);
            long[][] now = sets;
            StringBuilder bad = new StringBuilder();
            for (int round = 0; now.length > 0; round++) {
                final int gone = (round == 7) ? 100 : 20 + 10 * round, few = now.length / 3;
                // The first ones leave together, of the others some; at last all.
                int[] former = index.keep(item -> item >= few && rnd.nextInt(100) >= gone);
                final long[][] were = now;
                now = Arrays.stream(former).mapToObj(i -> were[i]).toArray(long[][]::new);
                int wrong = (index.items() == now.length) ? 0 : 1;
                for (int i = 0; i < now.length; i++) {
                    wrong += (index.size(i) == now[i].length) ? 0 : 1;
                }
                // k-mers that one item holds now have left too
                java.util.Map<Long, Integer> holders = new java.util.HashMap<>();
                Arrays.stream(now).flatMapToLong(Arrays::stream)
                        .forEach(c -> holders.merge(Math.min(c, KmerIndex.reverseComplement(c, k)), 1, Integer::sum));
                index.count(index.locate(holders.keySet().stream().mapToLong(c -> c).toArray()), tally);
                int entries = 0;
                for (int i = 0; i < now.length; i++) {
                    entries += tally.same(i) + tally.opposite(i);
                }
                wrong += (entries == holders.values().stream().mapToInt(n -> n < 2 ? 0 : n).sum()) ? 0 : 1;
                tally.clear();
                for (int q = 0; q < now.length; q++) {
                    index.count(index.locate(now[q]), tally);
                    for (int i = 0; i < now.length; i++) {
                        wrong += (i == q || tally.same(i) == shared(now[q], now[i], k, false)) ? 0 : 1;
                        wrong += (i == q || tally.opposite(i) == shared(now[q], now[i], k, true)) ? 0 : 1;
                    }
                    tally.clear();
                }
                bad.append(wrong == 0 ? "" : "round " + round + ": " + wrong + " ");
            }
            TestRunner.eq("the counts after items left again and again, k = " + k, "", bad.toString());
        }
    }

    /**
     * Wrong counts of set q over the sets first .. end, a stretch at a time. The first {@code gone} sets
     * have left the index. The count of a set with itself is not looked at: it may have k-mers no other has.
     */
    private static int inStretches(KmerIndex index, KmerIndex.Tally tally, long[][] sets, int q, int k,
            int first, int gone, int stretch) {
        int bad = 0;
        KmerIndex.Located located = index.from(index.locate(sets[q]), first - gone);
        for (int lo = first - gone; lo < index.items(); lo += stretch) {
            int hi = Math.min(index.items(), lo + stretch);
            index.count(located, tally, lo, hi);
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
