import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;
import java.util.function.IntFunction;
import java.util.stream.IntStream;

/**
 * Which items (repeat blocks, library entries) hold which k-mers. The holders of each k-mer
 * are listed one after another, as {@code item | strand | part} in 4 bytes per distinct
 * k-mer per item.
 *
 * <p>It answers "how many k-mers does each item share with this set" for all items at
 * once, by visiting only the items that do share one. Intersecting the sets pair by pair
 * gives the same counts, but reads both sets in full for every pair, and nearly all
 * pairs of repeat blocks share nothing.
 *
 * <p>A k-mer and its reverse complement are stored under one key, the smaller code, and a
 * strand bit says which of the two the item holds. One lookup therefore counts matches
 * in both orientations. k must be odd, so that no k-mer is its own reverse complement.
 *
 * <p>The part tells roughly where in the item the k-mer stands. An item is divided into
 * {@link #PARTS} parts; those that hold shared k-mers show whether these can stand along
 * the whole item, without a look at its sequence.
 *
 * <p>The index is by far the largest thing in the memory while repeats are clustered. For
 * short k-mers the code is the number of the list, and the lists are made in place: first
 * their lengths, then their contents. Long k-mers, and few, are sorted and searched for.
 */
final class KmerIndex {

    /** Largest number of entries in one index: the length limit of a Java array. */
    static final long MAX_WORDS = Integer.MAX_VALUE - 16;

    /** Parts of an item. */
    static final int PARTS = 16;
    private static final long ALL_PARTS = (1L << PARTS) - 1;
    /** The number of a part, 1 to PARTS; 0 = several parts or not known. */
    private static final int PART_BITS = 5;
    /** A bit for the part with this number. */
    private static final long[] PART = new long[1 << PART_BITS];

    static {
        Arrays.fill(PART, ALL_PARTS);
        for (int p = 1; p <= PARTS; p++) {
            PART[p] = 1L << (p - 1);
        }
    }

    /** Up to this k there is a list for every code, 16 MB for k = 11, if there are four k-mers to each on average. */
    private static final int MAX_DIRECT_K = 13;
    /** The counts of so many items stay in the cache of a processor core, see {@link #count}. */
    static final int STRETCH = 1 << 14;
    /** The lists are made and thinned out by so many tasks. */
    private static final int TASKS = 64;

    private final int k;
    private final int partBits;        // the lowest bits of an entry; above them strand and item number
    private int[] size;                // distinct k-mers per item, before any filtering
    private int largeEnd;              // no item from here on is too large for the packed counts of a tally

    private final long[] keys;         // the k-mer of every list, ascending; null = its code is the number of the list
    private final int[] range;         // range[r]: the first key with the top bits r or higher
    private final int rangeShift;
    private final int[] first;         // first[g] .. first[g + 1] of data are list g, its items ascending
    private final int[] data;

    private KmerIndex(int k, int partBits, int[] size, long[] keys, int[] first, int[] data) {
        this.k = k;
        this.partBits = partBits;
        this.keys = keys;
        this.first = first;
        this.data = data;
        setSizes(size);
        if (keys == null) {
            range = null;
            rangeShift = 0;
            return;
        }
        final int bits = Math.min(2 * k, Math.max(1, 30 - Integer.numberOfLeadingZeros(keys.length + 1)));   // 2 to 8 keys each
        rangeShift = 2 * k - bits;
        range = new int[(1 << bits) + 1];
        for (int r = 0, at = 0; r < range.length; r++) {
            while (at < keys.length && keys[at] >>> rangeShift < r) {
                at++;
            }
            range[r] = at;
        }
    }

    private void setSizes(int[] sizes) {
        size = sizes;
        largeEnd = sizes.length;
        while (largeEnd > 0 && sizes[largeEnd - 1] <= Tally.MAX_PACKED) {
            largeEnd--;
        }
    }

    /**
     * @param items      number of items
     * @param k          k-mer length, odd
     * @param minHolders k-mers held fewer times than this are left out of the index
     * @param total      upper bound on the number of k-mers of all items together
     * @param kmers      the distinct k-mers of an item, 2 bits per base (a=0, c=1, g=2,
     *                   t=3), in any order; called twice per item, from several threads.
     *                   The bits above may hold the number of the part, from 1, where the
     *                   item has the k-mer
     * @return the index, or null when a k-mer, an item number and a strand do not fit in
     *         one word, or the index would not fit in one array
     */
    static KmerIndex build(int items, int k, int minHolders, long total, IntFunction<long[]> kmers) {
        final int numberBits = 33 - Integer.numberOfLeadingZeros(items);   // item < all ones; + strand
        if (2 * k + numberBits > 63 || numberBits > 31 || total > MAX_WORDS) {
            return null;
        }
        final boolean direct = k <= MAX_DIRECT_K && total >= 1L << (2 * k + 2);
        final int partBits = (numberBits + PART_BITS <= 31 && (direct || 2 * k + numberBits + PART_BITS <= 63)) ? PART_BITS : 0;
        final long codeMask = (1L << (2 * k)) - 1;
        final int[] size = new int[items];
        // key | item | strand | part
        final IntFunction<long[]> words = i -> {
            final long[] codes = kmers.apply(i);
            size[i] = codes.length;
            final long[] w = new long[codes.length];
            for (int j = 0; j < w.length; j++) {
                final long code = codes[j] & codeMask, rc = reverseComplement(code, k);
                final long part = (partBits > 0) ? codes[j] >>> (2 * k) : 0;
                w[j] = Math.min(code, rc) << (direct ? 32 : numberBits + partBits)
                        | ((long) i << 1 | (rc < code ? 1 : 0)) << partBits | part;
            }
            return w;
        };
        return direct ? listed(items, k, partBits, minHolders, size, words)
                : sorted(items, k, partBits, numberBits + partBits, minHolders, total, size, words);
    }

    /** A list for every code. The words have the k-mer in the upper half. */
    private static KmerIndex listed(int items, int k, int partBits, int minHolders, int[] size, IntFunction<long[]> words) {
        final int lists = 1 << (2 * k);
        final int[] first = new int[lists + 1];
        eachWord(items, k, words, (w, from, to) -> {
            for (int i = from; i < to; i++) {
                first[(int) (w[i] >>> 32)]++;
            }
        });

        // From here first[g] is where the next entry of list g goes; negative = left out.
        int at = 0;
        for (int g = 0; g < lists; g++) {
            final int n = first[g];
            first[g] = (n < minHolders) ? ~at : at;
            at = Math.addExact(at, (n < minHolders) ? 0 : n);
        }
        final int[] data = new int[at];
        eachWord(items, k, words, (w, from, to) -> {
            for (int i = from; i < to; i++) {
                final int g = (int) (w[i] >>> 32);
                if (first[g] >= 0) {
                    data[first[g]++] = (int) w[i];
                }
            }
        });
        // Now it is the end of list g, which is the start of the next one.
        for (int g = lists; g > 0; g--) {
            first[g] = (first[g - 1] < 0) ? ~first[g - 1] : first[g - 1];
        }
        first[0] = 0;
        eachTask(lists, (from, to) -> {
            for (int g = from; g < to; g++) {
                if (first[g + 1] - first[g] > 1) {
                    Arrays.sort(data, first[g], first[g + 1]);
                }
            }
        });
        return new KmerIndex(k, partBits, size, null, first, data);
    }

    /** Lists for the k-mers that occur. The words have the k-mer above the lowest entryBits. */
    private static KmerIndex sorted(int items, int k, int partBits, int entryBits, int minHolders, long total,
            int[] size, IntFunction<long[]> words) {
        final long[] w = Partitions.sort(items, 2 * k + entryBits, total, words).data;
        int lists = 0, entries = 0;
        for (int at = 0, to; at < w.length; at = to) {
            to = endOfList(w, at, entryBits);
            if (to - at >= minHolders) {
                lists++;
                entries += to - at;
            }
        }
        final long[] keys = new long[lists];
        final int[] first = new int[lists + 1], data = new int[entries];
        int g = 0, n = 0;
        for (int at = 0, to; at < w.length; at = to) {
            to = endOfList(w, at, entryBits);
            if (to - at >= minHolders) {
                keys[g] = w[at] >>> entryBits;
                for (int i = at; i < to; i++) {
                    data[n++] = (int) (w[i] & (1L << entryBits) - 1);
                }
                first[++g] = n;
            }
        }
        return new KmerIndex(k, partBits, size, keys, first, data);
    }

    private static int endOfList(long[] w, int at, int entryBits) {
        final long key = w[at] >>> entryBits;
        int to = at + 1;
        while (to < w.length && w[to] >>> entryBits == key) {
            to++;
        }
        return to;
    }

    /** What is done with words from .. to - 1 of a buffer. */
    private interface Step {
        void accept(long[] words, int from, int to);
    }

    /**
     * All words of all items, in no order, from several threads. The words are first dealt by
     * the top bits of the k-mer, and handed on when there are some of a kind: the lists of these
     * are close together in the memory, and no other thread is given any at the same time.
     */
    private static void eachWord(int items, int k, IntFunction<long[]> words, Step step) {
        final int kindBits = Math.min(10, 2 * k), kinds = 1 << kindBits, shift = 32 + 2 * k - kindBits, each = 32;
        final Object[] lock = new Object[kinds];
        Arrays.setAll(lock, i -> new Object());
        // The items may be sorted by size, so every task takes some of all sizes.
        IntStream.range(0, TASKS).parallel().forEach(t -> {
            final long[] buffer = new long[kinds * each];
            final int[] n = new int[kinds];
            for (int i = t; i < items; i += TASKS) {
                for (long w : words.apply(i)) {
                    final int kind = (int) (w >>> shift);
                    buffer[kind * each + n[kind]] = w;
                    if (++n[kind] == each) {
                        synchronized (lock[kind]) {
                            step.accept(buffer, kind * each, kind * each + each);
                        }
                        n[kind] = 0;
                    }
                }
            }
            for (int kind = 0; kind < kinds; kind++) {
                synchronized (lock[kind]) {
                    step.accept(buffer, kind * each, kind * each + n[kind]);
                }
            }
        });
    }

    private interface Stretch {
        void visit(int from, int to);
    }

    /** Divides 0 .. n - 1 among the tasks. */
    private static void eachTask(int n, Stretch stretch) {
        IntStream.range(0, TASKS).parallel().forEach(t -> stretch.visit(border(n, t), border(n, t + 1)));
    }

    private static int border(int n, int task) {
        return (int) ((long) n * task / TASKS);
    }

    /** Number of items. */
    int items() {
        return size.length;
    }

    /** Number of distinct k-mers of an item. */
    int size(int item) {
        return size[item];
    }

    /**
     * The lists of the k-mers that are in the index, each as {@code list << 1 | strand}. The
     * random memory access of a query happens here, so it can be done ahead, in parallel.
     */
    int[] locate(long[] codes) {
        final int[] found = new int[codes.length];
        int n = 0;
        for (long code : codes) {
            final long rc = reverseComplement(code, k);
            final int g = list(Math.min(code, rc));
            if (g >= 0 && first[g] < first[g + 1]) {
                found[n++] = g << 1 | (rc < code ? 1 : 0);
            }
        }
        return Arrays.copyOf(found, n);
    }

    private int list(long key) {
        if (keys == null) {
            return (int) key;
        }
        final int r = (int) (key >>> rangeShift);
        return Arrays.binarySearch(keys, range[r], range[r + 1], key);
    }

    /** Counts, for every item, the located k-mers it shares in either orientation. */
    void count(int[] located, Tally tally) {
        count(located, from(located, 0), tally, 0, items());
    }

    /** Where the entries of this item and the later ones begin in the lists that {@link #locate} found. */
    int[] from(int[] located, int item) {
        final int[] next = new int[located.length];
        for (int l = 0; l < next.length; l++) {
            final int g = located[l] >>> 1;
            next[l] = start(first[g], first[g + 1], item);
        }
        return next;
    }

    /**
     * {@link #count(int[], Tally)} over the items lo .. hi - 1. An item has the number
     * item - lo in the tally, which must be clear.
     *
     * <p>The counts of all items may be far more than the processor cache holds, and a query
     * meets them in no order. It is then faster to go through them in stretches of
     * {@link #STRETCH} items, one after another.
     *
     * @param next where the entries of these items begin, see {@link #from}; afterwards
     *             where those of item hi do
     */
    void count(int[] located, int[] next, Tally tally, int lo, int hi) {
        final int[] data = this.data, size = this.size, touched = tally.touched;
        final long[] shared = tally.shared;
        final int itemShift = partBits + 1, partMask = (1 << partBits) - 1;
        final long limit = (long) hi << itemShift;
        final boolean large = lo < largeEnd;
        int n = 0;
        for (int l = 0; l < located.length; l++) {
            final int loc = located[l], strand = loc & 1, end = first[(loc >>> 1) + 1];
            int at = next[l];
            for (int entry; at < end && (entry = data[at]) < limit; at++) {      // the items of a list ascend
                final int item = entry >>> itemShift, own = item - lo;
                final long row = shared[own];
                touched[n] = own;
                n += (int) ((row | -row) >>> 63) ^ 1;            // if row == 0; a branch could not be predicted
                final int side = 16 * ((entry >>> partBits ^ strand) & 1);
                final long part = PART[entry & partMask] << (32 + side);
                if (!large || size[item] <= Tally.MAX_PACKED) {
                    shared[own] = row + (1L << side) | part;
                } else {
                    shared[own] = row | 1L << side | part;
                    tally.addLarge(own, side != 0);
                }
            }
            next[l] = at;
        }
        tally.n = n;
    }

    /** The first entry of a list that is of this item or a later one. */
    private int start(int lo, int hi, int item) {
        while (item > 0 && lo < hi) {
            final int mid = (lo + hi) >>> 1;
            if (data[mid] >>> (partBits + 1) < item) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        return lo;
    }

    /** Tells which items still matter. */
    interface Filter {
        boolean live(int item);
    }

    /**
     * Removes all items but the live ones, and the k-mers that only one of them holds. The
     * others are numbered anew without gaps, in the same order: there are fewer entries and
     * fewer stretches to go through then. What {@link #locate} found before is void. Not
     * while other threads use the index.
     *
     * @return the former numbers of the items
     */
    int[] keep(Filter filter) {
        final int[] former = IntStream.range(0, size.length).filter(filter::live).toArray();
        final int[] number = new int[size.length], kept = new int[former.length];
        Arrays.fill(number, -1);
        for (int i = 0; i < former.length; i++) {
            number[former[i]] = i;
            kept[i] = size[former[i]];
        }
        // Every task moves the entries of its lists together, then the stretches of the tasks are.
        final int lists = first.length - 1, itemShift = partBits + 1, rest = (1 << itemShift) - 1;
        final int[] begin = new int[TASKS + 1], end = new int[TASKS], shift = new int[TASKS];
        Arrays.setAll(begin, t -> first[border(lists, t)]);
        IntStream.range(0, TASKS).parallel().forEach(t -> {
            final int last = border(lists, t + 1);
            int n = begin[t];
            for (int g = border(lists, t); g < last; g++) {
                final int from = first[g], to = (g + 1 == last) ? begin[t + 1] : first[g + 1];
                first[g] = n;
                for (int at = from; at < to; at++) {
                    final int item = number[data[at] >>> itemShift];
                    if (item >= 0) {
                        data[n++] = item << itemShift | data[at] & rest;
                    }
                }
                n = (n - first[g] < 2) ? first[g] : n;
            }
            end[t] = n;
        });
        int n = 0;
        for (int t = 0; t < TASKS; t++) {
            System.arraycopy(data, begin[t], data, n, end[t] - begin[t]);
            shift[t] = begin[t] - n;
            n += end[t] - begin[t];
        }
        IntStream.range(0, TASKS).parallel().forEach(t -> {
            for (int g = border(lists, t); g < border(lists, t + 1); g++) {
                first[g] -= shift[t];
            }
        });
        first[lists] = n;
        setSizes(kept);
        return former;
    }

    /** Reverse complement of a k-mer packed 2 bits per base with complement 3 - b. */
    static long reverseComplement(long code, int k) {
        long r = Long.reverse(~code);                                         // all bits reversed ...
        r = (r >>> 1 & 0x5555555555555555L) | (r & 0x5555555555555555L) << 1;   // ... pairs put right
        return r >>> (64 - 2 * k);
    }

    /** Shared k-mers per item, for one query at a time, and the items that have any. */
    static final class Tally {

        /** The count of an item with more k-mers does not fit in 16 bits. */
        private static final int MAX_PACKED = (1 << 16) - 1;

        /**
         * Four numbers of 16 bits for every item: its k-mers in the orientation of the query,
         * those in the other, and the parts of the item where the former and the latter stand.
         */
        private final long[] shared;
        private final Map<Integer, int[]> large = new HashMap<>();     // the two counts of items that need more bits
        final int[] touched;                   // the first n are the items
        int n;

        Tally(int items) {
            shared = new long[items];
            touched = new int[items + 1];      // the place after the last item is written to as well
        }

        int same(int item) {
            final int[] counts = large.isEmpty() ? null : large.get(item);
            return (counts != null) ? counts[0] : (int) shared[item] & MAX_PACKED;
        }

        int opposite(int item) {
            final int[] counts = large.isEmpty() ? null : large.get(item);
            return (counts != null) ? counts[1] : (int) shared[item] >>> 16;
        }

        /** The parts of the item with shared k-mers in one of the orientations, a bit for each. */
        int parts(int item, boolean opposite) {
            return (int) (shared[item] >>> (opposite ? 48 : 32) & ALL_PARTS);
        }

        private void addLarge(int item, boolean opposite) {
            large.computeIfAbsent(item, i -> new int[2])[opposite ? 1 : 0]++;
        }

        void clear() {
            for (int i = 0; i < n; i++) {
                shared[touched[i]] = 0;
            }
            n = 0;
            large.clear();
        }
    }

    /**
     * Words sorted in parallel, without a second array: they are dealt by their top bits
     * into the ranges of the final array, and each range is sorted on its own. Ranges
     * that fit in the processor cache also sort faster than one long array.
     */
    static final class Partitions {

        /** At most 4096 partitions: dealing into more of them misses the cache and the TLB. */
        private static final int MAX_TOP_BITS = 12;

        final long[] data;
        private final int[] start;             // start[p] .. start[p + 1] hold partition p, sorted

        private Partitions(long[] data, int[] start) {
            this.data = data;
            this.start = start;
        }

        /**
         * @param bits  number of significant bits of a word
         * @param total upper bound on the number of words, at most {@link #MAX_WORDS}
         * @param words the words of an item, the same at each of the two calls
         */
        static Partitions sort(int items, int bits, long total, IntFunction<long[]> words) {
            final int top = Math.min(bits, Math.max(4, Math.min(MAX_TOP_BITS, 56 - Long.numberOfLeadingZeros(total + 1))));
            final int shift = bits - top;
            final int parts = 1 << top;
            final int tasks = Math.max(1, Math.min(items, 32));

            // Every task deals every tasks-th item; its own counters give it its own places.
            final int[][] next = new int[tasks][parts];
            IntStream.range(0, tasks).parallel().forEach(t -> {
                for (int i = t; i < items; i += tasks) {
                    for (long w : words.apply(i)) {
                        next[t][(int) (w >>> shift)]++;
                    }
                }
            });
            final int[] start = new int[parts + 1];
            int at = 0;
            for (int p = 0; p < parts; p++) {
                start[p] = at;
                for (int t = 0; t < tasks; t++) {
                    int n = next[t][p];
                    next[t][p] = at;
                    at = Math.addExact(at, n);
                }
            }
            start[parts] = at;
            final long[] data = new long[at];
            IntStream.range(0, tasks).parallel().forEach(t -> {
                for (int i = t; i < items; i += tasks) {
                    for (long w : words.apply(i)) {
                        data[next[t][(int) (w >>> shift)]++] = w;
                    }
                }
            });
            IntStream.range(0, parts).parallel().forEach(p -> Arrays.sort(data, start[p], start[p + 1]));
            return new Partitions(data, start);
        }

        /** Visits the partitions one after another or several at a time. */
        void forEachRange(RangeVisitor visitor) {
            IntStream.range(0, start.length - 1).parallel().forEach(p -> visitor.range(start[p], start[p + 1]));
        }

        interface RangeVisitor {
            void range(int from, int to);
        }
    }
}
