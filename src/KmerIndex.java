import java.util.Arrays;
import java.util.function.IntFunction;
import java.util.stream.IntStream;

/**
 * Which items (repeat blocks, library entries) hold which k-mers: one sorted array of
 * {@code k-mer | item | strand} words, 8 bytes per distinct k-mer per item.
 *
 * <p>It answers "how many k-mers does each item share with this set" for all items at
 * once, by visiting only the items that do share one. Intersecting the sets pair by pair
 * gives the same counts, but reads both sets in full for every pair, and nearly all
 * pairs of repeat blocks share nothing.
 *
 * <p>A k-mer and its reverse complement are stored under one key, the smaller code, and a
 * strand bit says which of the two the item holds. One lookup therefore counts matches
 * in both orientations. k must be odd, so that no k-mer is its own reverse complement.
 */
final class KmerIndex {

    /** Largest number of words in one index: the length limit of a Java array. */
    static final long MAX_WORDS = Integer.MAX_VALUE - 16;

    private final int k;
    private final int itemBits;        // bits below the k-mer: item number and strand
    private final long itemMask;
    private final int[] size;          // distinct k-mers per item, before any filtering
    private final Partitions words;

    private KmerIndex(int k, int itemBits, int[] size, Partitions words) {
        this.k = k;
        this.itemBits = itemBits;
        this.itemMask = (1L << itemBits) - 1;
        this.size = size;
        this.words = words;
    }

    /**
     * @param items      number of items
     * @param k          k-mer length, odd
     * @param minHolders k-mers held fewer times than this are left out of the index
     * @param total      upper bound on the number of k-mers of all items together
     * @param kmers      the distinct k-mers of an item, 2 bits per base (a=0, c=1, g=2,
     *                   t=3), in any order that is the same each time; called twice
     *                   per item, from several threads
     * @return the index, or null when a k-mer, an item number and a strand do not fit in
     *         one word, or the index would not fit in one array
     */
    static KmerIndex build(int items, int k, int minHolders, long total, IntFunction<long[]> kmers) {
        final int itemBits = 33 - Integer.numberOfLeadingZeros(items);   // item < all ones; + strand
        if (2 * k + itemBits > 63 || total > MAX_WORDS) {
            return null;
        }
        final int[] size = new int[items];
        final Partitions words = Partitions.sort(items, 2 * k + itemBits, total, i -> {
            final long[] codes = kmers.apply(i);
            size[i] = codes.length;
            final long[] w = new long[codes.length];
            for (int j = 0; j < w.length; j++) {
                final long rc = reverseComplement(codes[j], k);
                w[j] = (Math.min(codes[j], rc) << itemBits) | ((long) i << 1) | (rc < codes[j] ? 1 : 0);
            }
            return w;
        });
        if (minHolders > 1) {
            words.dropSmallGroups(itemBits, minHolders);
        }
        words.divide(itemBits);
        return new KmerIndex(k, itemBits, size, words);
    }

    /** Number of distinct k-mers of an item. */
    int size(int item) {
        return size[item];
    }

    /**
     * Where the holders of each k-mer are listed, for the k-mers that are in the index.
     * Each result is {@code position << 1 | strand}. The random memory access of a query
     * happens here, so it can be done ahead, in parallel.
     */
    long[] locate(long[] codes) {
        final long[] found = new long[codes.length];
        int n = 0;
        for (long code : codes) {
            final long rc = reverseComplement(code, k);
            final long key = Math.min(code, rc);
            final int at = words.lowerBound(key << itemBits);
            if (at >= 0 && words.data[at] >>> itemBits == key) {
                found[n++] = ((long) at << 1) | (rc < code ? 1 : 0);
            }
        }
        return Arrays.copyOf(found, n);
    }

    /** Counts, for every item, the located k-mers it shares in either orientation. */
    void count(long[] located, Tally tally) {
        for (long loc : located) {
            final int strand = (int) loc & 1;
            int at = (int) (loc >>> 1);
            final long key = words.data[at] >>> itemBits;
            for (; at < words.data.length && words.data[at] >>> itemBits == key; at++) {
                final int entry = (int) (words.data[at] & itemMask);
                tally.add(entry >>> 1, (entry & 1) == strand);
            }
        }
    }

    /** Tells which items still matter to {@link #countLive}. */
    interface Filter {
        boolean live(int item);
    }

    /**
     * {@link #count} over the live items, which also removes the others from the lists it
     * passes, so each of them is met there only once. An item must never become live
     * again. Changes the index: not for use from several threads.
     */
    void countLive(long[] located, Tally tally, Filter filter) {
        final long[] data = words.data;
        for (long loc : located) {
            final int strand = (int) loc & 1;
            final int from = (int) (loc >>> 1);
            final long key = data[from] >>> itemBits;
            int kept = from, at = from;
            for (; at < data.length && data[at] >>> itemBits == key; at++) {
                final long word = data[at];
                if ((word & itemMask) == itemMask) {
                    break;                             // the rest of the list was removed before
                }
                final int entry = (int) (word & itemMask);
                if (filter.live(entry >>> 1)) {
                    data[kept++] = word;
                    tally.add(entry >>> 1, (entry & 1) == strand);
                }
            }
            // Same k-mer, item number all ones: keeps the array sorted and ends the list.
            Arrays.fill(data, kept, at, (key << itemBits) | itemMask);
        }
    }

    /** Reverse complement of a k-mer packed 2 bits per base with complement 3 - b. */
    static long reverseComplement(long code, int k) {
        long r = Long.reverse(~code);                                         // all bits reversed ...
        r = (r >>> 1 & 0x5555555555555555L) | (r & 0x5555555555555555L) << 1;   // ... pairs put right
        return r >>> (64 - 2 * k);
    }

    /** Shared k-mers per item, and the items that have any. */
    static final class Tally {

        final int[] same, opposite;    // in the orientation of the query, and in the other
        final int[] touched;
        int n;

        Tally(int items) {
            same = new int[items];
            opposite = new int[items];
            touched = new int[items];
        }

        private void add(int item, boolean sameStrand) {
            if ((same[item] | opposite[item]) == 0) {
                touched[n++] = item;
            }
            if (sameStrand) {
                same[item]++;
            } else {
                opposite[item]++;
            }
        }

        void clear() {
            for (int i = 0; i < n; i++) {
                same[touched[i]] = 0;
                opposite[touched[i]] = 0;
            }
            n = 0;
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
        private final int[] start;             // start[p] .. end[p] hold partition p, sorted
        private final int[] end;
        private final int shift;
        private int[] fine;                    // first word of every range of equal top bits, see divide
        private int fineShift;

        private Partitions(long[] data, int[] start, int shift) {
            this.data = data;
            this.start = start;
            this.end = Arrays.copyOfRange(start, 1, start.length);
            this.shift = shift;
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
            return new Partitions(data, start, shift);
        }

        /** Visits the partitions one after another or several at a time. */
        void forEachRange(RangeVisitor visitor) {
            IntStream.range(0, end.length).parallel().forEach(p -> visitor.range(start[p], end[p]));
        }

        interface RangeVisitor {
            void range(int from, int to);
        }

        /** Removes the groups of equal {@code word >>> lowBits} with fewer than {@code min} words. */
        private void dropSmallGroups(int lowBits, int min) {
            IntStream.range(0, end.length).parallel().forEach(p -> {
                int kept = start[p];
                for (int from = start[p], to; from < end[p]; from = to) {
                    to = from + 1;
                    while (to < end[p] && data[to] >>> lowBits == data[from] >>> lowBits) {
                        to++;
                    }
                    if (to - from >= min) {
                        System.arraycopy(data, from, data, kept, to - from);
                        kept += to - from;
                    }
                }
                // What is left over must not look like part of the last group.
                Arrays.fill(data, kept, end[p], -1L);
                end[p] = kept;
            });
        }

        /**
         * Prepares {@link #lowerBound}: notes where the words of finer ranges start, eight words
         * to a range on average, so that a search ends within one or two cache lines.
         *
         * @param lowBits bits of a word that a search does not depend on
         */
        private void divide(int lowBits) {
            long words = 0;
            for (int p = 0; p < end.length; p++) {
                words += end[p] - start[p];
            }
            final int parts = Integer.numberOfTrailingZeros(end.length);
            final int more = Math.max(0, Math.min(shift - lowBits, 61 - Long.numberOfLeadingZeros(words + 1) - parts));
            fineShift = shift - more;
            fine = new int[end.length << more];
            IntStream.range(0, end.length).parallel().forEach(p -> {
                int at = start[p];
                for (int r = p << more; r < (p + 1) << more; r++) {
                    while (at < end[p] && data[at] >>> fineShift < r) {
                        at++;
                    }
                    fine[r] = at;
                }
            });
        }

        /** Position of the first word not below {@code word} in its partition, or -1. */
        private int lowerBound(long word) {
            final int p = (int) (word >>> shift), r = (int) (word >>> fineShift);
            int lo = fine[r], hi = (r + 1 < fine.length && (r + 1) >>> (shift - fineShift) == p) ? fine[r + 1] : end[p];
            while (lo < hi) {
                final int mid = (lo + hi) >>> 1;
                if (data[mid] < word) {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            return (lo < end[p]) ? lo : -1;
        }
    }
}
