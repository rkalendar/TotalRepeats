import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;
import java.util.concurrent.atomic.AtomicIntegerArray;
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
 * short k-mers the code is the number of the list, and the lists are put in order where they
 * stand, some at a time. Long k-mers, and few, are sorted and searched for.
 */
final class KmerIndex {

    /** Largest number of entries in one index: the length limit of a Java array. */
    static final long MAX_WORDS = Integer.MAX_VALUE - 16;

    /** Parts of an item. */
    static final int PARTS = 16;
    /** A bit for every part. */
    static final int ALL_PARTS = (1 << PARTS) - 1;
    /**
     * The parts from the first to the last one with the k-mer have a number: 1 to 16 if it stands in
     * one part only, 17 to 31 in two parts next to each other, and so on; 0 = not known. An entry has as
     * many bits for it as the item numbers leave. If the number does not fit, the parts are not known.
     */
    private static final int PART_BITS = 8;
    /** The bits of the parts with this number. */
    private static final long[] PART = new long[1 << PART_BITS];
    /** The number of the parts first .. last is at first * PARTS + last. */
    private static final byte[] PARTS_NUMBER = new byte[PARTS * PARTS];

    static {
        Arrays.fill(PART, ALL_PARTS);
        int n = 1;
        for (int more = 0; more < PARTS; more++) {
            for (int first = 0; first + more < PARTS; first++, n++) {
                PART[n] = (2L << first + more) - (1L << first);
                PARTS_NUMBER[first * PARTS + first + more] = (byte) n;
            }
        }
    }

    /** The 2 bits of every letter, or -1. */
    private static final byte[] CODE = new byte[256];

    static {
        for (int c = 0; c < CODE.length; c++) {
            CODE[c] = (byte) SequencesClustering.baseCode((char) c);
        }
    }

    /** The letters of an item. */
    interface Texts {
        /** Adds them to {@code text}, which is empty. Called twice per item, from several threads. */
        void read(int item, Text text);
    }

    /** The letters of one item after another. */
    static final class Text {

        private byte[] letters = new byte[1024];
        private int length;

        /** Adds the letters of {@code s} from {@code from} to {@code to - 1}. */
        @SuppressWarnings("deprecation")                         // getBytes: one byte of every letter, and quick
        void add(String s, int from, int to) {
            final int all = Math.addExact(length, to - from);
            if (letters.length < all) {
                letters = Arrays.copyOf(letters, (int) Math.min(MAX_WORDS, all + all / 4L));
            }
            s.getBytes(from, to, letters, length);
            length = all;
        }

        private Text of(Texts texts, int item) {
            length = 0;
            texts.read(item, this);
            return this;
        }
    }

    /**
     * The number of the parts from the first one of {@code parts} to {@code last}, a number of one part that is not before
     * them; 0 if it is not known or does not fit in so many bits.
     */
    static int partsUpTo(int parts, int last, int partBits) {
        if (parts == 0 || last == 0) {
            return 0;
        }
        final int all = PARTS_NUMBER[Long.numberOfTrailingZeros(PART[parts]) * PARTS + last - 1] & 0xff;
        return (all >>> partBits == 0) ? all : 0;
    }

    /** Up to this k there is a list for every code, 16 MB for k = 11, if there are two k-mers to each on average. */
    private static final int MAX_DIRECT_K = 13;
    /** Up to this k codes are numbers of lists, or tell them, also with fewer k-mers, if there is one to two codes. */
    private static final int MAX_NUMBERED_K = 11;
    /** The counts of so many items stay in the cache of a processor core, see {@link #count}. */
    static final int STRETCH = 1 << 14;
    /** Lists whose beginnings are looked at in one go. */
    private static final int SKIPPED = 256;
    /** The lists are made and thinned out by so many tasks. */
    private static final int TASKS = 64;
    /** The entries are dealt into 2 to this power kinds of k-mers: with more of them, dealing would miss the cache. */
    private static final int KIND_BITS = 10;

    /** In the place of an entry that is gone, behind the last one of a list: it is of no item. */
    private static final int GONE = Integer.MAX_VALUE;

    /** Entries that are dealt at a time; each needs 2 bytes more meanwhile. Tests lower it. */
    static long dealtAtOnce = Math.max(1 << 20, Runtime.getRuntime().maxMemory() / 16 / Character.BYTES);

    private final int k;
    private final int partBits;        // the lowest bits of an entry; above them strand and item number
    private int[] size;                // distinct k-mers per item, before any filtering
    private final long[][] one;        // what an entry adds to a tally, by its lowest bits, for a k-mer that is its key and for another
    private int largeEnd;              // no item from here on is too large for the packed counts of a tally

    private final long[] keys;         // the k-mer of every list, ascending; null = its code tells, or is, the number of the list
    private final int[] range;         // range[r]: the first key with the top bits r or higher
    private final int rangeShift;
    private final int[] numbers;       // the list of every code, or -1; null = see keys
    private final int[] first;         // first[g] .. first[g + 1] of data are list g, its items ascending, and GONE from there on
    private final int[] data;

    private KmerIndex(int k, int partBits, int[] size, long[] keys, int[] numbers, int[] first, int[] data) {
        this.k = k;
        this.partBits = partBits;
        this.keys = keys;
        this.numbers = numbers;
        this.first = first;
        this.data = data;
        setSizes(size);
        one = new long[2][2 << partBits];
        for (int e = 0; e < one[0].length; e++) {
            final long part = PART[e & (1 << partBits) - 1];
            for (int strand = 0; strand < 2; strand++) {
                one[strand][e] = (part << 32 | 1) << 16 * (e >>> partBits ^ strand);
            }
        }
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
     * @param total      upper bound on the number of k-mers of all items together, each counted as often as it occurs
     * @param texts      the items; letters other than a, c, g and t are in no k-mer
     * @return the index, or null when a k-mer, an item number and a strand do not fit in
     *         one word, or the index would not fit in one array
     */
    static KmerIndex build(int items, int k, int minHolders, long total, Texts texts) {
        final int numberBits = 33 - Integer.numberOfLeadingZeros(items);   // item < all ones; + strand
        if (2 * k + numberBits > 63 || numberBits > 31 || total > MAX_WORDS) {
            return null;
        }
        final boolean direct = k <= MAX_DIRECT_K && total >= 1L << (2 * k + 1) || k <= MAX_NUMBERED_K && total >= 1L << (2 * k - 1);
        final int partBits = Math.min(PART_BITS, direct ? 31 - numberBits : Math.min(31, 63 - 2 * k) - numberBits);
        return direct ? listed(items, k, partBits, minHolders, texts)
                : sorted(items, k, partBits, numberBits + partBits, minHolders, total, texts);
    }

    /**
     * A list for every code.
     *
     * <p>An entry of a list after another would wait for the main memory. So the entries are first dealt
     * into kinds, by the top bits of the k-mer, each task writing its own stretch of every kind. Then a
     * thread puts the lists of one kind together, which are close to each other and fit in its cache.
     * The entries of a kind are dealt by ascending item, and so the lists need not be sorted.
     *
     * <p>Few k-mers occur in an item more than once. They are dealt as often as they do, and become one
     * entry in their list, where they meet.
     *
     * <p>Until a kind is put together, the lower bits of its k-mers are needed too, 2 bytes for each
     * entry. If these take much of the heap, the kinds are dealt some at a time.
     */
    private static KmerIndex listed(int items, int k, int partBits, int minHolders, Texts texts) {
        final int kindBits = Math.min(KIND_BITS, 2 * k), kinds = 1 << kindBits, listBits = 2 * k - kindBits;
        final ThreadLocal<Text> text = ThreadLocal.withInitial(Text::new);
        final int[] size = new int[items];
        final int[][] next = new int[TASKS][kinds];
        eachTaskOf(items, (t, i) -> size[i] = count(text.get().of(texts, i), k, listBits, next[t]));
        final int[] from = new int[kinds + 1];
        int at = 0;
        for (int kind = 0; kind < kinds; kind++) {
            from[kind] = at;
            for (int t = 0; t < TASKS; t++) {
                final int n = next[t][kind];
                next[t][kind] = at;
                at = Math.addExact(at, n);
            }
        }
        from[kinds] = at;

        final int[] data = new int[at], first = new int[(1 << 2 * k) + 1], end = new int[kinds];
        final AtomicIntegerArray repeated = new AtomicIntegerArray(items);
        for (int a = 0, b; a < kinds; a = b) {
            for (b = a + 1; b < kinds && from[b + 1] - from[a] <= dealtAtOnce; b++) {
            }
            final int lo = a, hi = b, zero = from[a];
            final char[] list = new char[from[hi] - zero];       // the lower bits of the k-mer of an entry
            final Dealer[] dealers = new Dealer[TASKS];
            eachTaskOf(items, (t, i) -> {
                if (dealers[t] == null) {
                    dealers[t] = new Dealer(k, partBits, listBits, lo, hi, next[t], data, list, zero);
                }
                dealers[t].deal(text.get().of(texts, i), i);
            });
            IntStream.range(0, TASKS).parallel().filter(t -> dealers[t] != null).forEach(t -> dealers[t].finish());
            final ThreadLocal<Lists> own = ThreadLocal.withInitial(() -> new Lists(listBits, partBits, repeated));
            SequencesClustering.forEachInTurn(hi - lo, i -> end[lo + i] = own.get().collect(data, from[lo + i], from[lo + i + 1],
                    list, zero, minHolders, first, lo + i << listBits));
        }
        Arrays.setAll(size, i -> size[i] - repeated.get(i));

        // The entries that are left out have left gaps.
        IntStream.range(0, kinds).parallel().forEach(kind -> Arrays.fill(data, end[kind], from[kind + 1], GONE));
        first[first.length - 1] = data.length;
        if (data.length < 2 * (first.length - 1) && k <= MAX_NUMBERED_K) {
            final int[] lists = new int[kinds + 1];
            IntStream.range(0, kinds).parallel().forEach(kind
                    -> lists[kind + 1] = number(first, kind << listBits, kind + 1 << listBits, end[kind], 0, null));
            Arrays.parallelPrefix(lists, Integer::sum);
            final int[] begin = new int[lists[kinds] + 1];
            begin[lists[kinds]] = data.length;
            IntStream.range(0, kinds).parallel().forEach(kind
                    -> number(first, kind << listBits, kind + 1 << listBits, end[kind], lists[kind], begin));
            return new KmerIndex(k, partBits, size, null, first, begin, data);
        }
        return new KmerIndex(k, partBits, size, null, null, first, data);
    }

    /**
     * Gives numbers, from {@code list} on, to those lists of a kind that have entries. With few entries
     * most codes have no list, and it would take long to go through them all again and again in {@link #keep}.
     *
     * @param first where the lists lo .. hi - 1 begin, the last one ending at {@code end}; afterwards their numbers
     * @param begin gets the beginnings of the numbered lists; null = they are only counted
     * @return the next number
     */
    private static int number(int[] first, int lo, int hi, int end, int list, int[] begin) {
        for (int g = lo; g < hi; g++) {
            final boolean empty = first[g] == (g + 1 < hi ? first[g + 1] : end);
            if (begin != null) {
                if (!empty) {
                    begin[list] = first[g];
                }
                first[g] = empty ? -1 : list;
            }
            list += empty ? 0 : 1;
        }
        return list;
    }

    /** Counts the k-mers of a text by kind; returns how many there are. */
    private static int count(Text text, int k, int listBits, int[] kinds) {
        final byte[] letters = text.letters;
        final int mask = (1 << 2 * k) - 1, top = 2 * k - 2;
        int code = 0, rc = 0, valid = 0, all = 0;
        for (int i = 0; i < text.length; i++) {
            final int b = CODE[letters[i] & 0xff];
            valid = valid + 1 & ~(b >> 31);
            code = (code << 2 | b & 3) & mask;
            rc = rc >>> 2 | (~b & 3) << top;
            if (valid >= k) {
                kinds[Math.min(code, rc) >>> listBits]++;
                all++;
            }
        }
        return all;
    }

    /**
     * Deals the k-mers of the items of one task, as far as they are of the kinds lo .. hi - 1: their entries into data,
     * and the lower bits of the k-mers into list, from {@code zero} on.
     */
    private static final class Dealer {

        // A line of entries waits for each kind until it is full: the places of most kinds are not in the cache.
        private static final int LINE = 16;

        private final int k, partBits, listBits, lo, kinds, zero;
        private final int[] next, data, entries, waiting;
        private final char[] list, lists;
        private int code, rc, valid;             // the last k letters

        Dealer(int k, int partBits, int listBits, int lo, int hi, int[] next, int[] data, char[] list, int zero) {
            this.k = k;
            this.partBits = partBits;
            this.listBits = listBits;
            this.lo = lo;
            this.kinds = hi - lo;
            this.next = next;
            this.data = data;
            this.list = list;
            this.zero = zero;
            entries = new int[kinds * LINE];
            lists = new char[kinds * LINE];
            waiting = new int[kinds];
        }

        void deal(Text text, int item) {
            final int positions = text.length - k + 1;
            if (positions < 1) {
                return;
            }
            final int partLength = SharedRuns.partLength(positions);
            valid = 0;
            int at = 0;
            for (int part = 1, end = k - 1; at < text.length; part++) {
                end = Math.min(text.length, end + partLength);
                deal(text.letters, at, end, item << partBits + 1 | ((part >>> partBits == 0) ? part : 0));
                at = end;
            }
        }

        /** Deals the k-mers that end at the letters from .. to - 1, which are in one part of the item. */
        private void deal(byte[] letters, int from, int to, int entry) {
            final int k = this.k, partBits = this.partBits, listBits = this.listBits, lo = this.lo, kinds = this.kinds;
            final int mask = (1 << 2 * k) - 1, top = 2 * k - 2, low = (1 << listBits) - 1;
            final int[] entries = this.entries, waiting = this.waiting;
            final char[] lists = this.lists;
            int code = this.code, rc = this.rc, valid = this.valid;
            for (int i = from; i < to; i++) {
                final int b = CODE[letters[i] & 0xff];
                valid = valid + 1 & ~(b >> 31);
                code = (code << 2 | b & 3) & mask;
                rc = rc >>> 2 | (~b & 3) << top;
                final int key = Math.min(code, rc), kind = (key >>> listBits) - lo;
                if (valid < k || kind < 0 || kind >= kinds) {
                    continue;
                }
                final int n = waiting[kind], at = kind * LINE + n;
                entries[at] = entry | (rc - code >>> 31) << partBits;
                lists[at] = (char) (key & low);
                waiting[kind] = n + 1;
                if (n + 1 == LINE) {
                    write(kind);
                }
            }
            this.code = code;
            this.rc = rc;
            this.valid = valid;
        }

        private void write(int kind) {
            final int to = next[lo + kind], n = waiting[kind];
            System.arraycopy(entries, kind * LINE, data, to, n);
            System.arraycopy(lists, kind * LINE, list, to - zero, n);
            next[lo + kind] = to + n;
            waiting[kind] = 0;
        }

        /** Writes the entries that still wait. */
        void finish() {
            for (int kind = 0; kind < kinds; kind++) {
                write(kind);
            }
        }
    }

    /** What a thread needs to put the lists of one kind after another together. */
    private static final class Lists {

        private final int partBits;
        private final int[] begin, end;
        private int[] sorted = new int[0];
        private final AtomicIntegerArray repeated;     // by item: its k-mers that are not the first ones of their kind
        private int item, again;                 // the same for an item that is not written yet

        Lists(int listBits, int partBits, AtomicIntegerArray repeated) {
            this.partBits = partBits;
            this.repeated = repeated;
            begin = new int[1 << listBits];
            end = new int[1 << listBits];
        }

        /**
         * Puts the entries from .. to - 1 in the order of their lists, with one for each k-mer of an item, and leaves out
         * the short lists.
         * Each step is a method of its own: Java compiles small ones sooner, and there is only one index per run.
         *
         * @param number of the first list; first[number ...] get the beginnings of the lists
         * @return the end of the last list
         */
        int collect(int[] data, int from, int to, char[] list, int zero, int minHolders, int[] first, int number) {
            final int[] begin = this.begin, end = this.end;
            Arrays.fill(end, 0);
            count(list, from - zero, to - zero, end);
            if (sorted.length < to - from + end.length) {
                sorted = new int[to - from + (to - from) / 8 + end.length];
            }
            final int[] sorted = this.sorted;
            int n = 0;
            for (int l = 0; l < end.length; l++) {
                sorted[n++] = GONE;                              // before each list: no entry is of the same item
                begin[l] = n;
                n += end[l];
                end[l] = begin[l];
            }
            join(data, from, to, list, zero);
            countRepeated(0);
            return write(data, from, minHolders, first, number);
        }

        private static void count(char[] list, int from, int to, int[] n) {
            for (int j = from; j < to; j++) {
                n[list[j]]++;
            }
        }

        private void join(int[] data, int from, int to, char[] list, int zero) {
            final int[] end = this.end, sorted = this.sorted;
            final int itemShift = partBits + 1;
            for (int j = from; j < to; j++) {
                final int l = list[j - zero], entry = data[j], at = end[l];
                if ((sorted[at - 1] ^ entry) >>> itemShift == 0 && isRepeated(sorted, at, entry)) {
                    continue;
                }
                sorted[at] = entry;
                end[l] = at + 1;
            }
        }

        private int write(int[] data, int from, int minHolders, int[] first, int number) {
            final int[] begin = this.begin, end = this.end, sorted = this.sorted;
            int n = from;
            for (int l = 0; l < end.length; l++) {
                first[number + l] = n;
                final int stop = end[l];
                int at = (stop - begin[l] < minHolders) ? stop : begin[l];
                while (at < stop) {
                    data[n++] = sorted[at++];
                }
            }
            return n;
        }

        /**
         * Whether the k-mer of an entry is already in the list that ends at {@code at}, whose last entry is of the same item.
         * The one before may be for its other strand. What is there gets the parts from the first place to this one.
         */
        private boolean isRepeated(int[] sorted, int at, int entry) {
            final int there = ((sorted[at - 1] ^ entry) >>> partBits == 0) ? at - 1 : at - 2;
            if ((sorted[there] ^ entry) >>> partBits != 0) {
                return false;
            }
            final int parts = (1 << partBits) - 1;
            sorted[there] = sorted[there] & ~parts | partsUpTo(sorted[there] & parts, entry & parts, partBits);
            if (entry >>> partBits + 1 != item) {
                countRepeated(entry >>> partBits + 1);
            }
            again++;
            return true;
        }

        /** Writes the number of an item down, and begins with the next. Those of a kind come one after another. */
        private void countRepeated(int nextItem) {
            if (again > 0) {
                repeated.addAndGet(item, again);
            }
            item = nextItem;
            again = 0;
        }
    }

    /** Lists for the k-mers that occur. They are sorted as words that have the k-mer above the lowest entryBits. */
    private static KmerIndex sorted(int items, int k, int partBits, int entryBits, int minHolders, long total, Texts texts) {
        final ThreadLocal<Text> text = ThreadLocal.withInitial(Text::new);
        final long[] w = Partitions.sort(items, 2 * k + entryBits, total, i -> words(text.get().of(texts, i), k, i, partBits, entryBits)).data;
        final int[] size = new int[items];
        int words = 0;                                           // one for each k-mer of an item
        for (long word : w) {
            final int parts = (int) word & (1 << partBits) - 1;
            if (words > 0 && (w[words - 1] ^ word) >>> partBits == 0) {
                final int before = (int) w[words - 1] & (1 << partBits) - 1;
                w[words - 1] ^= before ^ partsUpTo(before, parts, partBits);
                continue;
            }
            w[words++] = word;
            size[(int) ((word & (1L << entryBits) - 1) >>> partBits + 1)]++;
        }
        int lists = 0, entries = 0;
        for (int at = 0, to; at < words; at = to) {
            to = endOfList(w, words, at, entryBits);
            if (to - at >= minHolders) {
                lists++;
                entries += to - at;
            }
        }
        final long[] keys = new long[lists];
        final int[] first = new int[lists + 1], data = new int[entries];
        int g = 0, n = 0;
        for (int at = 0, to; at < words; at = to) {
            to = endOfList(w, words, at, entryBits);
            if (to - at >= minHolders) {
                keys[g] = w[at] >>> entryBits;
                for (int i = at; i < to; i++) {
                    data[n++] = (int) (w[i] & (1L << entryBits) - 1);
                }
                first[++g] = n;
            }
        }
        return new KmerIndex(k, partBits, size, keys, null, first, data);
    }

    /** The k-mers of an item in the order of their places: key | item | strand | part. */
    private static long[] words(Text text, int k, int item, int partBits, int entryBits) {
        final int positions = text.length - k + 1;
        if (positions < 1) {
            return new long[0];
        }
        final long[] words = new long[positions];
        final int partLength = SharedRuns.partLength(positions);
        final long mask = (1L << 2 * k) - 1;
        long code = 0;
        int valid = 0, n = 0;
        for (int i = 0; i < text.length; i++) {
            final int b = CODE[text.letters[i] & 0xff];
            valid = valid + 1 & ~(b >> 31);
            code = (code << 2 | b & 3) & mask;
            if (valid < k) {
                continue;
            }
            final long rc = reverseComplement(code, k);
            final int part = (i - k + 1) / partLength + 1;
            words[n++] = Math.min(code, rc) << entryBits
                    | ((long) item << 1 | (rc < code ? 1 : 0)) << partBits | ((part >>> partBits == 0) ? part : 0);
        }
        return Arrays.copyOf(words, n);
    }

    private static int endOfList(long[] w, int words, int at, int entryBits) {
        final long key = w[at] >>> entryBits;
        int to = at + 1;
        while (to < words && w[to] >>> entryBits == key) {
            to++;
        }
        return to;
    }

    private interface Step {
        void accept(int task, int item);
    }

    /**
     * Every task goes through some items, one after the other, and the next task through those behind them.
     * The items are mostly sorted by size, the largest first, so the first tasks have the fewest.
     */
    private static void eachTaskOf(int items, Step step) {
        SequencesClustering.forEachInTurn(TASKS, t -> {
            final int end = (int) ((t + 1L) * (t + 1) * items / (TASKS * TASKS));
            for (int i = (int) ((long) t * t * items / (TASKS * TASKS)); i < end; i++) {
                step.accept(t, i);
            }
        });
    }

    /** Where a task begins that has its share of 0 .. n - 1. */
    private static int border(int n, int task) {
        return (int) ((long) n * task / TASKS);
    }

    /** Number of items. */
    int items() {
        return size.length;
    }

    /** Distinct k-mers of all items together. */
    long sizes() {
        long sum = 0;
        for (int s : size) {
            sum += s;
        }
        return sum;
    }

    /** Number of distinct k-mers of an item. */
    int size(int item) {
        return size[item];
    }

    /**
     * The lists of some k-mers, as far as they are still to be counted: the entries {@code next .. end - 1}.
     * At the front are the lists of k-mers that are their own key, behind them those of the other ones,
     * whose strand bits mean the opposite. A list that is used up leaves.
     */
    static final class Located {

        private final int[] next, end;
        private int own, turned, last;             // 0 .. own - 1, and turned .. last - 1

        private Located(int most) {
            next = new int[most];
            end = new int[most];
            turned = most;
            last = most;
        }

        /** Number of the lists. */
        int lists() {
            return own + last - turned;
        }
    }

    /**
     * The lists of the k-mers that are in the index. The random memory access of a query
     * happens here, so it can be done ahead, in parallel.
     */
    Located locate(long[] codes) {
        final Located found = new Located(codes.length);
        final int[] next = found.next, end = found.end, first = this.first;
        int own = 0, turned = codes.length;
        for (long code : codes) {
            final long rc = reverseComplement(code, k);
            final int g = list(Math.min(code, rc));
            if (g < 0) {
                continue;
            }
            // Written at both ends of what is free, and taken at one of them or at none: a branch could not be predicted.
            final int from = first[g], to = first[g + 1], taken = (from - to) >>> 31, other = (int) ((rc - code) >>> 63);
            next[own] = from;
            end[own] = to;
            next[turned - 1] = from;
            end[turned - 1] = to;
            own += taken & ~other;
            turned -= taken & other;
        }
        found.own = own;
        found.turned = turned;
        return found;
    }

    private int list(long key) {
        if (keys == null) {
            return (numbers == null) ? (int) key : numbers[(int) key];
        }
        final int r = (int) (key >>> rangeShift);
        return Arrays.binarySearch(keys, range[r], range[r + 1], key);
    }

    /** Counts, for every item, the located k-mers it shares in either orientation. */
    void count(Located located, Tally tally) {
        count(located, tally, 0, items());
    }

    /** What remains of the lists without the entries before this item. The given ones stay as they are. */
    Located from(Located located, int item) {
        final int entry = (int) Math.min((long) item << partBits + 1, Integer.MAX_VALUE);
        final Located rest = new Located(located.lists());
        rest.own = from(located, 0, located.own, rest, 0, entry);
        rest.turned = rest.own;
        rest.last = from(located, located.turned, located.last, rest, rest.own, entry);
        return rest;
    }

    /** The same for the lists {@code from .. to - 1}; those that remain are put at {@code kept} and behind it, up to the result. */
    private int from(Located located, int from, int to, Located rest, int kept, int entry) {
        final int[] data = this.data, next = located.next, end = located.end, restNext = rest.next, restEnd = rest.end;
        // The lists are all over the memory. Their beginnings are fetched many at a time when nothing depends on them.
        final int[] begin = new int[Math.min(SKIPPED, to - from)];
        for (int l = from; l < to; l += begin.length) {
            final int n = Math.min(begin.length, to - l);
            for (int i = 0; i < n; i++) {
                begin[i] = data[next[l + i]];
            }
            for (int i = 0; i < n; i++) {
                final int stop = end[l + i];
                int at = next[l + i];
                if (begin[i] < entry) {                          // most often the place is near the beginning
                    int step = 1;
                    while (at + step < stop && data[at + step] < entry) {
                        at += step;
                        step *= 2;
                    }
                    int behind = Math.min(stop, at + step);      // data[at] is before the place, data[behind] is not
                    while (behind - at > 1) {
                        final int mid = (at + behind) >>> 1;
                        if (data[mid] < entry) {
                            at = mid;
                        } else {
                            behind = mid;
                        }
                    }
                    at = behind;
                }
                if (at < stop) {
                    restNext[kept] = at;
                    restEnd[kept++] = stop;
                }
            }
        }
        return kept;
    }

    /**
     * {@link #count(Located, Tally)} over the items lo .. hi - 1, whose entries are the next ones of the lists;
     * afterwards those of item hi are. An item has the number item - lo in the tally, which must be clear.
     *
     * <p>The counts of all items may be far more than the processor cache holds, and a query
     * meets them in no order. It is then faster to go through them in stretches of
     * {@link #STRETCH} items, one after another.
     */
    void count(Located located, Tally tally, int lo, int hi) {
        if (lo < largeEnd) {
            located.own = countLarge(located.next, located.end, 0, located.own, 0, tally, lo, hi);
            located.last = countLarge(located.next, located.end, located.turned, located.last, 1, tally, lo, hi);
        } else {
            located.own = count(located.next, located.end, 0, located.own, 0, tally, lo, hi);
            located.last = count(located.next, located.end, located.turned, located.last, 1, tally, lo, hi);
        }
    }

    /** The same for the lists {@code from .. to - 1}, of which those before the result remain. */
    private int count(int[] next, int[] end, int from, int to, int strand, Tally tally, int lo, int hi) {
        final int[] data = this.data, touched = tally.touched;
        final long[] shared = tally.shared, one = this.one[strand];
        final int itemShift = partBits + 1, low = one.length - 1;
        final int limit = (int) Math.min((long) hi << itemShift, Integer.MAX_VALUE);
        int n = tally.n, kept = from;
        for (int l = from; l < to; l++) {
            final int stop = end[l];
            int at = next[l];
            for (int entry; at < stop && (entry = data[at]) < limit; at++) {     // the items of a list ascend
                final int own = (entry >>> itemShift) - lo;
                final long row = shared[own], add = one[entry & low];
                touched[n] = own;
                n += (int) ((row | -row) >>> 63) ^ 1;            // if row == 0; a branch could not be predicted
                shared[own] = row + (add & Tally.COUNTS) | add & ~Tally.COUNTS;
            }
            next[kept] = at;
            end[kept] = stop;
            kept += (at - stop) >>> 31;
        }
        tally.n = n;
        return kept;
    }

    /** The same when the counts of some items may not fit in the tally. */
    private int countLarge(int[] next, int[] end, int from, int to, int strand, Tally tally, int lo, int hi) {
        final long[] one = this.one[strand];
        final int itemShift = partBits + 1;
        final long limit = (long) hi << itemShift;
        int kept = from;
        for (int l = from; l < to; l++) {
            final int stop = end[l];
            int at = next[l];
            for (int entry; at < stop && (entry = data[at]) < limit; at++) {
                final int item = entry >>> itemShift, own = item - lo;
                final long row = tally.shared[own], add = one[entry & one.length - 1];
                if (row == 0) {
                    tally.touched[tally.n++] = own;
                }
                if (size[item] <= Tally.MAX_PACKED) {
                    tally.shared[own] = row + (add & Tally.COUNTS) | add & ~Tally.COUNTS;
                } else {
                    tally.shared[own] = row | add;
                    tally.addLarge(own, (add & Tally.MAX_PACKED) == 0);
                }
            }
            next[kept] = at;
            end[kept] = stop;
            kept += (at - stop) >>> 31;
        }
        return kept;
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
        // Every task moves the entries of its lists together. What becomes free stays behind its last list.
        final int lists = first.length - 1;
        final int[] begin = new int[TASKS + 1];
        Arrays.setAll(begin, t -> first[border(lists, t)]);
        IntStream.range(0, TASKS).parallel().forEach(t -> keep(number, border(lists, t), border(lists, t + 1), begin[t], begin[t + 1]));
        setSizes(kept);
        return former;
    }

    /** {@link #keep(Filter)} in the lists lo .. hi - 1, which are the entries from .. to - 1. */
    private void keep(int[] number, int lo, int hi, int from, int to) {
        final int[] data = this.data, first = this.first;
        final int itemShift = partBits + 1, rest = (1 << itemShift) - 1;
        int n = from, used = from;                               // behind the last entry that was there
        for (int g = lo; g < hi; g++) {
            final int begin = n, end = (g + 1 == hi) ? to : first[g + 1];
            int at = first[g];
            first[g] = begin;
            for (int entry; at < end && (entry = data[at]) != GONE; at++) {
                final int item = number[entry >>> itemShift];
                data[n] = item << itemShift | entry & rest;
                n += (item >>> 31) ^ 1;                          // if it is live; a branch could not be predicted
            }
            n = (n - begin < 2) ? begin : n;
            used = at;
        }
        Arrays.fill(data, n, used, GONE);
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
        /** The two counts of an item. */
        private static final long COUNTS = (1L << 32) - 1;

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
