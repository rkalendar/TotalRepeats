import java.util.Arrays;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;

/**
 * Marks the windows of a set of sequences whose canonical k-mer occurs at least twice in the
 * set, on both strands together. The canonical k-mer is the smaller of the codes of a k-mer and
 * of its reverse complement; see {@link Kmers}.
 *
 * <p>One hash table over all k-mers of a genome is far larger than the processor cache, so
 * nearly every k-mer counted or looked up in it waits for the main memory. Here the k-mers are
 * first dealt into parts by their hash, a large part is dealt once more, and each of the small
 * ones is counted on its own in a table that fits in the cache. That tells of every dealt k-mer
 * whether it is repeated, one bit each. Who goes through the sequences once more, in the same
 * order, meets the k-mers of every part in the order in which they were dealt, and so takes their
 * bits one after another; nothing is looked up. The parts are independent, so all threads work at
 * once, and the result does not depend on their number.
 *
 * <p>The hash is a number for every code, and a different one. The k-mers of one part have its
 * first bits in common, so the others, at most 32, are all that is dealt: 4 bytes for each k-mer.
 * When these would need more than a third of the heap, they are dealt in several passes.
 *
 * <p>When the sequences are put into groups, such as the genomes they belong to, the k-mers are
 * those that occur in at least two groups, however often within one.
 */
final class RepeatedKmers {

    /** Most parts of one pass are 2 to this power: dealing into more of them misses the cache and the TLB. */
    private static final int MOST_DEAL_BITS = 10;
    /** Largest k: what the part does not tell of a code fits in an int. */
    static final int MAX_KMER = (Integer.SIZE + MOST_DEAL_BITS) / 2;

    private static final long GOLDEN = 0x9E3779B97F4A7C15L;
    /** K-mers that are counted at a time, on average: their table fits in the cache of a processor core. */
    private static final int PART = 1 << 12;
    /** A part with more k-mers than this, a few very frequent ones, is not dealt once more. */
    private static final int LARGE = 1 << 22;
    /** K-mers of a part that are put aside before they are written to it, as many as a cache line holds. */
    private static final int LINE = 16;
    /** Fewer k-mers than this are not worth waking other threads for. */
    private static final int PARALLEL_FROM = 1 << 15;

    private final String[] seqs;
    private final int[] group;
    private final int k;
    private final long[] start;            // of every sequence when all are put together, and the end of the last one
    private final int tasks;
    private final long[] cut;              // task t goes through the k-mers that start at the bases cut[t] .. cut[t + 1] - 1
    private final int passes;
    private final int dealBits;            // the last of partBits, which number the part within its pass
    private final int partBits;            // the top bits of the hash number the part
    private final int restBits;            // its other bits
    private final long[][] windows;

    private RepeatedKmers(String[] seqs, int[] group, int k, long perPass) {
        if (k < 1 || k > MAX_KMER) {
            throw new IllegalArgumentException("k-mer length must be 1 to " + MAX_KMER + ": " + k);
        }
        this.seqs = seqs;
        this.group = group;
        this.k = k;
        this.start = new long[seqs.length + 1];
        this.windows = new long[seqs.length][];
        for (int s = 0; s < seqs.length; s++) {
            start[s + 1] = start[s] + seqs[s].length();
            windows[s] = new long[(seqs[s].length() + 63) >>> 6];
        }
        final long bases = start[seqs.length];
        final int passBits = Math.min(2 * k, bits((bases + perPass - 1) / perPass));
        final int useful = Math.min(MOST_DEAL_BITS, bits((bases >>> passBits) / PART));
        this.passes = 1 << passBits;
        this.dealBits = Math.min(2 * k - passBits, Math.max(useful, 2 * k - passBits - Integer.SIZE));
        this.partBits = passBits + dealBits;
        this.restBits = 2 * k - partBits;
        this.tasks = (bases < PARALLEL_FROM) ? 1 : 32;
        this.cut = new long[tasks + 1];
        for (int t = 1; t < tasks; t++) {
            final long at = bases * t / tasks;
            final long first = start[sequenceOf(at)];
            cut[t] = first + ((at - first) & ~63L);        // so no two tasks write one word of the windows
        }
        cut[tasks] = bases;
    }

    /**
     * The windows with a repeated k-mer: bit i of element s is set when the k-mer that starts at
     * base i of sequence s has no gap and occurs at least twice. None runs from one sequence into the next.
     *
     * @param group numbers the group of every sequence from 0, and a k-mer must occur in two of them; null: every occurrence counts
     */
    static long[][] windows(String[] seqs, int[] group, int k) {
        final long heap = Runtime.getRuntime().maxMemory() / 3 / ((group == null ? 1 : 2) * Integer.BYTES);
        return windows(seqs, group, k, Math.max(1 << 20, Math.min(1 << 30, heap)));
    }

    /** @param perPass k-mers to be held at a time, on average; the result does not depend on it */
    static long[][] windows(String[] seqs, int[] group, int k, long perPass) {
        final RepeatedKmers r = new RepeatedKmers(seqs, group, k, perPass);
        r.mark();
        return r.windows;
    }

    /** Bits needed to number n things. */
    private static int bits(long n) {
        return (n <= 1) ? 0 : 64 - Long.numberOfLeadingZeros(n - 1);
    }

    /** The last sequence that starts at base {@code at} of all or before it; empty ones start where the next one does. */
    private int sequenceOf(long at) {
        int s = Arrays.binarySearch(start, at);
        s = (s < 0) ? -s - 2 : s;
        while (s + 1 < seqs.length && start[s + 1] <= at) {
            s++;
        }
        return s;
    }

    // ---------- The passes ----------

    private void mark() {
        final int[][] size = new int[tasks][1 << partBits];        // k-mers of every task in every part, of all passes
        each(tasks, t -> through(t, (s, kmers) -> kmers.count(restBits, size[t])));
        for (int pass = 0; pass < passes; pass++) {
            pass(pass, size);
        }
    }

    /** What is done with the k-mers of sequence s. */
    private interface Step {
        void take(int s, Kmers kmers);
    }

    /** Task {@code t} goes through its k-mers, always in the same order. */
    private void through(int t, Step step) {
        final Kmers kmers = new Kmers(k);
        for (int s = sequenceOf(cut[t]); s < seqs.length && start[s] < cut[t + 1]; s++) {
            final int from = (int) Math.max(0, cut[t] - start[s]);
            final int to = (int) Math.min(seqs[s].length(), cut[t + 1] - start[s] + k - 1);
            for (kmers.start(seqs[s], from, to); kmers.next();) {
                step.take(s, kmers);
            }
        }
    }

    /** Deals the k-mers of one pass, counts each part, and marks the windows of those that are repeated. */
    private void pass(int pass, int[][] size) {
        final int parts = 1 << dealBits;
        final int first = pass << dealBits;
        final int[] from = new int[parts];
        final int[] to = new int[parts];
        // Every task deals its stretch of the sequences; its own counters give it its own places.
        final int[][] begin = new int[tasks][parts];
        int at = 0;
        for (int p = 0; p < parts; p++) {
            from[p] = at;
            for (int t = 0; t < tasks; t++) {
                begin[t][p] = at;
                at = Math.addExact(at, size[t][first + p]);
            }
            to[p] = at;
            at = Math.addExact(at, 63) & ~63;              // no two parts share a word of the answers
        }
        final int[] dealt = new int[at];
        final int[] of = (group == null) ? null : new int[at];
        each(tasks, t -> {
            final int[] next = begin[t].clone();
            final int[] line = new int[parts * LINE];
            final int[] waiting = new int[parts];
            through(t, (s, kmers) -> kmers.deal(restBits, first, parts, next, line, waiting, dealt, of, of == null ? 0 : group[s]));
            for (int p = 0; p < parts; p++) {
                System.arraycopy(line, p * LINE, dealt, next[p], waiting[p]);
            }
        });

        final long[] repeated = new long[at >>> 6];
        final AtomicInteger todo = new AtomicInteger();
        each((tasks == 1) ? 1 : Math.min(parts, tasks), w -> {
            final Counter counter = new Counter(restBits, dealt, of, repeated);
            for (int p; (p = todo.getAndIncrement()) < parts;) {
                counter.mark(from[p], to[p]);
            }
        });
        each(tasks, t -> through(t, (s, kmers) -> kmers.mark(restBits, first, parts, begin[t], repeated, windows[s])));
    }

    private interface Task {
        void run(int t);
    }

    private static void each(int tasks, Task task) {
        if (tasks == 1) {
            task.run(0);
        } else {
            IntStream.range(0, tasks).parallel().forEach(task::run);
        }
    }

    /** Finds the repeated k-mers of one part after another. */
    private static final class Counter {

        private final int restBits;
        private final int[] dealt;
        private final int[] of;             // the group of every dealt k-mer; null = no groups
        private final long[] repeated;      // a bit for every dealt k-mer
        private int[] table = new int[4 * PART];       // number of the first k-mer with a code, from 1; 0 = free slot
        private int[] kmer = new int[0], its = new int[0];       // the k-mers of a part, dealt once more, and their groups
        private long[] bit = new long[0];

        Counter(int restBits, int[] dealt, int[] of, long[] repeated) {
            this.restBits = restBits;
            this.dealt = dealt;
            this.of = of;
            this.repeated = repeated;
        }

        /** Sets the bits of the k-mers from .. to - 1 that stand there at least twice, or in two groups. */
        void mark(int from, int to) {
            final int n = to - from;
            final int subBits = (n > LARGE) ? 0 : Math.min(Math.min(MOST_DEAL_BITS, restBits), bits(n / PART));
            if (subBits == 0) {
                count(dealt, of, from, to, 0, repeated);
                return;
            }
            final int[] next = new int[(1 << subBits) + 1];
            final int shift = Integer.SIZE - subBits;
            sizes(from, to, shift, next);
            for (int p = 1; p < next.length; p++) {
                next[p] += next[p - 1];
            }
            final int[] begin = next.clone(), read = next.clone();
            if (kmer.length < n) {
                kmer = new int[n + n / 8];
                its = new int[of == null ? 0 : kmer.length];
                bit = new long[(kmer.length >>> 6) + 1];
            }
            Arrays.fill(bit, 0, (n >>> 6) + 1, 0);
            deal(from, to, shift, next);
            for (int p = 0; p + 1 < begin.length; p++) {
                count(kmer, its, begin[p], begin[p + 1], subBits, bit);
            }
            answer(from, to, shift, read);
        }

        // Each of these loops is a method of its own, which is compiled sooner than one with all of them.

        private void sizes(int from, int to, int shift, int[] next) {
            final int[] dealt = this.dealt;
            for (int j = from; j < to; j++) {
                next[(dealt[j] >>> shift) + 1]++;
            }
        }

        private void deal(int from, int to, int shift, int[] next) {
            final int[] dealt = this.dealt, of = this.of, kmer = this.kmer, its = this.its;
            for (int j = from; j < to; j++) {
                final int at = next[dealt[j] >>> shift]++;
                kmer[at] = dealt[j];
                if (of != null) {
                    its[at] = of[j];
                }
            }
        }

        /** Takes the bits of the k-mers back to where they were dealt first. */
        private void answer(int from, int to, int shift, int[] read) {
            final int[] dealt = this.dealt;
            final long[] bit = this.bit, repeated = this.repeated;
            for (int j = from; j < to; j++) {
                final int at = read[dealt[j] >>> shift]++;
                repeated[j >>> 6] |= (bit[at >>> 6] >>> at & 1) << j;
            }
        }

        /** The same for the k-mers from .. to - 1 of x, which have {@code common} more bits in common. */
        private void count(int[] x, int[] group, int from, int to, int common, long[] bit) {
            int mask = 4 * PART - 1;
            int[] t = table;
            Arrays.fill(t, 0, mask + 1, 0);
            int distinct = 0;
            for (int j = from; j < to; j++) {
                final int code = x[j];
                int i = (code << common) >>> Integer.numberOfLeadingZeros(mask);
                int other;
                while ((other = t[i]) != 0 && x[from + other - 1] != code) {
                    i = (i + 1) & mask;
                }
                if (other == 0) {
                    t[i] = j - from + 1;
                    if (++distinct > mask >>> 1) {
                        mask = 2 * mask + 1;
                        t = grown(x, from, common, mask);
                    }
                    continue;
                }
                final int first = from + other - 1;
                if (of == null || group[first] != group[j]) {
                    bit[first >>> 6] |= 1L << first;
                    bit[j >>> 6] |= 1L << j;
                }
            }
            if (of == null) {
                return;
            }
            // the first one tells whether the k-mer is in two groups
            for (int j = from; j < to; j++) {
                int i = (x[j] << common) >>> Integer.numberOfLeadingZeros(mask);
                while (x[from + t[i] - 1] != x[j]) {
                    i = (i + 1) & mask;
                }
                final int first = from + t[i] - 1;
                bit[j >>> 6] |= (bit[first >>> 6] >>> first & 1) << j;
            }
        }

        /** Makes the table twice as long. */
        private int[] grown(int[] x, int from, int common, int mask) {
            final int[] old = Arrays.copyOf(table, mask / 2 + 1);
            if (table.length <= mask) {
                table = new int[mask + 1];
            } else {
                Arrays.fill(table, 0, mask + 1, 0);
            }
            for (int other : old) {
                if (other != 0) {
                    int i = (x[from + other - 1] << common) >>> Integer.numberOfLeadingZeros(mask);
                    while (table[i] != 0) {
                        i = (i + 1) & mask;
                    }
                    table[i] = other;
                }
            }
            return table;
        }
    }

    // ---------- The k-mers of a sequence ----------

    /**
     * The k-mers of a stretch of a sequence, some at a time, without those that have a gap. The codes of
     * the last k bases and of their reverse complement are rolled along base by base. {@code Tables.dx2}
     * codes a=0, t=1, c=2, g=3, so the complement of a base is {@code b ^ 1}. A palindromic k-mer
     * (even k only) stands on both strands at the same place, and so is there twice.
     */
    private static final class Kmers {

        /** Bases that are read at a time. */
        private static final int BATCH = 1 << 10;

        private final int k;
        private final byte[] letters = new byte[BATCH];
        private final long[] hash = new long[2 * BATCH + 1];     // of the canonical k-mers
        private final int[] window = new int[2 * BATCH + 1];     // where they start
        private int n;
        private String seq;
        private int at, end;
        private long forward, reverse;
        private int gap;                                         // the last base that is none, or the one before the first

        Kmers(int k) {
            this.k = k;
        }

        void start(String seq, int from, int to) {
            this.seq = seq;
            at = from;
            end = to;
            gap = from - 1;
        }

        /** Takes the next bases; false when there are no more. */
        @SuppressWarnings("deprecation")                         // getBytes: one byte of every letter, and quick
        boolean next() {
            final int from = at, many = Math.min(BATCH, end - at);
            if (many <= 0) {
                return false;
            }
            seq.getBytes(from, from + many, letters, 0);
            final byte[] letters = this.letters, base = Tables.dx2;
            final long[] hash = this.hash;
            final int[] window = this.window;
            final int k = this.k, top = 2 * (k - 1);
            final long mask = (1L << (2 * k)) - 1;
            long forward = this.forward, reverse = this.reverse;
            int gap = this.gap, n = 0;
            for (int j = 0; j < many; j++) {
                final int b = base[letters[j]], i = from + j;
                gap = (b > 3) ? i : gap;
                forward = ((forward << 2) | (b & 3)) & mask;
                reverse = (reverse >>> 2) | ((long) (b & 3 ^ 1) << top);
                hash[n] = (Math.min(forward, reverse) * GOLDEN) & mask;
                window[n] = i - k + 1;
                n += (gap + k - 1 - i) >>> 31;                   // 1 if there is no gap in it
                if (forward == reverse && i - gap >= k) {
                    hash[n] = hash[n - 1];
                    window[n] = window[n - 1];
                    n++;
                }
            }
            this.forward = forward;
            this.reverse = reverse;
            this.gap = gap;
            this.n = n;
            at = from + many;
            return true;
        }

        /** Counts the k-mers of every part. */
        void count(int restBits, int[] size) {
            final long[] hash = this.hash;
            for (int x = 0, n = this.n; x < n; x++) {
                size[(int) (hash[x] >>> restBits)]++;
            }
        }

        /**
         * Deals the k-mers of the parts from {@code first} on. What the part does not tell of the hash is put into the
         * top bits. A k-mer waits in the line of its part until that is full, as most parts are not in the cache.
         */
        void deal(int restBits, int first, int parts, int[] next, int[] line, int[] waiting, int[] dealt, int[] of, int group) {
            final long[] hash = this.hash;
            for (int x = 0, n = this.n; x < n; x++) {
                final int p = (int) (hash[x] >>> restBits) - first;
                if (p < 0 || p >= parts) {
                    continue;
                }
                final int w = waiting[p];
                line[p * LINE + w] = (int) (hash[x] << (Integer.SIZE - restBits));
                if (of != null) {
                    of[next[p] + w] = group;
                }
                if (w + 1 < LINE) {
                    waiting[p] = w + 1;
                } else {
                    System.arraycopy(line, p * LINE, dealt, next[p], LINE);
                    next[p] += LINE;
                    waiting[p] = 0;
                }
            }
        }

        /** Marks the windows of the repeated k-mers, whose bits come in the order in which they were dealt. */
        void mark(int restBits, int first, int parts, int[] next, long[] repeated, long[] marked) {
            final long[] hash = this.hash;
            final int[] window = this.window;
            for (int x = 0, n = this.n; x < n; x++) {
                final int p = (int) (hash[x] >>> restBits) - first;
                if (p < 0 || p >= parts) {
                    continue;
                }
                final int at = next[p]++;
                marked[window[x] >>> 6] |= (repeated[at >>> 6] >>> at & 1) << window[x];
            }
        }
    }
}
