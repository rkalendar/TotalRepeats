import java.util.Arrays;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;

/**
 * Marks the windows of a set of sequences whose canonical k-mer occurs at least twice in the
 * set, on both strands together. The canonical k-mer is the smaller of the codes of a k-mer and
 * of its reverse complement; see {@link Roller}.
 *
 * <p>One hash table over all k-mers of a genome is far larger than the processor cache, so
 * nearly every k-mer counted or looked up in it waits for the main memory. Here the k-mers are
 * first dealt into parts by their hash, and each part is counted on its own in a table that fits
 * in the cache. The same table then tells of every dealt k-mer whether it is repeated, one bit
 * each. Who goes through the sequences once more, in the same order, meets the k-mers of every
 * part in the order in which they were dealt, and so takes their bits one after another; nothing
 * is looked up. The parts are independent, so all threads work at once, and the result does not
 * depend on their number.
 *
 * <p>The dealt k-mers take 8 bytes each; when they would need more than a third of the heap, they
 * are dealt in several passes over the sequences. Each pass also takes the bits of the one before.
 *
 * <p>When the sequences are put into groups, such as the genomes they belong to, the k-mers are
 * those that occur in at least two groups, however often within one.
 */
final class RepeatedKmers {

    /** Largest k: a code, plus one, and the mark "seen twice" fit in a long. */
    static final int MAX_KMER = 30;

    private static final long GOLDEN = 0x9E3779B97F4A7C15L;
    private static final long TWICE = 1L << 62;
    /** K-mers in a part on average, as long as MAX_PARTS allows. */
    private static final int PART = 1 << 13;
    /** Parts of one pass: dealing into more of them misses the cache and the TLB. */
    private static final int MAX_PARTS = 1 << 12;
    /** Fewer k-mers than this are not worth waking other threads for. */
    private static final int PARALLEL_FROM = 1 << 15;
    /** The round before pass 0. */
    private static final int SIZES = -1;

    private final String[] seqs;
    private final int[] group;
    private final int k;
    private final long[] start;            // of every sequence when all are put together, and the end of the last one
    private final int tasks;
    private final long[] cut;              // task t goes through the k-mers that start at the bases cut[t] .. cut[t + 1] - 1
    private final int passes;
    private final int dealBits;            // the last of partBits, which number the part within its pass
    private final int partBits;            // the top bits of the hash number the part
    private final long[][] windows;

    private RepeatedKmers(String[] seqs, int[] group, int k, long perPass) {
        if (k < 1 || k > MAX_KMER) {
            throw new IllegalArgumentException("k-mer length must be 1 to " + MAX_KMER + ": " + k);
        }
        if (group != null && Arrays.stream(group).max().orElse(0) >= 1L << (62 - 2 * k)) {
            throw new IllegalArgumentException("Too many groups for k-mers of " + k);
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
        final int passBits = bits((bases + perPass - 1) / perPass);
        this.passes = 1 << passBits;
        this.dealBits = Math.min(bits(MAX_PARTS), bits((bases >>> passBits) / PART));
        this.partBits = passBits + dealBits;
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
        final long heap = Runtime.getRuntime().maxMemory() / 3 / Long.BYTES;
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

    private static int part(long hash, int partBits) {
        return (partBits == 0) ? 0 : (int) (hash >>> (64 - partBits));
    }

    /** The slot in the table of a part: the hash bits after those that number the part. */
    private static int slot(long hash, int partBits, int mask) {
        return (int) ((hash << partBits) >>> Long.numberOfLeadingZeros(mask));
    }

    // ---------- The passes ----------

    /**
     * What was found out of the k-mers of a pass.
     *
     * @param repeated a bit for every dealt k-mer
     * @param next     per task and part: where its next k-mer was dealt to
     */
    private record Answers(long[] repeated, int[][] next) {
    }

    private void mark() {
        final int[][] size = new int[tasks][1 << partBits];        // k-mers of every task in every part, of all passes
        each(tasks, t -> round(t, SIZES, size[t], null, null));
        Answers answers = null;
        for (int pass = 0; pass < passes; pass++) {
            answers = count(pass, size, answers);
        }
        final Answers last = answers;
        each(tasks, t -> round(t, passes, null, null, last));
    }

    /**
     * Task {@code t} goes through its k-mers, always in the same order. It deals those of this pass
     * to the places {@code next} and takes the answers for those of the pass before. In the round
     * {@link #SIZES} it only counts the k-mers of every part in {@code next}. A palindrome is met twice.
     */
    private void round(int t, int pass, int[] next, long[] dealt, Answers before) {
        final int[] read = (before == null) ? null : before.next[t];
        final long[] repeated = (before == null) ? null : before.repeated;
        final int mask = (1 << dealBits) - 1;
        for (int s = sequenceOf(cut[t]); s < seqs.length && start[s] < cut[t + 1]; s++) {
            final String seq = seqs[s];
            final long[] marked = windows[s];
            final long its = (group == null) ? 0 : (long) group[s] << (2 * k);
            final int end = (int) Math.min(seq.length(), cut[t + 1] - start[s] + k - 1);
            final Roller roller = new Roller(k);
            for (int i = (int) Math.max(0, cut[t] - start[s]); i < end; i++) {
                if (!roller.add(seq.charAt(i))) {
                    continue;
                }
                final long code = roller.canonical();
                final int part = part(code * GOLDEN, partBits);
                final int dealtIn = part >>> dealBits;
                for (int n = roller.palindrome() ? 2 : 1; n > 0; n--) {
                    if (dealtIn == pass) {
                        dealt[next[part & mask]++] = its | code;
                    } else if (dealtIn == pass - 1) {
                        final int at = read[part & mask]++;
                        final int window = i - k + 1;
                        marked[window >>> 6] |= (repeated[at >>> 6] >>> at & 1) << window;
                    } else if (pass == SIZES) {
                        next[part]++;
                    }
                }
            }
        }
    }

    /** Deals the k-mers of one pass, which takes the answers of the one before, and counts each part. */
    private Answers count(int pass, int[][] size, Answers before) {
        final int parts = 1 << dealBits;
        final int first = pass << dealBits;
        final int[] from = new int[parts];
        final int[] to = new int[parts];
        // Every task deals its stretch of the sequences; its own counters give it its own places.
        final int[][] next = new int[tasks][parts];
        int at = 0;
        for (int p = 0; p < parts; p++) {
            from[p] = at;
            for (int t = 0; t < tasks; t++) {
                next[t][p] = at;
                at = Math.addExact(at, size[t][first + p]);
            }
            to[p] = at;
            at = Math.addExact(at, 63) & ~63;              // no two parts share a word of the answers
        }
        final long[] dealt = new long[at];
        final int[][] begin = new int[tasks][];
        each(tasks, t -> {
            begin[t] = next[t].clone();
            round(t, pass, next[t], dealt, before);
        });

        final long[] repeated = new long[at >>> 6];
        final int workers = (tasks == 1) ? 1 : Math.min(parts, tasks);
        final AtomicInteger todo = new AtomicInteger();
        each(workers, w -> {
            final Counter counter = new Counter(partBits, group == null ? 0 : 2 * k);
            for (int p; (p = todo.getAndIncrement()) < parts;) {
                counter.mark(dealt, from[p], to[p], repeated);
            }
        });
        return new Answers(repeated, begin);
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

    /** Counts the k-mers of one part after another in a table that grows with the distinct ones. */
    private static final class Counter {

        private final int groupShift;       // from this bit on stands the group; 0 = no groups
        private final long codeMask;
        private final int partBits;
        private long[] table = new long[2 * PART];     // code + 1 and its marks, 0 = free slot

        Counter(int partBits, int groupShift) {
            this.partBits = partBits;
            this.groupShift = groupShift;
            this.codeMask = (groupShift == 0) ? ~TWICE : (1L << groupShift) - 1;   // a canonical code is never all ones, so +1 fits
        }

        /** Sets the bits of {@code repeated} for the k-mers in dealt[from .. to) that stand there at least twice, or in two groups. */
        void mark(long[] dealt, int from, int to, long[] repeated) {
            Arrays.fill(table, 0);
            int distinct = 0;
            for (int j = from; j < to; j++) {
                final long stored = dealt[j] + 1;
                final int i = find(stored);
                final long at = table[i];
                if (at == 0) {
                    table[i] = stored;
                    if (++distinct > table.length / 2) {
                        grow();
                    }
                } else if (groupShift == 0 || (at & TWICE) == 0 && at != stored) {
                    table[i] = at | TWICE;
                }
            }
            for (int j = from; j < to; j++) {
                if ((table[find(dealt[j] + 1)] & TWICE) != 0) {
                    repeated[j >>> 6] |= 1L << j;
                }
            }
        }

        /** The slot with the code of {@code stored}, or the free one where it belongs. */
        private int find(long stored) {
            final long[] t = table;
            final int mask = t.length - 1;
            int i = slot(((stored & codeMask) - 1) * GOLDEN, partBits, mask);
            for (long at; (at = t[i]) != 0 && ((at ^ stored) & codeMask) != 0;) {
                i = (i + 1) & mask;
            }
            return i;
        }

        private void grow() {
            final long[] old = table;
            table = new long[2 * old.length];
            for (long at : old) {
                if (at != 0) {
                    table[find(at)] = at;
                }
            }
        }
    }

    // ---------- The k-mers of a sequence ----------

    /**
     * The code of the last k bases and of their reverse complement, rolled along base by
     * base. {@code Tables.dx2} codes a=0, t=1, c=2, g=3, so the complement of a base is
     * {@code b ^ 1}. A palindromic k-mer (even k only) stands on both strands at the same
     * place and so counts twice.
     */
    static final class Roller {

        private final int k, top;
        private final long mask;
        private long forward, reverse;
        private int valid;                 // bases without a gap that end here, at most k

        Roller(int k) {
            this.k = k;
            this.top = 2 * (k - 1);
            this.mask = (1L << (2 * k)) - 1;
        }

        /** Takes the next base; true when the last k bases have no gap among them. */
        boolean add(char base) {
            final byte b = Tables.dx2[base];
            if (b == 4) {
                valid = 0;
                return false;
            }
            forward = ((forward << 2) | b) & mask;
            reverse = (reverse >>> 2) | ((long) (b ^ 1) << top);
            if (valid < k) {
                valid++;
            }
            return valid == k;
        }

        long canonical() {
            return Math.min(forward, reverse);
        }

        boolean palindrome() {
            return forward == reverse;
        }
    }
}
