import java.util.Arrays;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;

/**
 * The canonical k-mers that occur at least twice in a set of sequences, on both strands
 * together. The canonical k-mer is the smaller of the codes of a k-mer and of its reverse
 * complement; see {@link Roller}.
 *
 * <p>One hash table over all k-mers of a genome is far larger than the processor cache, so
 * nearly every k-mer counted in it waits for the main memory. Here the k-mers are first
 * dealt into parts by their hash, and each part is counted on its own in a table that fits
 * in the cache. The parts are independent, so all threads work at once, and the result does
 * not depend on their number. The dealt k-mers take 8 bytes each; when they would need more
 * than a third of the heap, they are dealt in several passes over the sequences.
 *
 * <p>When the sequences are put into groups, such as the genomes they belong to, the k-mers are
 * those that occur in at least two groups, however often within one.
 *
 * <p>Immutable after construction, so several threads may use one instance.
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

    private final int partBits;            // the top bits of the hash number the part
    private final long[][] tables;         // per part: code + 1 of its repeated k-mers, 0 = free slot
    private final long size;

    private RepeatedKmers(int partBits, long[][] tables, long size) {
        this.partBits = partBits;
        this.tables = tables;
        this.size = size;
    }

    /** Counts the k-mers without a gap of all sequences; none runs from one sequence into the next. */
    static RepeatedKmers of(String[] seqs, int k) {
        return of(seqs, null, k);
    }

    /** The k-mers of at least two groups. {@code group} numbers the group of every sequence from 0; null: every occurrence counts. */
    static RepeatedKmers of(String[] seqs, int[] group, int k) {
        final long heap = Runtime.getRuntime().maxMemory() / 3 / Long.BYTES;
        return of(seqs, group, k, Math.max(1 << 20, Math.min(1 << 30, heap)));
    }

    /** @param perPass k-mers to be held at a time, on average; the result does not depend on it */
    static RepeatedKmers of(String[] seqs, int[] group, int k, long perPass) {
        if (k < 1 || k > MAX_KMER) {
            throw new IllegalArgumentException("k-mer length must be 1 to " + MAX_KMER + ": " + k);
        }
        if (group != null && Arrays.stream(group).max().orElse(0) >= 1L << (62 - 2 * k)) {
            throw new IllegalArgumentException("Too many groups for k-mers of " + k);
        }
        long bases = 0;
        final long[] start = new long[seqs.length + 1];
        for (int s = 0; s < seqs.length; s++) {
            bases += seqs[s].length();
            start[s + 1] = bases;
        }
        final int passBits = bits((bases + perPass - 1) / perPass);
        final int dealBits = Math.min(bits(MAX_PARTS), bits((bases >>> passBits) / PART));
        final long[][] tables = new long[1 << (passBits + dealBits)][];
        long size = 0;
        for (int pass = 0; pass < 1 << passBits; pass++) {
            size += count(seqs, group, start, k, pass, passBits, dealBits, tables);
        }
        return new RepeatedKmers(passBits + dealBits, tables, size);
    }

    /** Bits needed to number n things. */
    private static int bits(long n) {
        return (n <= 1) ? 0 : 64 - Long.numberOfLeadingZeros(n - 1);
    }

    /** Whether the k-mer with this canonical code was seen at least twice. */
    boolean contains(long code) {
        final long hash = code * GOLDEN;
        final long[] table = tables[part(hash, partBits)];
        final int mask = table.length - 1;
        int i = slot(hash, partBits, mask);
        for (long at; (at = table[i]) != 0; i = (i + 1) & mask) {
            if (at == code + 1) {
                return true;
            }
        }
        return false;
    }

    /** Number of repeated k-mers. */
    long size() {
        return size;
    }

    private static int part(long hash, int partBits) {
        return (partBits == 0) ? 0 : (int) (hash >>> (64 - partBits));
    }

    /** The slot in the table of a part: the hash bits after those that number the part. */
    private static int slot(long hash, int partBits, int mask) {
        return (int) ((hash << partBits) >>> Long.numberOfLeadingZeros(mask));
    }

    // ---------- One pass ----------

    /** Deals the k-mers whose hash starts with {@code pass} and counts each part. */
    private static long count(String[] seqs, int[] group, long[] start, int k, int pass, int passBits, int dealBits, long[][] tables) {
        final long bases = start[seqs.length];
        final int parts = 1 << dealBits;
        final int partBits = passBits + dealBits;
        final int first = pass << dealBits;
        final int tasks = (bases < PARALLEL_FROM) ? 1 : 32;

        // Every task deals its stretch of the sequences; its own counters give it its own places.
        final int[][] next = new int[tasks][parts];
        each(tasks, t -> {
            final int[] n = next[t];
            forEachKmer(seqs, start, k, bases * t / tasks, bases * (t + 1) / tasks, (s, code) -> {
                final int p = part(code * GOLDEN, partBits) - first;
                if (p >= 0 && p < parts) {
                    n[p]++;
                }
            });
        });
        final int[] from = new int[parts + 1];
        int at = 0;
        for (int p = 0; p < parts; p++) {
            from[p] = at;
            for (int t = 0; t < tasks; t++) {
                final int n = next[t][p];
                next[t][p] = at;
                at = Math.addExact(at, n);
            }
        }
        from[parts] = at;
        final long[] dealt = new long[at];
        each(tasks, t -> {
            final int[] n = next[t];
            forEachKmer(seqs, start, k, bases * t / tasks, bases * (t + 1) / tasks, (s, code) -> {
                final int p = part(code * GOLDEN, partBits) - first;
                if (p >= 0 && p < parts) {
                    dealt[n[p]++] = (group == null) ? code : (long) group[s] << (2 * k) | code;
                }
            });
        });

        final int workers = (tasks == 1) ? 1 : Math.min(parts, tasks);
        final AtomicInteger todo = new AtomicInteger();
        final long[] kept = new long[workers];
        each(workers, w -> {
            final Counter counter = new Counter(partBits, group == null ? 0 : 2 * k);
            for (int p; (p = todo.getAndIncrement()) < parts;) {
                tables[first + p] = counter.repeated(dealt, from[p], from[p + 1]);
                kept[w] += counter.repeated;
            }
        });
        long size = 0;
        for (long n : kept) {
            size += n;
        }
        return size;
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

        private static final long[] NONE = new long[2];

        private final int groupShift;       // from this bit on stands the group; 0 = no groups
        private final long codeMask;
        private final int partBits;
        private long[] table = new long[2 * PART];
        private int repeated;

        Counter(int partBits, int groupShift) {
            this.partBits = partBits;
            this.groupShift = groupShift;
            this.codeMask = (groupShift == 0) ? ~TWICE : (1L << groupShift) - 1;   // a canonical code is never all ones, so +1 fits
        }

        /** The hash table of the k-mers that stand at least twice, or in two groups, in dealt[from .. to). */
        long[] repeated(long[] dealt, int from, int to) {
            Arrays.fill(table, 0);
            int distinct = 0;
            repeated = 0;
            int mask = table.length - 1;
            for (int j = from; j < to; j++) {
                final long stored = dealt[j] + 1;
                int i = slot((dealt[j] & codeMask) * GOLDEN, partBits, mask);
                long at;
                while ((at = table[i]) != 0 && ((at ^ stored) & codeMask) != 0) {
                    i = (i + 1) & mask;
                }
                if (at == 0) {
                    table[i] = stored;
                    if (++distinct > table.length / 2) {
                        table = moved(table, 2 * table.length, 0);
                        mask = table.length - 1;
                    }
                } else if ((at & TWICE) == 0 && (groupShift == 0 || at != stored)) {
                    table[i] = at | TWICE;
                    repeated++;
                }
            }
            // At most three quarters full, so that a search always ends at a free slot.
            return (repeated == 0) ? NONE : moved(table, 2 << (31 - Integer.numberOfLeadingZeros(repeated + repeated / 3)), TWICE);
        }

        /** Copies the entries that have the bits of {@code marked}; the mark and the group are dropped with it. */
        private long[] moved(long[] old, int length, long marked) {
            final long[] fresh = new long[length];
            final int mask = length - 1;
            for (long at : old) {
                if (at != 0 && (at & marked) == marked) {
                    int i = slot(((at & codeMask) - 1) * GOLDEN, partBits, mask);
                    while (fresh[i] != 0) {
                        i = (i + 1) & mask;
                    }
                    fresh[i] = (marked == 0) ? at : at & codeMask;
                }
            }
            return fresh;
        }
    }

    // ---------- The k-mers of a stretch ----------

    private interface Kmers {
        void next(int sequence, long code);
    }

    /** The canonical k-mers that start at the bases from .. to of all sequences in turn. */
    private static void forEachKmer(String[] seqs, long[] start, int k, long from, long to, Kmers kmers) {
        int s = Arrays.binarySearch(start, from);
        s = (s < 0) ? -s - 2 : s;
        for (; s < seqs.length && start[s] < to; s++) {
            final int length = seqs[s].length();
            final int begin = (int) Math.max(0, from - start[s]);
            final int end = (int) Math.min(length, Math.min(length, to - start[s]) + k - 1);
            final Roller roller = new Roller(k);
            for (int i = begin; i < end; i++) {
                if (roller.add(seqs[s].charAt(i))) {
                    kmers.next(s, roller.canonical());
                    if (roller.palindrome()) {
                        kmers.next(s, roller.canonical());
                    }
                }
            }
        }
    }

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
