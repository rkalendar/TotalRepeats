import java.util.Arrays;

/**
 * How much of a sequence stands in a container in the same order: the bases that lie in
 * runs of k-mers which both sequences hold at the same spacing.
 *
 * <p>Substitutions destroy most k-mers of a diverged copy (at 14 % difference four 11-mers
 * of five), so the share of its k-mers that occur in the container says little. Those that
 * remain still stand along the whole copy, on one diagonal, or on a few when bases were
 * inserted or lost. K-mers shared by chance do not: they hardly ever meet twice on one
 * diagonal at a short distance.
 *
 * <p>Immutable after construction, so several threads may use one instance.
 */
final class SharedRuns {

    /** Two shared k-mers of one diagonal belong to one run when they start at most this far apart. */
    static final int MAX_GAP = 100;
    /** A k-mer is compared with at most this many of its places in the container. */
    private static final int MAX_PLACES = 64;

    private final int k;
    private final int shift;
    private final int[] head;              // first k-mer + 1 of a hash slot, 0 = none
    private final int[] next;              // next k-mer + 1 in the same slot
    private final long[] kmer;             // the distinct k-mers, numbered as they first occur
    private final int[] from;              // from[n] .. from[n + 1] of place belong to k-mer n
    private final int[] place;             // its first MAX_PLACES places in the container
    private final int length;              // k-mer positions of the container

    SharedRuns(String container, int k) {
        this.k = k;
        final long[] code = codes(container, k);
        this.length = code.length;
        final int bits = Math.max(4, Math.min(30, 33 - Integer.numberOfLeadingZeros(length)));
        this.shift = 64 - bits;
        this.head = new int[1 << bits];

        // Number the k-mers and count their places. A tandem array holds the same k-mers
        // thousands of times; the places that are never looked at are not kept.
        final int[] number = new int[length];
        final int[] first = new int[length], chain = new int[length], count = new int[length];
        int kmers = 0, places = 0;
        for (int p = 0; p < length; p++) {
            number[p] = -1;
            if (code[p] < 0) {
                continue;
            }
            final int slot = slot(code[p]);
            int n = head[slot] - 1;
            while (n >= 0 && code[first[n]] != code[p]) {
                n = chain[n] - 1;
            }
            if (n < 0) {
                n = kmers++;
                first[n] = p;
                chain[n] = head[slot];
                head[slot] = n + 1;
            }
            if (count[n] < MAX_PLACES) {
                count[n]++;
                places++;
                number[p] = n;
            }
        }
        this.next = Arrays.copyOf(chain, kmers);
        this.kmer = new long[kmers];
        this.from = new int[kmers + 1];
        for (int n = 0; n < kmers; n++) {
            kmer[n] = code[first[n]];
            from[n + 1] = from[n] + count[n];
        }
        this.place = new int[places];
        final int[] at = Arrays.copyOf(from, kmers);
        for (int p = 0; p < length; p++) {
            if (number[p] >= 0) {
                place[at[number[p]]++] = p;
            }
        }
    }

    private int slot(long code) {
        return (int) (code * 0x9E3779B97F4A7C15L >>> shift);
    }

    /** Bases of {@code query}, given in the orientation of the container, that lie in shared runs. */
    int covered(String query) {
        return covered(query, Integer.MAX_VALUE, false);
    }

    /** Whether at least {@code bases} of the query lie in shared runs; stops as soon as that is certain. */
    boolean covers(String query, int bases) {
        return covered(query, bases, true) >= bases;
    }

    /**
     * @param decide stop once {@code enough} bases are covered, or can no longer be. The bases
     *               counted by then are at least, or fewer than, {@code enough} as well.
     */
    private int covered(String query, int enough, boolean decide) {
        final long[] q = codes(query, k);
        final int reach = MAX_GAP + k / 2;                       // a stretch starts at most this far back
        final Diagonals diagonals = Diagonals.get(length + q.length);
        final int[] runs = diagonals.runs;
        final int zero = diagonals.advance(q.length + MAX_GAP + 1);
        int[] start = new int[16], end = new int[16];            // the covered stretches, apart from each other
        int stretches = 0, covered = 0;
        for (int i = 0; i < q.length; i++) {
            if (decide && (covered >= enough || covered + query.length() - Math.max(0, i - reach) < enough)) {
                break;
            }
            if (q[i] < 0) {
                continue;
            }
            int n = head[slot(q[i])] - 1;
            while (n >= 0 && kmer[n] != q[i]) {
                n = next[n] - 1;
            }
            if (n < 0) {
                continue;
            }
            int left = i + k;                                    // where the stretch that ends here starts
            for (int t = from[n]; t < from[n + 1]; t++) {
                final int d = 2 * (place[t] - i + q.length);
                final int before = runs[d] - zero;               // the k-mer before this one on the diagonal
                runs[d] = zero + i;
                if (before < 0 || i - before > MAX_GAP) {
                    runs[d + 1] = i;
                } else if (i - runs[d + 1] >= k / 2) {           // a lone k-mer may be chance
                    left = Math.min(left, before - runs[d + 1] >= k / 2 ? before : runs[d + 1]);
                }
            }
            if (left < i + k) {
                covered += i + k - left;
                while (stretches > 0 && end[stretches - 1] >= left) {
                    stretches--;
                    covered -= end[stretches] - Math.max(left, start[stretches]);
                    if (start[stretches] < left) {
                        left = start[stretches];
                    }
                }
                if (stretches == start.length) {
                    start = Arrays.copyOf(start, 2 * stretches);
                    end = Arrays.copyOf(end, 2 * stretches);
                }
                start[stretches] = left;
                end[stretches++] = i + k;
            }
        }
        return covered;
    }

    /**
     * The last shared k-mer and the start of the current run on every diagonal, side by side.
     * A tandem array shares k-mers with another one on very many diagonals, so the k-mers are
     * not collected and sorted, and the table is not cleared between queries: each query counts
     * its positions from a number above all that were stored before.
     */
    private static final class Diagonals {

        /** Tables up to this length are kept for the next query of the thread. */
        private static final int KEPT = 1 << 21;
        private static final ThreadLocal<Diagonals> OWN = ThreadLocal.withInitial(() -> new Diagonals(1 << 12));

        final int[] runs;
        private int free = 1;

        private Diagonals(int n) {
            runs = new int[Math.multiplyExact(2, n)];
        }

        static Diagonals get(int n) {
            Diagonals own = OWN.get();
            if (own.runs.length / 2 < n) {
                own = new Diagonals((n <= KEPT) ? Math.min(KEPT, Math.max(n, own.runs.length)) : n);
                if (n <= KEPT) {
                    OWN.set(own);
                }
            }
            return own;
        }

        /** Reserves the next {@code n} numbers and returns the first of them. */
        int advance(int n) {
            if (free > Integer.MAX_VALUE - n) {
                Arrays.fill(runs, 0);
                free = 1;
            }
            final int at = free;
            free += n;
            return at;
        }
    }

    private static long[] codes(String s, int k) {
        final long mask = (1L << (2 * k)) - 1;
        final long[] out = new long[Math.max(0, s.length() - k + 1)];
        long kmer = 0;
        int valid = 0;
        for (int i = 0; i < s.length(); i++) {
            final int b = SequencesClustering.baseCode(s.charAt(i));
            valid = (b < 0) ? 0 : valid + 1;
            kmer = ((kmer << 2) | (b & 3)) & mask;
            if (i >= k - 1) {
                out[i - k + 1] = (valid >= k) ? kmer : -1;
            }
        }
        return out;
    }
}
