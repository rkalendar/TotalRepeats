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
    private final long[] code;             // the k-mer starting at each container position, -1 = none
    private final int[] head;              // first place + 1 of the k-mers of a hash slot, 0 = none
    private final int[] next;              // next place + 1 in the same slot
    private final int shift;

    SharedRuns(String container, int k) {
        this.k = k;
        this.code = codes(container, k);
        final int bits = Math.max(4, Math.min(30, 33 - Integer.numberOfLeadingZeros(code.length)));
        this.shift = 64 - bits;
        this.head = new int[1 << bits];
        this.next = new int[code.length];
        for (int p = code.length - 1; p >= 0; p--) {
            if (code[p] >= 0) {
                final int slot = slot(code[p]);
                next[p] = head[slot];
                head[slot] = p + 1;
            }
        }
    }

    private int slot(long kmer) {
        return (int) (kmer * 0x9E3779B97F4A7C15L >>> shift);
    }

    /** Bases of {@code query}, given in the orientation of the container, that lie in shared runs. */
    int covered(String query) {
        final long[] q = codes(query, k);
        long[] hits = new long[Math.max(16, q.length)];         // diagonal << 32 | query position
        int n = 0;
        for (int i = 0; i < q.length; i++) {
            if (q[i] < 0) {
                continue;
            }
            int places = 0;
            for (int p = head[slot(q[i])] - 1; p >= 0 && places < MAX_PLACES; p = next[p] - 1) {
                if (code[p] == q[i]) {
                    if (n == hits.length) {
                        hits = Arrays.copyOf(hits, n * 2);
                    }
                    hits[n++] = ((long) p - i + q.length) << 32 | i;
                    places++;
                }
            }
        }
        Arrays.sort(hits, 0, n);

        final int[] edge = new int[query.length() + 1];          // +1 where a run starts, -1 after its end
        for (int from = 0, to; from < n; from = to) {
            to = from + 1;
            while (to < n && hits[to] >>> 32 == hits[from] >>> 32 && (int) hits[to] - (int) hits[to - 1] <= MAX_GAP) {
                to++;
            }
            final int first = (int) hits[from], last = (int) hits[to - 1];
            if (last - first >= k / 2) {                         // a lone k-mer may be chance
                edge[first]++;
                edge[last + k]--;
            }
        }
        int depth = 0, covered = 0;
        for (int i = 0; i < query.length(); i++) {
            depth += edge[i];
            covered += (depth > 0) ? 1 : 0;
        }
        return covered;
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
