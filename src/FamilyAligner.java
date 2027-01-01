import java.util.Arrays;

/**
 * Local pairwise alignment of one repeat copy against the seed of its family,
 * the building block of the {@code -msa} output ({@link FamilyAlignment}).
 *
 * <p>Scoring is that used to validate the clustering in the documentation: match +2,
 * mismatch -3, a gap of n bases costs 5 + 2n. A base outside A/C/G/T scores -1
 * against anything.
 *
 * <p>Two routes lead to an alignment:
 * <ul>
 * <li><b>Exact</b> (Gotoh/Smith-Waterman) while the comparison is at most
 * {@link #EXACT_CELLS} cells. Two score-only passes locate the optimal local
 * alignment in linear memory; only that region is then traced back.</li>
 * <li><b>Anchored</b> above that, where the quadratic cost is out of reach (blocks
 * of a joint run can be megabases long): exact matches of at least
 * {@link #ANCHOR_K} bases are chained, the stretches between them are aligned
 * globally and both ends are extended. When no significant chain exists, the exact
 * route is still tried up to {@link #FALLBACK_CELLS}.</li>
 * </ul>
 *
 * <p>The seed-side index is built once and shared, so {@link #align} may be called
 * from several threads at a time. The result does not depend on the thread count.
 */
final class FamilyAligner {

    static final int MATCH = 2;
    static final int MISMATCH = -3;
    static final int UNKNOWN = -1;      // either base is not A/C/G/T
    static final int GAP_FIRST = 7;     // cost of the first base of a gap (open 5 + extend 2)
    static final int GAP_NEXT = 2;      // cost of every further base

    /** Largest expected number of chance alignments this good that is still accepted. */
    static final double MAX_EVALUE = 1e-3;
    private static final double KARLIN_K = 0.41;

    static final long EXACT_CELLS = 25_000_000L;
    static final long FALLBACK_CELLS = 100_000_000L;
    private static final long DIRECT_CELLS = 4_000L;       // fewer are traced without looking for the end first
    private static final long TRACE_CELLS = 64_000_000L;   // one byte each, per thread

    static final int ANCHOR_K = 15;
    private static final int MAX_SEED_HITS = 16;    // a k-mer more frequent in the seed is no anchor
    private static final int MAX_CHAIN_GAP = 4000;  // keeps every inter-anchor DP at 16 M cells
    private static final int CHAIN_LOOKBACK = 64;
    private static final int END_WINDOW = 2000;     // how far the chain ends are extended

    private static final int NEG = Integer.MIN_VALUE / 2;

    /** Alignment operations, read along the seed: pair, base only in the copy, base only in the seed. */
    static final byte PAIR = 'M';
    static final byte INSERT = 'I';
    static final byte DELETE = 'D';

    /** One local alignment; starts are 0-based offsets into the seed and the oriented copy. */
    record Alignment(int seedStart, int copyStart, byte[] ops, int score) {

        int copyLength() {
            return count(PAIR) + count(INSERT);
        }

        private int count(byte op) {
            int n = 0;
            for (byte b : ops) {
                if (b == op) {
                    n++;
                }
            }
            return n;
        }
    }

    private final byte[] seed;
    private final double[] seedFreq;
    private final long exactCells;
    private volatile long[] index;      // sorted (k-mer << 32 | position), built on first use

    FamilyAligner(byte[] seedCodes) {
        this(seedCodes, EXACT_CELLS);
    }

    /** @param exactCells largest comparison that goes the exact route without trying the anchored one */
    FamilyAligner(byte[] seedCodes, long exactCells) {
        this.seed = seedCodes;
        this.exactCells = exactCells;
        this.seedFreq = frequencies(seedCodes);
    }

    /** A,C,G,T/U (either case) to 0..3, everything else to 4. */
    static byte[] encode(String s) {
        byte[] r = new byte[s.length()];
        for (int i = 0; i < r.length; i++) {
            r[i] = switch (s.charAt(i)) {
                case 'a', 'A' -> 0;
                case 'c', 'C' -> 1;
                case 'g', 'G' -> 2;
                case 't', 'T', 'u', 'U' -> 3;
                default -> 4;
            };
        }
        return r;
    }

    static byte[] reverseComplement(byte[] s) {
        byte[] r = new byte[s.length];
        for (int i = 0; i < s.length; i++) {
            byte c = s[s.length - 1 - i];
            r[i] = (c < 4) ? (byte) (3 - c) : 4;
        }
        return r;
    }

    /** The best local alignment of {@code copy} (already oriented) to the seed, or null if none is significant. */
    Alignment align(byte[] copy) {
        if (copy.length == 0 || seed.length == 0) {
            return null;
        }
        if (copy == seed) {
            int start = startAlone();
            if (start >= 0) {
                byte[] ops = new byte[seed.length - start];
                Arrays.fill(ops, PAIR);
                return new Alignment(start, start, ops, MATCH * ops.length);
            }
        }
        int minScore = minimalScore(copy);
        long cells = (long) copy.length * seed.length;
        if (cells <= exactCells) {
            return alignExact(copy, minScore);
        }
        Alignment a = alignAnchored(copy);
        if (a != null && a.score() >= minScore) {
            return a;
        }
        return (cells <= FALLBACK_CELLS) ? alignExact(copy, minScore) : null;
    }

    /** Whether it is certain without a calculation that the whole seed aligned to itself is one row of pairs. */
    boolean isWholeAlone() {
        return startAlone() == 0;
    }

    /**
     * Where the seed aligned to itself begins: it is one row of pairs from there to the end. -1 if
     * that is not certain without a calculation, as with unknown bases, which are left to {@link #align}.
     *
     * <p>In the exact route nothing has as high a score as the whole seed. In the anchored one no match
     * begins before the first anchor, and the one that begins there takes the rest of the seed. No chain
     * can be better, and as this match is the first one, it is the chain. To the left it is extended by
     * up to {@link #END_WINDOW} bases. Without any anchor the exact route is taken, if that is not too long.
     */
    int startAlone() {
        for (byte b : seed) {
            if (b > 3) {
                return -1;
            }
        }
        long cells = (long) seed.length * seed.length;
        int start = 0;
        if (cells > exactCells) {
            int anchor = firstAnchor();
            if (anchor < 0 && cells > FALLBACK_CELLS) {
                return -1;
            }
            start = Math.max(0, anchor - END_WINDOW);
        }
        return (MATCH * (seed.length - start) < minimalScore(seed)) ? -1 : start;
    }

    /** The first k-mer of the seed, which has no unknown bases, that is not too frequent in it; -1 if there is none. */
    private int firstAnchor() {
        int same = 0;
        for (int p = 0; p + ANCHOR_K <= seed.length; p++) {
            same += Arrays.equals(seed, p, p + ANCHOR_K, seed, 0, ANCHOR_K) ? 1 : 0;
        }
        if (same <= MAX_SEED_HITS) {             // most often, and then the index is not needed
            return (same > 0) ? 0 : -1;
        }
        final long[] idx = seedIndex();
        final long mask = (1L << (2 * ANCHOR_K)) - 1;
        long km = 0;
        for (int e = 0; e < seed.length; e++) {
            km = ((km << 2) | seed[e]) & mask;
            if (e >= ANCHOR_K - 1) {
                int next = lowerBound(idx, km << 32) + MAX_SEED_HITS;
                if (next >= idx.length || (idx[next] >>> 32) != km) {
                    return e - ANCHOR_K + 1;
                }
            }
        }
        return -1;
    }

    // ── Significance ────────────────────────────────────────────────────────────

    /**
     * The lowest score with an expected chance count of at most {@link #MAX_EVALUE}.
     * The Karlin-Altman lambda is solved for the base composition of this very pair,
     * because two AT-rich sequences reach a high score by chance far more easily.
     */
    int minimalScore(byte[] copy) {
        double[] f = frequencies(copy);
        double pm = 0;
        for (int i = 0; i < 4; i++) {
            pm += f[i] * seedFreq[i];
        }
        double lo = 0.02;
        double hi = 2.0;
        for (int it = 0; it < 50; it++) {
            double x = (lo + hi) / 2;
            if (pm * Math.exp(MATCH * x) + (1 - pm) * Math.exp(MISMATCH * x) > 1) {
                hi = x;
            } else {
                lo = x;
            }
        }
        double space = (double) copy.length * seed.length;
        return (int) Math.ceil(Math.log(KARLIN_K * space / MAX_EVALUE) / lo);
    }

    private static double[] frequencies(byte[] s) {
        double[] f = new double[4];
        int n = 0;
        for (byte c : s) {
            if (c < 4) {
                f[c]++;
                n++;
            }
        }
        for (int i = 0; i < 4 && n > 0; i++) {
            f[i] /= n;
        }
        return f;
    }

    private static int pairScore(byte a, byte b) {
        return ((a | b) > 3) ? UNKNOWN : (a == b) ? MATCH : MISMATCH;
    }

    // ── Exact route ─────────────────────────────────────────────────────────────

    private Alignment alignExact(byte[] copy, int minScore) {
        int[] end = scan(copy, copy.length, seed, seed.length, false, Integer.MAX_VALUE);
        if (end[0] < minScore) {
            return null;
        }
        // From the end cell backwards: the start is where the same score is reached again.
        // A positive score bounds the unpaired bases of either side by the paired ones
        // (2 lost per gap base, 2 won per match), so twice the other side is far enough.
        byte[] rc = reversed(copy, (int) Math.max(0, end[1] - 2L * end[2]), end[1]);
        byte[] rs = reversed(seed, (int) Math.max(0, end[2] - 2L * end[1]), end[2]);
        int[] begin = scan(rc, rc.length, rs, rs.length, true, end[0]);
        int c0 = end[1] - begin[1];
        int s0 = end[2] - begin[2];
        if ((long) (end[1] - c0 + 1) * (end[2] - s0 + 1) > TRACE_CELLS) {
            return null;
        }
        Ops ops = new Ops();
        trace(copy, c0, end[1], seed, s0, end[2], true, end[0], ops);
        return new Alignment(s0, c0, ops.toArray(), end[0]);
    }

    /**
     * Score-only Gotoh pass in linear memory. Returns {best score, copy end, seed end}, the ends
     * exclusive: of equal cells the one with the shortest copy, then with the shortest seed.
     * {@code fromOrigin} forces the alignment to begin at (0,0); the search then ends where the
     * score {@code goal} is reached, which none exceeds.
     *
     * <p>The cells are computed by antidiagonals: those of one do not depend on each other, so
     * the compiler can take several at a time. Every array is indexed by the place in the seed.
     */
    private static int[] scan(byte[] q, int n, byte[] s, int m, boolean fromOrigin, int goal) {
        boolean unknown = false;
        int[] rq = new int[n];             // a bit for each base, the copy backwards
        for (int i = 0; i < n; i++) {
            rq[n - 1 - i] = 1 << q[i];
            unknown |= q[i] > 3;
        }
        int[] sq = new int[m + 1];
        for (int j = 1; j <= m; j++) {
            sq[j] = 1 << s[j - 1];
            unknown |= s[j - 1] > 3;
        }
        int[] h = new int[m + 1];          // this antidiagonal, the last and the one before
        int[] h1 = new int[m + 1];
        int[] h2 = new int[m + 1];
        int[] ins = new int[m + 1];
        int[] del = new int[m + 1];
        int[] del1 = new int[m + 1];
        Arrays.fill(ins, NEG);
        del[0] = NEG;
        del1[0] = NEG;
        final int floor = fromOrigin ? NEG : 0;
        h1[0] = border(1, fromOrigin);
        h1[1] = border(1, fromOrigin);
        int best = 0;
        int bi = 0;
        int bj = 0;
        int rows = n;
        for (int k = 2; k <= rows + m; k++) {
            int lo = Math.max(1, k - rows);
            int hi = Math.min(m, k - 1);
            int top = antidiagonal(h, h1, h2, ins, del, del1, rq, n - k, sq, lo, hi + 1, floor, unknown);
            if (top >= best && top > 0) {
                int j = hi;
                while (h[j] != top) {
                    j--;
                }
                if (top > best || k - j < bi) {
                    best = top;
                    bi = k - j;
                    bj = j;
                    if (best == goal) {
                        rows = bi - 1;     // only a shorter copy could be better
                    }
                }
            }
            if (k <= n) {
                h[0] = border(k, fromOrigin);
            }
            if (k <= m) {
                h[k] = border(k, fromOrigin);
            }
            int[] t = h2;
            h2 = h1;
            h1 = h;
            h = t;
            t = del1;
            del1 = del;
            del = t;
        }
        return new int[]{best, bi, bj};
    }

    /** The score of a gap of {@code n} bases before the first pair. */
    private static int border(int n, boolean fromOrigin) {
        return fromOrigin ? -GAP_FIRST - (n - 1) * GAP_NEXT : 0;
    }

    /** The cells lo to end - 1 of one antidiagonal; returns the highest score. In one loop they would not be vectorised. */
    private static int antidiagonal(int[] h, int[] h1, int[] h2, int[] ins, int[] del, int[] del1,
            int[] rq, int shift, int[] sq, int lo, int end, int floor, boolean unknown) {
        for (int j = lo; j < end; j++) {
            ins[j] = Math.max(h1[j] - GAP_FIRST, ins[j] - GAP_NEXT);
        }
        for (int j = lo; j < end; j++) {
            del[j] = Math.max(h1[j - 1] - GAP_FIRST, del1[j - 1] - GAP_NEXT);
        }
        for (int j = lo; j < end; j++) {
            h[j] = h2[j - 1] + MISMATCH + (-(rq[shift + j] & sq[j]) >> 31 & MATCH - MISMATCH);
        }
        if (unknown) {
            for (int j = lo; j < end; j++) {
                if ((rq[shift + j] | sq[j]) >= 16) {
                    h[j] = h2[j - 1] + UNKNOWN;
                }
            }
        }
        int top = NEG;
        for (int j = lo; j < end; j++) {
            int x = Math.max(Math.max(h[j], floor), Math.max(ins[j], del[j]));
            h[j] = x;
            top = Math.max(top, x);
        }
        return top;
    }

    /**
     * Gotoh alignment of q[q0,q1) and s[s0,s1) from its top-left corner, with traceback.
     * {@code global} ends in the opposite corner; otherwise the end is the best-scoring
     * cell (an extension). When the {@code score} of a global alignment, or a lower one, is known, only the cells
     * are computed that its path can reach: every gap costs a part of the score that equal bases
     * would give. Appends the operations and returns {copy, seed} bases used.
     */
    static int[] trace(byte[] q, int q0, int q1, byte[] s, int s0, int s1, boolean global, int score, Ops out) {
        int n = q1 - q0;
        int m = s1 - s0;
        // n = pairs + insertions and score <= 2 pairs - 2 insertions - 2 deletions bound the insertions
        int maxIns = (score == NEG) ? n : (int) Math.min(n, (4L * n - 2L * m - score) / 6);
        int maxDel = (score == NEG) ? m : Math.min(m, maxIns + m - n);
        boolean band = maxIns + maxDel < m;
        if (!band) {
            maxIns = n;
            maxDel = m;
        }
        int w = band ? maxIns + maxDel : m + 1;             // cell (i, j) is at i * w + j + shift
        int shift = band ? maxIns : 0;
        // bits 0-1: source of H (0 pair, 1 insert, 2 delete); bit 2 / 3: the gap was extended
        byte[] tb = new byte[n * w + shift + m + 1];
        int[] h = new int[m + 1];
        int[] ins = new int[m + 1];
        Arrays.fill(ins, NEG);
        Arrays.fill(h, NEG);
        h[0] = 0;
        for (int j = 1; j <= maxDel; j++) {
            h[j] = -GAP_FIRST - (j - 1) * GAP_NEXT;
            tb[j + shift] = (byte) (2 | (j > 1 ? 8 : 0));
        }
        int best = 0;
        int bi = 0;
        int bj = 0;
        for (int i = 1; i <= n; i++) {
            byte c = q[q0 + i - 1];
            int row = i * w + shift;
            int first = Math.max(1, i - maxIns);
            int last = Math.min(m, band ? i + maxDel : m);
            int diag = h[first - 1];
            int left = NEG;
            if (i <= maxIns) {
                left = -GAP_FIRST - (i - 1) * GAP_NEXT;
                h[0] = left;
                tb[row] = (byte) (1 | (i > 1 ? 4 : 0));
            }
            int del = NEG;
            for (int j = first; j <= last; j++) {
                int t = 0;
                int up = h[j];
                int v = up - GAP_FIRST;
                if (ins[j] - GAP_NEXT > v) {
                    v = ins[j] - GAP_NEXT;
                    t |= 4;
                }
                ins[j] = v;
                int d = left - GAP_FIRST;
                if (del - GAP_NEXT > d) {
                    d = del - GAP_NEXT;
                    t |= 8;
                }
                del = d;
                int x = diag + pairScore(c, s[s0 + j - 1]);
                if (v > x) {
                    x = v;
                    t |= 1;
                }
                if (d > x) {
                    x = d;
                    t = (t & ~3) | 2;
                }
                h[j] = x;
                tb[row + j] = (byte) t;
                diag = up;
                left = x;
                if (x > best) {
                    best = x;
                    bi = i;
                    bj = j;
                }
            }
        }
        int i = global ? n : bi;
        int j = global ? m : bj;
        int[] used = {i, j};
        int from = out.size;
        int state = 0;
        while (i > 0 || j > 0) {
            int t = tb[i * w + j + shift];
            if (state == 0) {
                state = t & 3;
                if (state == 0) {
                    out.add(PAIR);
                    i--;
                    j--;
                    continue;
                }
            }
            if (state == 1) {
                out.add(INSERT);
                state = ((t & 4) != 0) ? 1 : 0;
                i--;
            } else {
                out.add(DELETE);
                state = ((t & 8) != 0) ? 2 : 0;
                j--;
            }
        }
        out.reverseFrom(from);
        return used;
    }

    // ── Anchored route ──────────────────────────────────────────────────────────

    Alignment alignAnchored(byte[] copy) {
        int[][] chain = chain(copy);
        if (chain == null) {
            return null;
        }
        Ops ops = new Ops();

        // left end, extended on the reversed prefixes
        int c0 = chain[0][0];
        int s0 = chain[0][1];
        byte[] rc = reversed(copy, Math.max(0, c0 - END_WINDOW), c0);
        byte[] rs = reversed(seed, Math.max(0, s0 - END_WINDOW), s0);
        int[] used = extend(rc, 0, rc.length, rs, 0, rs.length, ops);
        ops.reverseFrom(0);
        int copyStart = c0 - used[0];
        int seedStart = s0 - used[1];

        int c = c0;
        int s = s0;
        for (int[] a : chain) {
            trace(copy, c, a[0], seed, s, a[1], true, oneGap(copy, c, a[0], seed, s, a[1]), ops);
            for (int t = 0; t < a[2]; t++) {
                ops.add(PAIR);
            }
            c = a[0] + a[2];
            s = a[1] + a[2];
        }
        extend(copy, c, Math.min(copy.length, c + END_WINDOW), seed, s, Math.min(seed.length, s + END_WINDOW), ops);

        byte[] o = ops.toArray();
        return new Alignment(seedStart, copyStart, o, score(copy, copyStart, seed, seedStart, o));
    }

    /**
     * Extends an alignment from the top-left corner of q[q0,q1) and s[s0,s1) to the cell with the best
     * score. That score is positive, or nothing is added, so neither side takes twice as many bases as
     * the other. Where there is much to calculate, the cell is found first, and only the way to it traced.
     */
    static int[] extend(byte[] q, int q0, int q1, byte[] s, int s0, int s1, Ops out) {
        q1 = (int) Math.min(q1, q0 + 2L * (s1 - s0));
        s1 = (int) Math.min(s1, s0 + 2L * (q1 - q0));
        if ((long) (q1 - q0) * (s1 - s0) <= DIRECT_CELLS) {
            return trace(q, q0, q1, s, s0, s1, false, NEG, out);
        }
        byte[] a = Arrays.copyOfRange(q, q0, q1);
        byte[] b = Arrays.copyOfRange(s, s0, s1);
        int[] end = scan(a, a.length, b, b.length, true, Integer.MAX_VALUE);
        return trace(a, 0, end[1], b, 0, end[2], true, end[0], out);
    }

    /** The best score of q[q0,q1) and s[s0,s1) with all their bases and one gap at most: no global alignment is worse. */
    static int oneGap(byte[] q, int q0, int q1, byte[] s, int s0, int s1) {
        int pairs = Math.min(q1 - q0, s1 - s0);
        int score = 0;
        for (int i = 1; i <= pairs; i++) {
            score += pairScore(q[q1 - i], s[s1 - i]);
        }
        int best = score;                            // the gap comes first; now it moves to the end
        for (int i = 0; i < pairs && q1 - q0 != s1 - s0; i++) {
            score += pairScore(q[q0 + i], s[s0 + i]) - pairScore(q[q1 - pairs + i], s[s1 - pairs + i]);
            best = Math.max(best, score);
        }
        int gap = Math.abs((q1 - q0) - (s1 - s0));
        return (gap == 0) ? best : best - GAP_FIRST - (gap - 1) * GAP_NEXT;
    }

    /** Recomputes the score of a finished alignment from its operations. */
    static int score(byte[] copy, int c, byte[] seed, int s, byte[] ops) {
        int score = 0;
        byte last = PAIR;
        for (byte op : ops) {
            if (op == PAIR) {
                score += pairScore(copy[c++], seed[s++]);
            } else {
                score -= (op == last) ? GAP_NEXT : GAP_FIRST;
                if (op == INSERT) {
                    c++;
                } else {
                    s++;
                }
            }
            last = op;
        }
        return score;
    }

    /** The best collinear chain of exact matches as {copy start, seed start, length}, overlaps trimmed. */
    private int[][] chain(byte[] copy) {
        long[] idx = seedIndex();
        Ints as = new Ints();      // triples: copy start, seed start, length
        final long mask = (1L << (2 * ANCHOR_K)) - 1;
        long km = 0;
        int run = 0;
        boolean prevUsed = false;  // the k-mer one base earlier was a valid, not too frequent one
        for (int e = 0; e < copy.length; e++) {
            if (copy[e] > 3) {
                run = 0;
                prevUsed = false;
                continue;
            }
            km = ((km << 2) | copy[e]) & mask;
            if (++run < ANCHOR_K) {
                continue;
            }
            int q = e - ANCHOR_K + 1;
            int lo = lowerBound(idx, km << 32);
            int hi = lo;
            while (hi < idx.length && (idx[hi] >>> 32) == km && hi - lo <= MAX_SEED_HITS) {
                hi++;
            }
            if (hi - lo > MAX_SEED_HITS) {
                prevUsed = false;
                continue;
            }
            for (int t = lo; t < hi; t++) {
                int p = (int) idx[t];
                if (prevUsed && p > 0 && copy[q - 1] == seed[p - 1]) {
                    continue;      // inside a match already recorded
                }
                int len = ANCHOR_K;
                while (q + len < copy.length && p + len < seed.length
                        && copy[q + len] < 4 && copy[q + len] == seed[p + len]) {
                    len++;
                }
                as.add(q, p, len);
            }
            prevUsed = true;
        }
        int n = as.size / 3;
        if (n == 0) {
            return null;
        }

        // anchors come ordered by copy position, which is all the chaining needs
        int[] a = as.data;
        double[] f = new double[n];
        int[] prev = new int[n];
        int top = 0;
        for (int j = 0; j < n; j++) {
            f[j] = a[3 * j + 2];
            prev[j] = -1;
            for (int i = j - 1; i >= Math.max(0, j - CHAIN_LOOKBACK); i--) {
                link(a, f, prev, i, j);
            }
            if (j > 0) {
                link(a, f, prev, top, j);  // a very long match may lie far behind many chance ones
            }
            if (f[j] > f[top]) {
                top = j;
            }
        }
        int count = 0;
        for (int j = top; j >= 0; j = prev[j]) {
            count++;
        }
        int[][] r = new int[count][];
        for (int j = top; j >= 0; j = prev[j]) {
            int ov = (prev[j] < 0) ? 0 : overlap(a, prev[j], j);
            r[--count] = new int[]{a[3 * j] + ov, a[3 * j + 1] + ov, a[3 * j + 2] - ov};
        }
        return r;
    }

    private static int overlap(int[] a, int i, int j) {
        return Math.max(0, Math.max(a[3 * i] + a[3 * i + 2] - a[3 * j],
                a[3 * i + 1] + a[3 * i + 2] - a[3 * j + 1]));
    }

    private static void link(int[] a, double[] f, int[] prev, int i, int j) {
        if (a[3 * i] >= a[3 * j] || a[3 * i + 1] >= a[3 * j + 1]) {
            return;
        }
        int ov = overlap(a, i, j);
        int gain = a[3 * j + 2] - ov;
        int gc = a[3 * j] + ov - a[3 * i] - a[3 * i + 2];
        int gs = a[3 * j + 1] + ov - a[3 * i + 1] - a[3 * i + 2];
        if (gain < 1 || gc > MAX_CHAIN_GAP || gs > MAX_CHAIN_GAP) {
            return;
        }
        int shift = Math.abs(gc - gs);
        double v = f[i] + gain - 0.01 * Math.max(gc, gs)
                - (shift > 0 ? 2 + 0.05 * shift : 0);
        if (v > f[j]) {
            f[j] = v;
            prev[j] = i;
        }
    }

    private long[] seedIndex() {
        long[] r = index;
        if (r == null) {
            synchronized (this) {
                r = index;
                if (r == null) {
                    r = buildIndex();
                    index = r;
                }
            }
        }
        return r;
    }

    private long[] buildIndex() {
        long[] r = new long[Math.max(0, seed.length - ANCHOR_K + 1)];
        final long mask = (1L << (2 * ANCHOR_K)) - 1;
        long km = 0;
        int run = 0;
        int n = 0;
        for (int e = 0; e < seed.length; e++) {
            if (seed[e] > 3) {
                run = 0;
                continue;
            }
            km = ((km << 2) | seed[e]) & mask;
            if (++run >= ANCHOR_K) {
                r[n++] = (km << 32) | (e - ANCHOR_K + 1);
            }
        }
        r = Arrays.copyOf(r, n);
        Arrays.sort(r);
        return r;
    }

    private static int lowerBound(long[] a, long key) {
        int lo = 0;
        int hi = a.length;
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (a[mid] < key) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        return lo;
    }

    private static byte[] reversed(byte[] s, int from, int to) {
        byte[] r = new byte[to - from];
        for (int i = 0; i < r.length; i++) {
            r[i] = s[to - 1 - i];
        }
        return r;
    }

    // ── Growable arrays ─────────────────────────────────────────────────────────

    static final class Ops {

        private byte[] data = new byte[256];
        private int size;

        void add(byte b) {
            if (size == data.length) {
                data = Arrays.copyOf(data, size * 2);
            }
            data[size++] = b;
        }

        void reverseFrom(int from) {
            for (int i = from, j = size - 1; i < j; i++, j--) {
                byte t = data[i];
                data[i] = data[j];
                data[j] = t;
            }
        }

        byte[] toArray() {
            return Arrays.copyOf(data, size);
        }
    }

    private static final class Ints {

        private int[] data = new int[96];
        private int size;

        void add(int x, int y, int z) {
            if (size + 3 > data.length) {
                data = Arrays.copyOf(data, data.length * 2);
            }
            data[size++] = x;
            data[size++] = y;
            data[size++] = z;
        }
    }
}
