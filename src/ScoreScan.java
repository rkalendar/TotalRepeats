import java.util.Arrays;

/**
 * The best alignment of two sequences with the scores of {@link FamilyAligner}: its score, where it ends,
 * and if need be its way.
 *
 * <p>The cells are computed by antidiagonals: those of one do not depend on each other, so the
 * compiler can take several at a time. Every array is indexed by the place in the seed.
 *
 * <p>Most cells cannot be on the best alignment, and most of these are left out: a cell is needed
 * only if its score and the most that the bases behind it can add ({@link Gains}) reach the best score
 * known. That is a bound, not an estimate, so the result is that of all cells. On each antidiagonal
 * the cells from the first to the last one needed are computed.
 */
final class ScoreScan {

    private static final int NEG = FamilyAligner.NEG;
    private static final int MATCH = FamilyAligner.MATCH;
    private static final int MISMATCH = FamilyAligner.MISMATCH;
    private static final int UNKNOWN = FamilyAligner.UNKNOWN;
    private static final int GAP_FIRST = FamilyAligner.GAP_FIRST;
    private static final int GAP_NEXT = FamilyAligner.GAP_NEXT;
    private static final int GAP_OPEN = GAP_FIRST - GAP_NEXT;

    private static final int FEW = 32;           // cells of an antidiagonal that are not worth several loops

    // The first try for an alignment whose score is not known: it may lose this much against the bound, and as much
    // as a part of the bases of the shorter sequence.
    private static final int LOST = 20;
    private static final int PART = 3;

    /** LOCAL: from anywhere to anywhere; CORNER: from the first bases of both to anywhere; ACROSS: all bases of both. */
    private enum Kind { LOCAL, CORNER, ACROSS }

    private final int n;
    private final int m;
    private final boolean local;
    private final boolean across;
    private final int least;
    private final boolean isBest;
    private final Gains gains;
    private final Cells cells;

    private final int[] rq;                      // a bit for each base, the copy backwards
    private final int[] sq;
    private final boolean unknown;               // whether there are bases other than A/C/G/T

    private int[] h;                             // the scores of this antidiagonal, the last and the one before
    private int[] h1;
    private int[] h2;
    private final int[] ins;                     // those of the cells in a gap
    private int[] del;
    private int[] del1;
    private int a1 = 0;                          // the first and the last cell needed of the last antidiagonal
    private int b1 = 1;
    private int a2 = 0;                          // and of the one before
    private int b2 = 0;
    private int lo1 = 1;                         // the first and the last one computed, without the border
    private int hi1 = 0;
    private int lo2 = 1;
    private int hi2 = -1;
    private int first;                           // where alignments may begin on the next ones
    private int last;

    private int best;
    private int at = 0;                          // the antidiagonal of the best
    private int bi = 0;                          // its copy end; -1: not looked up yet
    private int rows;                            // the last one that is of use

    /**
     * For the best alignment of this kind with {@code least} or a higher score; {@code isBest} says that none has a
     * higher one. The scores of the cells are handed to {@code cells}, if not null.
     */
    private ScoreScan(byte[] copy, byte[] seed, Kind kind, int least, boolean isBest, Gains gains, Cells cells) {
        n = copy.length;
        m = seed.length;
        local = kind == Kind.LOCAL;
        across = kind == Kind.ACROSS;
        this.least = least;
        this.isBest = isBest;
        this.gains = gains;
        this.cells = cells;
        rq = new int[n];
        sq = new int[m + 1];
        int all = 0;
        for (int i = 0; i < n; i++) {
            rq[n - 1 - i] = 1 << copy[i];
            all |= copy[i];
        }
        for (int j = 1; j <= m; j++) {
            sq[j] = 1 << seed[j - 1];
            all |= seed[j - 1];
        }
        unknown = all > 3;
        h = row();
        h1 = row();
        h2 = row();
        ins = row();
        del = row();
        del1 = row();
        h2[0] = 0;
        h1[0] = border(1);
        h1[1] = border(1);
        if (cells != null) {
            cells.add(h2, 0, 0);
            cells.add(h1, 0, 1);
        }
        first = m + 1;
        last = -1;
        best = across ? least - 1 : 0;
        rows = n;
    }

    private int[] row() {
        final int[] r = new int[m + 2];
        r[0] = NEG;
        r[1] = NEG;
        return r;
    }

    /** The score of a gap of {@code bases} before the first pair. */
    private int border(int bases) {
        return local ? 0 : -GAP_OPEN - bases * GAP_NEXT;
    }

    /**
     * The best local alignment: {score, copy end, seed end}, the ends exclusive: of equal ones the one with the
     * shortest copy, then with the shortest seed. Only alignments with {@code least} (at least 1) or a higher score
     * are looked for; if there is none, the score returned is lower.
     */
    static int[] local(byte[] copy, byte[] seed, int least) {
        return new ScoreScan(copy, seed, Kind.LOCAL, least, false, new Gains(copy, seed, true), null).scan();
    }

    /** The same for an alignment that begins with the first base of both and ends anywhere. */
    static int[] corner(byte[] copy, byte[] seed) {
        return new ScoreScan(copy, seed, Kind.CORNER, 0, false, new Gains(copy, seed, true), null).scan();
    }

    /** The same when its score is known. */
    static int[] corner(byte[] copy, byte[] seed, int score) {
        return new ScoreScan(copy, seed, Kind.CORNER, score, true, new Gains(copy, seed, true), null).scan();
    }

    /** A score that such an alignment has at least: it is not followed where its score falls by more than {@code drop}. */
    static int cornerAbout(byte[] copy, byte[] seed, int drop) {
        return new ScoreScan(copy, seed, Kind.CORNER, 0, false, new Gains(copy.length, seed.length, drop), null).scan()[0];
    }

    /** The way of the best alignment of all bases of both, which are some, when its score is known. */
    static void path(byte[] copy, byte[] seed, int score, FamilyAligner.Ops out) {
        final Cells cells = new Cells(copy.length + seed.length);
        new ScoreScan(copy, seed, Kind.ACROSS, score, true, new Gains(copy, seed, false), cells).scan();
        cells.trace(copy, seed, out);
    }

    /**
     * The same when only a score is known that it reaches. The better an alignment is, the fewer cells are
     * needed, so a good one is looked for first.
     */
    static void pathFrom(byte[] copy, byte[] seed, int reached, FamilyAligner.Ops out) {
        final Gains gains = new Gains(copy, seed, false);
        final Cells cells = new Cells(copy.length + seed.length);
        final int most = gains.most(0, 0);
        int lost = LOST + Math.min(copy.length, seed.length) / PART;
        while (true) {
            final int least = Math.max(reached, most - lost);
            if (new ScoreScan(copy, seed, Kind.ACROSS, least, false, gains, cells).scan()[0] >= least) {
                cells.trace(copy, seed, out);
                return;
            }
            if (least == reached) {
                throw new IllegalStateException("the score is not " + reached);
            }
            cells.clear();
            lost *= 2;
        }
    }

    /** Returns {score, copy end, seed end}. The steps are methods of their own, as Java compiles small ones sooner. */
    private int[] scan() {
        for (int k = 2; k <= rows + m; k++) {
            if (local && (k - 2) % Gains.AT_ONCE == 0) {
                k = starts(k);
                if (k > rows + m) {
                    break;
                }
            }
            int lo = Math.min(Math.min(a1, a2 + 1), first);
            int hi = Math.max(Math.max(b1, b2) + 1, last);
            if (lo <= hi) {                      // the border is not computed, but the cells beside it are
                lo = Math.max(Math.min(lo, k - 1), Math.max(1, k - rows));
                hi = Math.min(Math.max(hi, 1), Math.min(m, k - 1));
            } else if (!local) {
                break;
            } else {                             // no cell is needed, but an alignment may begin further on
                lo = 1;
                hi = -1;
            }
            final int top = (lo <= hi) ? compute(k, lo, hi) : NEG;
            if (!across) {
                take(k, top, hi);
            } else if (k == n + m && lo <= hi) {
                best = h[m];
            }
            narrow(k, lo, hi);
            turn(lo, hi);
        }
        if (bi < 0) {
            final int j = find(h1, hi1);
            bi = at - ((j >= 0) ? j : find(h2, hi2));
        }
        return new int[]{best, bi, at - bi};
    }

    /** Where local alignments may begin from antidiagonal k on; returns a later one, if nothing is needed before it. */
    private int starts(int k) {
        final int want = Math.max(best, least);
        final int next = (a1 > b1 && a2 > b2 && bi >= 0) ? gains.nextStart(k, want) : k;
        first = gains.firstStart(next, want, Gains.AT_ONCE);
        last = gains.lastStart(next, want, first);
        return next;
    }

    /** Computes the cells from {@code lo} to {@code hi} of antidiagonal k; returns the highest score. */
    private int compute(int k, int lo, int hi) {
        // Nothing may be taken from cells left out, where older numbers stand.
        clear(h1, lo - 1, hi, lo1 - 1, hi1 + 1);
        clear(ins, lo, hi, lo1 - 1, hi1 + 1);
        clear(del1, lo - 1, hi - 1, lo1 - 1, hi1 + 1);
        clear(h2, lo - 1, hi - 1, lo2 - 1, hi2 + 1);
        final int floor = local ? 0 : NEG;
        return (hi - lo < FEW) ? few(h, h1, h2, ins, del, del1, rq, n - k, sq, lo, hi + 1, floor)
                : many(h, h1, h2, ins, del, del1, rq, n - k, sq, lo, hi + 1, floor, unknown);
    }

    /** Resets the cells from {@code lo} to {@code hi} outside of those from {@code first} to {@code last}. */
    private static void clear(int[] x, int lo, int hi, int first, int last) {
        if (lo < first) {
            Arrays.fill(x, lo, Math.min(first, hi + 1), NEG);
        }
        if (hi > last) {
            Arrays.fill(x, Math.max(last + 1, lo), hi + 1, NEG);
        }
    }

    /** Takes the best of this antidiagonal, if it is better than the one so far. */
    private void take(int k, int top, int hi) {
        if (top > best) {
            best = top;
            at = k;
            bi = -1;                             // most often the next ones are better still
            if (isBest && best == least) {
                bi = k - find(h, hi);
                rows = bi - 1;                   // only a shorter copy could be better
            }
            return;
        }
        if (bi < 0 && (at == k - 2 || top == best)) {
            bi = at - ((at == k - 2) ? find(h2, hi2) : find(h1, hi1));
        }
        if (top == best && top > 0) {
            final int i = k - find(h, hi);
            if (i < bi) {
                bi = i;
                at = k;
                if (isBest && best == least) {
                    rows = bi - 1;
                }
            }
        }
    }

    /** The last cell up to this one that has the best score; -1 if none has. */
    private int find(int[] x, int from) {
        int j = from;
        while (j >= 0 && x[j] != best) {
            j--;
        }
        return j;
    }

    /** Adds the border to the cells computed and finds the first and the last one that is needed. */
    private void narrow(int k, int lo, int hi) {
        h[lo - 1] = NEG;
        h[hi + 1] = NEG;
        ins[lo - 1] = NEG;
        ins[hi + 1] = NEG;
        del[lo - 1] = NEG;
        del[hi + 1] = NEG;
        int a = lo;
        int b = hi;
        if (lo <= hi) {
            if (lo == 1 && k <= n) {
                h[0] = border(k);
                a = 0;
            }
            if (hi == k - 1 && k <= m) {
                h[k] = border(k);
                b = k;
            }
            if (cells != null) {
                cells.add(h, a, b);
            }
            final int want = across ? least : Math.max(best, least);
            while (a <= b && h[a] + gains.most(k - a, a) < want) {
                a++;
            }
            while (b > a && h[b] + gains.most(k - b, b) < want) {
                b--;
            }
        }
        a2 = a1;
        b2 = b1;
        a1 = (a <= b) ? a : m + 1;
        b1 = (a <= b) ? b : -1;
    }

    /** Makes this antidiagonal the last one. */
    private void turn(int lo, int hi) {
        lo2 = lo1;
        hi2 = hi1;
        lo1 = lo;
        hi1 = hi;
        int[] t = h2;
        h2 = h1;
        h1 = h;
        h = t;
        t = del1;
        del1 = del;
        del = t;
    }

    /** The cells lo to end - 1 of one antidiagonal; returns the highest score. In one loop they would not be vectorised. */
    private static int many(int[] h, int[] h1, int[] h2, int[] ins, int[] del, int[] del1,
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

    /** The same one by one, which is faster for a few cells. */
    private static int few(int[] h, int[] h1, int[] h2, int[] ins, int[] del, int[] del1,
            int[] rq, int shift, int[] sq, int lo, int end, int floor) {
        int top = NEG;
        int left = h1[lo - 1];
        for (int j = lo; j < end; j++) {
            final int up = h1[j];
            final int i = Math.max(up - GAP_FIRST, ins[j] - GAP_NEXT);
            final int d = Math.max(left - GAP_FIRST, del1[j - 1] - GAP_NEXT);
            final int a = rq[shift + j];
            final int b = sq[j];
            final int pair = h2[j - 1] + (((a | b) >= 16) ? UNKNOWN : (a == b) ? MATCH : MISMATCH);
            final int x = Math.max(Math.max(pair, floor), Math.max(i, d));
            ins[j] = i;
            del[j] = d;
            h[j] = x;
            top = Math.max(top, x);
            left = up;
        }
        return top;
    }

    /**
     * The most that an alignment can gain from a place on.
     *
     * <p>Let a gap base cost 1.5 and a mismatch as much as two of them, which is not more than they do cost. Then
     * an alignment of i and j bases has 5 x - 1.5 (i + j) at most, where x is the longest common subsequence of these
     * bases, and for that 64 cells are computed at a time (Crochemore et al. 2001, Hyyro 2004). Sequences that
     * are not related gain about 0.3 a base by this, not 2.
     *
     * <p>An alignment may end before the last bases do. So where one sequence has ended, 3 matches are put in for
     * 10 bases of the other, and what is left there counts nothing. What is gained between two places is then at most
     * the difference of their numbers, and for the end the smallest number of all is taken.
     */
    static final class Gains {

        static final int AT_ONCE = 8;            // antidiagonals

        private static final int STEP = 8;       // the smallest number is looked for at every eighth place

        private final int n;
        private final int m;
        private final int drop;                  // > 0: the most that is gained; then there are no numbers
        private final int width;                 // words in a row

        // Row i is for the bases of the copy from i on. Bit x of it is set where the last x + 1 bases of the seed
        // have one more in common with them than the last x; before each word, how many that are.
        private final long[] more;
        private final int[] common;
        private final int least;                 // no number is smaller

        /** Only a limit of what is gained, which ends alignments that have lost as much: see {@link ScoreScan#cornerAbout}. */
        private Gains(int n, int m, int drop) {
            this.n = n;
            this.m = m;
            this.drop = drop;
            width = 0;
            more = null;
            common = null;
            least = 0;
        }

        /** {@code anyEnd}: the alignment may end anywhere; otherwise with the last bases of both. */
        Gains(byte[] copy, byte[] seed, boolean anyEnd) {
            n = copy.length;
            m = seed.length;
            drop = 0;
            width = (m >>> 6) + 1;
            more = new long[(n + 1) * width];
            common = new int[(n + 1) * width];
            final long[][] equal = equal(seed, width);
            if (anyEnd) {
                for (int x = 0; x < m; x++) {
                    more[n * width + (x >>> 6)] |= (long) (free(x + 1) - free(x)) << x;
                }
                for (int w = 0; w < width; w++) {
                    common[n * width + w] = free(64 * w);
                }
            }
            int smallest = anyEnd ? smallest(n) : 0;
            for (int i = n - 1; i >= 0; i--) {
                final long[] e = equal[Math.min(copy[i], 4)];
                final int row = i * width;
                int matches = anyEnd ? free(n - i) : 0;
                long carry = anyEnd ? matches - free(n - i - 1) : 0;
                for (int w = 0; w < width; w++) {
                    final long v = ~more[row + width + w];
                    final long u = v & e[w];
                    final long sum = v + u + carry;
                    carry = (u | v & ~sum) >>> 63;
                    final long bits = ~(sum | v ^ u);
                    more[row + w] = bits;
                    common[row + w] = matches;
                    matches += Long.bitCount(bits);
                }
                if (anyEnd && (n - i) % STEP == 0) {
                    smallest = Math.min(smallest, smallest(i));
                }
            }
            least = anyEnd ? smallest - 2 * 3 * (STEP - 1) : 0;     // from the place looked at 7 bases each, 3 a base
        }

        /** For each base, where the seed has it, from its end on. An unknown one may be equal to all. */
        private static long[][] equal(byte[] seed, int width) {
            final long[][] equal = new long[5][width];
            for (int x = 0; x < seed.length; x++) {
                final byte c = seed[seed.length - 1 - x];
                for (int b = 0; b < 4; b++) {
                    if (c == b || c > 3) {
                        equal[b][x >>> 6] |= 1L << x;
                    }
                }
            }
            Arrays.fill(equal[4], -1L);
            return equal;
        }

        /** The matches put in for {@code bases} when the other sequence has ended. */
        private static int free(int bases) {
            return (3 * bases + 9) / 10;
        }

        private int smallest(int i) {
            int r = Integer.MAX_VALUE;
            for (int w = 0; w < width; w++) {
                final int left = 64 * w;
                int number = 10 * common[i * width + w] - 3 * (n - i + left);
                long bits = more[i * width + w];
                for (int x = left; x <= m && x < left + 64; x += STEP) {
                    r = Math.min(r, number);
                    number += 10 * Long.bitCount(bits & (1 << STEP) - 1) - 3 * STEP;
                    bits >>>= STEP;
                }
            }
            return r;
        }

        /** The number of a place, in halves of the score. */
        private int number(int i, int j) {
            final int x = m - j;
            final int w = i * width + (x >>> 6);
            final int matches = common[w] + Long.bitCount(more[w] & (1L << x) - 1);
            return 10 * matches - 3 * (n - i + x);
        }

        /** The most that an alignment gains behind i bases of the copy and j of the seed. */
        int most(int i, int j) {
            if (drop > 0) {
                return Math.min(drop, MATCH * (n - i));
            }
            return Math.min(number(i, j) - least >> 1, MATCH * Math.min(n - i, m - j));
        }

        /**
         * Where on the {@code ahead} antidiagonals from k on an alignment that gains {@code score} may begin: the first
         * place in the seed, or m + 1. From one antidiagonal to the next a number grows by 3 at most, and by
         * 10 from one place of it to the next, so that not all have to be looked at.
         */
        int firstStart(int k, int score, int ahead) {
            final int shortest = (score + MATCH - 1) / MATCH;       // fewer bases cannot gain it
            final int enough = 2 * score + least - 3 * (ahead - 1);
            final int to = Math.min(k, m - shortest);
            int j = Math.max(0, k - (n - shortest));
            while (j <= to) {
                final int lacks = enough - number(k - j, j);
                if (lacks <= 0) {
                    return j;
                }
                j += (lacks + 9) / 10;
            }
            return m + 1;
        }

        /** The last such place on the next {@link #AT_ONCE} antidiagonals, or -1. */
        int lastStart(int k, int score, int first) {
            final int shortest = (score + MATCH - 1) / MATCH;
            final int enough = 2 * score + least - 3 * (AT_ONCE - 1);
            int j = Math.min(k, m - shortest);
            while (j >= first) {
                final int lacks = enough - number(k - j, j);
                if (lacks <= 0) {
                    return j + AT_ONCE - 1;
                }
                j -= (lacks + 9) / 10;
            }
            return -1;
        }

        /** An antidiagonal, k or some times {@link #AT_ONCE} more, before which no such alignment begins. */
        int nextStart(int k, int score) {
            int next = k;
            int ahead = AT_ONCE;
            while (next <= n + m) {
                if (firstStart(next, score, ahead) > m) {
                    next += ahead;
                    ahead *= 2;
                } else if (ahead > AT_ONCE) {
                    ahead /= 2;
                } else {
                    break;
                }
            }
            return next;
        }
    }

    /** The scores of the cells computed, by antidiagonals. */
    private static final class Cells {

        private static final int MAX_BLOCK = 1 << 18;

        private final int[] first;
        private final int[] last;
        private final int[][] scores;
        private final int[] place;               // cell j of antidiagonal k is scores[k][place[k] + j]
        private int count;
        private int[] block = new int[4096];
        private int size;

        Cells(int antidiagonals) {
            first = new int[antidiagonals + 1];
            last = new int[antidiagonals + 1];
            scores = new int[antidiagonals + 1][];
            place = new int[antidiagonals + 1];
        }

        void clear() {
            count = 0;
            size = 0;
        }

        void add(int[] h, int from, int to) {
            final int n = to - from + 1;
            if (size + n > block.length) {
                block = new int[Math.max(n, Math.min(2 * block.length, MAX_BLOCK))];
                size = 0;
            }
            System.arraycopy(h, from, block, size, n);
            first[count] = from;
            last[count] = to;
            scores[count] = block;
            place[count++] = size - from;
            size += n;
        }

        private int at(int i, int j) {
            final int k = i + j;
            return (j < first[k] || j > last[k]) ? NEG : scores[k][place[k] + j];
        }

        /**
         * The way to the last cell, found from the scores alone: a pair where that gives the score of a cell, otherwise
         * a gap in the seed rather than one in the copy, and a short one rather than a long one.
         */
        void trace(byte[] copy, byte[] seed, FamilyAligner.Ops out) {
            final int from = out.size();
            int i = copy.length;
            int j = seed.length;
            while (i > 0 || j > 0) {
                final int score = at(i, j);
                if (i > 0 && j > 0 && at(i - 1, j - 1) + FamilyAligner.pairScore(copy[i - 1], seed[j - 1]) == score) {
                    out.add(FamilyAligner.PAIR);
                    i--;
                    j--;
                    continue;
                }
                int gap = 1;
                while (gap <= i && at(i - gap, j) != NEG && at(i - gap, j) != score + GAP_OPEN + gap * GAP_NEXT) {
                    gap++;
                }
                final boolean insert = gap <= i && at(i - gap, j) != NEG;
                if (!insert) {
                    gap = 1;
                    while (at(i, j - gap) != score + GAP_OPEN + gap * GAP_NEXT) {
                        if (++gap > j) {
                            throw new IllegalStateException("no way to " + i + ", " + j);
                        }
                    }
                }
                for (int g = 0; g < gap; g++) {
                    out.add(insert ? FamilyAligner.INSERT : FamilyAligner.DELETE);
                }
                i -= insert ? gap : 0;
                j -= insert ? 0 : gap;
            }
            out.reverseFrom(from);
        }
    }
}
