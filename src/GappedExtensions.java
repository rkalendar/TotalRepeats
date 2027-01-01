import java.lang.invoke.MethodHandles;
import java.lang.invoke.VarHandle;
import java.nio.ByteOrder;
import java.util.Arrays;

/**
 * Alignments with gaps of the seeds that {@link FamilySearch} finds: from each seed to the right and to the
 * left, until the score falls DROP below the best. They are collected and then calculated many at a time.
 *
 * <p>The cells that count have scores within DROP of the best of their row, so each needs seven bits only,
 * and a long holds one cell of each of eight alignments; the eighth bits take the borrows. The loops over
 * such longs have no branches, and the compiler makes vector code of them. Each alignment has a lane. Its
 * cells lie in a band that moves along the diagonal by one base a row, and that is set right when the
 * cells come to an edge of it. A lane whose alignment has ended gets the next one. What does not fit the
 * band, and the last few alignments, are finished one cell after the other ({@link #one}), which is also
 * the definition of the result: both ways give the same scores and ends.
 *
 * <p>Most seeds that lie in an alignment made before are not extended, and those alignments are often
 * long. So a seed waits while one of the same entry not far before it is not calculated yet, and is left
 * out when it lies in its alignment, unless that will be forgotten by then: the search remembers the last
 * {@link FamilySearch#RECENT} ones. Whoever needs the seed after all asks for it with {@link #need}.
 */
final class GappedExtensions {

    private static final int GAP_FIRST = FamilySearch.GAP_FIRST;
    private static final int GAP_NEXT = FamilySearch.GAP_NEXT;
    private static final int DROP = FamilySearch.GAPPED_DROP;
    private static final int NEG = Integer.MIN_VALUE / 2;
    private static final int OUTSIDE = 5;            // the code of what is no part of an entry

    private static final int WORDS = 64;
    private static final int LANES = 8 * WORDS;
    private static final int BAND = 48;              // cells of a row
    private static final int MIDDLE = BAND / 2;      // the place of the seed's diagonal in the band
    private static final int SPARE = 8;              // places that are free after the band is set right
    private static final int RING = 64;              // at least BAND + 8, a power of 2
    private static final int TAIL = LANES / 4;       // so few are faster one by one
    private static final int FEW = 64;
    private static final int WAVES = 8;
    private static final int NEAR = 3000;
    /** The best score of the rows before, as it stands in a cell. A row adds 5 at most, and the limit as much, so none is below 1; 0 = not alive. */
    private static final int TOP = DROP + 6;

    private static final long ONE = 0x0101010101010101L;
    private static final long HIGH = 0x80 * ONE;
    private static final long LOW = 0x7F * ONE;
    private static final VarHandle LONG = MethodHandles.byteArrayViewVarHandle(long[].class, ByteOrder.LITTLE_ENDIAN);

    private final byte[] text;
    private final byte[] lib;
    private final int[] from;                        // where entry e of lib begins; it ends before from[e + 1] - 1

    // the seeds
    private int count;
    private final int[] seedText;
    private final int[] seedLib;
    private final int[] startText;                   // the first base to the right; to the left it goes on from the one before
    private final int[] startLib;
    private final int[] entry;
    private final boolean[] known;
    private final boolean[] wanted;
    private final int[] lastOf;                      // entry -> the last seed that is calculated
    private final int[] turn;                        // of such a seed: how many are before it

    // the results, of seed i to the right at 2 i and to the left at 2 i + 1
    private final int[] score;
    private final int[] textBases;
    private final int[] libBases;

    private Lanes lanes;

    // one alignment
    private int[] h = new int[1024];
    private int[] del = new int[1024];
    private byte[] ahead = new byte[1024];           // the bases of lib in the direction of the alignment, from 1

    /** @param capacity how many seeds can be collected */
    GappedExtensions(byte[] text, byte[] lib, int[] from, int capacity) {
        this.text = text;
        this.lib = lib;
        this.from = from;
        seedText = new int[capacity];
        seedLib = new int[capacity];
        startText = new int[capacity];
        startLib = new int[capacity];
        entry = new int[capacity];
        known = new boolean[capacity];
        wanted = new boolean[capacity];
        lastOf = new int[from.length];
        turn = new int[capacity];
        score = new int[2 * capacity];
        textBases = new int[2 * capacity];
        libBases = new int[2 * capacity];
    }

    /** A seed at p and q, in entry e, to be extended from {@code mid} bases behind it. Returns whether there is room for more. */
    boolean add(int p, int q, int mid, int e) {
        seedText[count] = p;
        seedLib[count] = q;
        startText[count] = p + mid;
        startLib[count] = q + mid;
        entry[count] = e;
        known[count++] = false;
        return count < seedText.length;
    }

    /** Whether seed i is extended. */
    boolean isKnown(int i) {
        return known[i];
    }

    int size() {
        return count;
    }

    void clear() {
        count = 0;
    }

    int seedText(int i) {
        return seedText[i];
    }

    int seedLib(int i) {
        return seedLib[i];
    }

    int entry(int i) {
        return entry[i];
    }

    int score(int i) {
        return score[2 * i] + score[2 * i + 1];
    }

    int textFrom(int i) {
        return startText[i] - textBases[2 * i + 1];
    }

    int textTo(int i) {
        return startText[i] + textBases[2 * i];
    }

    int libFrom(int i) {
        return startLib[i] - libBases[2 * i + 1];
    }

    int libTo(int i) {
        return startLib[i] + libBases[2 * i];
    }

    /** Makes sure that seed i is extended. */
    void need(int i) {
        if (!known[i]) {
            one(2 * i);
            one(2 * i + 1);
            known[i] = true;
        }
    }

    /** Extends the seeds that are likely to be needed, which must have been added in the order of their places in the text. */
    void calculate() {
        for (int wave = 0; wave < WAVES; wave++) {
            for (int i = 0; i < count; i++) {
                lastOf[entry[i]] = -1;
            }
            int n = 0;
            int turns = 0;
            for (int i = 0; i < count; i++) {
                wanted[i] = false;
                int j = lastOf[entry[i]];
                if (j >= 0 && turns - turn[j] >= FamilySearch.RECENT) {
                    j = -1;
                }
                if (!known[i]) {
                    if (j >= 0 && (known[j] ? isInside(i, j) : seedText[i] - seedText[j] <= NEAR)) {
                        continue;
                    }
                    wanted[i] = true;
                    n++;
                } else if (j >= 0 && known[j] && isInside(i, j)) {
                    continue;                  // it will be left out
                }
                lastOf[entry[i]] = i;
                turn[i] = turns++;
            }
            if (n < FEW) {
                return;
            }
            if (lanes == null) {
                lanes = new Lanes();
            }
            lanes.run();
            for (int i = 0; i < count; i++) {
                known[i] |= wanted[i];
            }
        }
    }

    private boolean isInside(int i, int j) {
        return seedText[i] >= textFrom(j) && seedText[i] < textTo(j) && seedLib[i] >= libFrom(j) && seedLib[i] < libTo(j);
    }

    // ── One way from a seed: t = 2 i to the right, 2 i + 1 to the left ──────────

    private static int direction(int t) {
        return 1 - 2 * (t & 1);
    }

    private int firstText(int t) {
        return startText[t >> 1] - (t & 1);
    }

    private int firstLib(int t) {
        return startLib[t >> 1] - (t & 1);
    }

    /** The bases of lib that there are. */
    private int width(int t) {
        final int q = startLib[t >> 1];
        final int e = entry[t >> 1];
        return (t & 1) == 0 ? from[e + 1] - 1 - q : q - from[e];
    }

    private void result(int t, int best, int ofText, int ofLib) {
        score[t] = best;
        textBases[t] = ofText;
        libBases[t] = ofLib;
    }

    private void room(int width) {
        if (h.length < width + 2) {
            h = new int[width + 1024];
            del = new int[width + 1024];
            ahead = new byte[width + 1024];
        }
    }

    private void one(int t) {
        final int width = width(t);
        room(width);
        h[0] = 0;
        del[0] = NEG;
        int hi = 1;
        while (hi <= width && -GAP_FIRST - (hi - 1) * GAP_NEXT >= -DROP) {
            h[hi] = -GAP_FIRST - (hi - 1) * GAP_NEXT;
            del[hi++] = NEG;
        }
        one(t, 1, 0, hi, 0, 0, 0);
    }

    /**
     * Goes on with row {@code i}, for base i of the text, where the cells lo to hi - 1 of the row
     * before are alive and the best score so far takes endText and endLib bases.
     */
    private void one(int t, int i, int lo, int hi, int best, int endText, int endLib) {
        final int p = firstText(t);
        final int q = firstLib(t);
        final int dir = direction(t);
        final int width = width(t);
        final int[] h = this.h;
        final int[] del = this.del;
        final byte[] ahead = this.ahead;
        int copied = Math.max(0, lo - 1);      // bases of lib that are in 'ahead'
        final int rows = (dir > 0) ? text.length - p : p + 1;
        for (; i <= rows && lo < hi; i++) {
            while (copied < hi) {
                copied++;
                ahead[copied] = lib[q + dir * (copied - 1)];         // at 'width' + 1 it is a barrier
            }
            final int[] s = FamilySearch.SCORE[text[p + dir * (i - 1)]];
            int limit = best - DROP;
            int diag = NEG;                    // the cell before 'lo' is not alive
            int ins = NEG;
            int j = lo;
            if (j == 0) {                      // no base of lib before the first cell
                final int v = Math.max(h[0] - GAP_FIRST, del[0] - GAP_NEXT);
                diag = h[0];
                del[0] = v;
                h[0] = (v < limit) ? NEG : v;
                ins = v - GAP_FIRST;
                j = 1;
            }
            final int before = best;
            final int start = j;
            for (; j < hi; j++) {              // without a branch, for none could be foreseen
                final int up = h[j];
                final int v = Math.max(up - GAP_FIRST, del[j] - GAP_NEXT);
                final int y = Math.max(v, diag + s[ahead[j] & 7]);
                final int x = Math.max(y, ins);
                diag = up;
                del[j] = v;
                h[j] = (x < limit) ? NEG : x;
                ins = Math.max(ins - GAP_NEXT, y - GAP_FIRST);       // where x is ins, going on is better than a new gap
                best = Math.max(best, x);
                limit = best - DROP;
            }
            if (best > before) {
                endText = i;
                endLib = start;
                while (h[endLib] != best) {
                    endLib++;
                }
            }
            for (; j <= width && Math.max(diag, ins) >= limit; j++) {      // beyond the last row
                if (copied < j) {
                    copied = j;
                    ahead[j] = lib[q + dir * (j - 1)];
                }
                final int x = Math.max(ins, diag + s[ahead[j] & 7]);
                diag = NEG;
                del[j] = NEG;
                h[j] = (x < limit) ? NEG : x;
                ins = Math.max(ins - GAP_NEXT, x - GAP_FIRST);
                if (x > best) {
                    best = x;
                    limit = x - DROP;
                    endText = i;
                    endLib = j;
                }
            }
            hi = j;
            while (hi > lo && h[hi - 1] == NEG) {
                hi--;
            }
            while (lo < hi && h[lo] == NEG) {
                lo++;
            }
        }
        result(t, best, endText, endLib);
    }

    // ── Many at a time ──────────────────────────────────────────────────────────

    /**
     * Lane l is byte l % 8 of word l / 8. Place k of its band in row i is the cell of base
     * i + k - middle[l] of lib, so the cell of a pair comes from the same place in the row before, that of
     * a gap in lib from the next one. The rows of all lanes go on together; a lane begins at a multiple of 8.
     */
    private final class Lanes {

        private final long[][] score = new long[BAND + 1][WORDS];      // the place behind the band is never alive
        private final long[][] gap = new long[BAND + 1][WORDS];        // the best score that ends with a base of the text alone
        private final long[][] libAt = new long[RING][WORDS];          // the bases of place k in row r: r + k
        private final long[][] libOpen = new long[RING][WORDS];        // 7F where there is one
        private final long[][] textAt = new long[8][WORDS];
        private final long[][] textOpen = new long[8][WORDS];
        private final long[] ins = new long[WORDS];
        private final long[] y = new long[WORDS];
        private final long[] x = new long[WORDS];
        private final long[] top = new long[WORDS];
        private final long[] place = new long[WORDS];                  // of the best cell
        private final long[] rise = new long[WORDS];                   // by how much the last row was better than those before
        private final long[] first = new long[WORDS];
        private final long[] next = new long[WORDS];
        private final long[] last = new long[WORDS];                   // the last place that is alive, 7F: none
        private final long[] now = new long[WORDS];
        private final long[] counts = new long[WORDS];

        private final int[] task = new int[LANES];                     // -1: none
        private final int[] begin = new int[LANES];
        private final int[] middle = new int[LANES];
        private final int[] best = new int[LANES];
        private final int[] bestText = new int[LANES];
        private final int[] bestLib = new int[LANES];
        private final int[] textNext = new int[LANES];
        private final int[] libNext = new int[LANES];

        private final long[] eight = new long[8];
        private final int[] cells = new int[BAND + DROP / GAP_NEXT];
        private final int[] gaps = new int[BAND + DROP / GAP_NEXT];

        Lanes() {
            Arrays.fill(task, -1);
        }

        /** Extends the seeds that are wanted. */
        void run() {
            int seeds = 0;                     // tasks that were looked at
            int live = 0;
            for (int r = 0; ; r += 8) {
                for (int l = 0; l < LANES; l++) {
                    if (task[l] >= 0 && at(last, l) == 0x7F) {
                        result(task[l], best[l], bestText[l], bestLib[l]);
                        task[l] = -1;
                        live--;
                    }
                    if (task[l] < 0) {
                        while (seeds < 2 * count && !wanted[seeds >> 1]) {
                            seeds += 2;
                        }
                        if (seeds < 2 * count) {
                            start(l, seeds++, r);
                            live++;
                        }
                    }
                }
                if (seeds == 2 * count && live <= TAIL) {
                    for (int l = 0; l < LANES; l++) {
                        if (task[l] >= 0) {
                            finish(l, r - 1);
                        }
                    }
                    return;
                }
                bases(r);
                for (int i = r; i < r + 8; i++) {
                    row(i);
                    if (!isAtEdge()) {
                        continue;
                    }
                    for (int l = 0; l < LANES; l++) {
                        if (task[l] >= 0 && (at(score[0], l) | at(score[BAND - 1], l)) != 0 && !center(l, i, r + 8)) {
                            finish(l, i);
                            live--;
                        }
                    }
                }
            }
        }

        private static int at(long[] words, int l) {
            return (int) (words[l >> 3] >>> 8 * (l & 7)) & 0x7F;
        }

        private static void set(long[] words, int l, int value) {
            final int shift = 8 * (l & 7);
            words[l >> 3] = words[l >> 3] & ~(0xFFL << shift) | (long) value << shift;
        }

        private void start(int l, int t, int r) {
            final int cells = Math.min(width(t), 1 + (DROP - GAP_FIRST) / GAP_NEXT);
            task[l] = t;
            begin[l] = r;
            middle[l] = MIDDLE;
            best[l] = 0;
            bestText[l] = 0;
            bestLib[l] = 0;
            for (int k = 0; k < BAND; k++) {
                final int j = k - MIDDLE;
                set(score[k], l, j < 0 || j > cells ? 0 : j == 0 ? TOP : TOP - GAP_FIRST - (j - 1) * GAP_NEXT);
                set(gap[k], l, 0);
            }
            set(rise, l, 0);
            set(last, l, MIDDLE + cells);
            textNext[l] = firstText(t);
            lib(l, r, r + BAND);
        }

        /** Gets the bases of lib for the places a to b - 1 of the ring; {@link #bases} goes on from there. */
        private void lib(int l, int a, int b) {
            final int q = firstLib(task[l]);
            final int dir = direction(task[l]);
            final int before = begin[l] + middle[l];
            for (int z = a; z < b; z++) {
                final int c = (z < before) ? 0 : code(lib, q + dir * (z - before));
                set(libAt[z & RING - 1], l, c);
                set(libOpen[z & RING - 1], l, c == OUTSIDE ? 0 : 0x7F);
            }
            libNext[l] = q + dir * (b - before);
        }

        private static int code(byte[] b, int i) {
            return (i < 0 || i >= b.length) ? OUTSIDE : b[i];
        }

        /** Eight bases from place i on. */
        private static long codes(byte[] b, int i, int dir) {
            if (dir > 0 && i >= 0 && i + 8 <= b.length) {
                return (long) LONG.get(b, i);
            }
            if (dir < 0 && i >= 7 && i < b.length) {
                return Long.reverseBytes((long) LONG.get(b, i - 7));
            }
            long z = 0;
            for (int k = 0; k < 8; k++) {
                z |= (long) code(b, i + dir * k) << 8 * k;
            }
            return z;
        }

        /** Gets the bases for eight rows. */
        private void bases(int r) {
            for (int w = 0; w < WORDS; w++) {
                eight(w, text, textNext);
                for (int i = 0; i < 8; i++) {
                    textAt[i][w] = eight[i];
                    textOpen[i][w] = open(eight[i]);
                }
                eight(w, lib, libNext);
                for (int i = 0; i < 8; i++) {
                    libAt[r + BAND + i & RING - 1][w] = eight[i];
                    libOpen[r + BAND + i & RING - 1][w] = open(eight[i]);
                }
            }
        }

        private void eight(int w, byte[] b, int[] places) {
            for (int i = 0; i < 8; i++) {
                final int l = 8 * w + i;
                eight[i] = 0;
                if (task[l] >= 0) {
                    final int dir = direction(task[l]);
                    eight[i] = codes(b, places[l], dir);
                    places[l] += 8 * dir;
                }
            }
            transpose(eight);
        }

        /** Byte i of word j changes places with byte j of word i. */
        private static void transpose(long[] a) {
            for (int i = 0; i < 4; i++) {
                final long z = (a[i] >>> 32 ^ a[i + 4]) & 0xFFFFFFFFL;
                a[i + 4] ^= z;
                a[i] ^= z << 32;
            }
            for (int i = 0; i < 8; i++) {
                if ((i & 2) == 0) {
                    final long z = (a[i] >>> 16 ^ a[i + 2]) & 0x0000FFFF0000FFFFL;
                    a[i + 2] ^= z;
                    a[i] ^= z << 16;
                }
            }
            for (int i = 0; i < 8; i += 2) {
                final long z = (a[i] >>> 8 ^ a[i + 1]) & 0x00FF00FF00FF00FFL;
                a[i + 1] ^= z;
                a[i] ^= z << 8;
            }
        }

        /** 7F for every code but OUTSIDE, the only one with its first and third bit set. */
        private static long open(long codes) {
            final long z = (codes & codes >>> 2 & ONE) ^ ONE;
            return (z << 7) - z;
        }

        private void row(int r) {
            for (int w = 0; w < WORDS; w++) {
                first[w] = rise[w] + GAP_FIRST * ONE;              // the scores of the row before are relative to the best before it
                next[w] = rise[w] + GAP_NEXT * ONE;
            }
            Arrays.fill(ins, 0);
            Arrays.fill(now, LOW);
            Arrays.fill(top, TOP * ONE);
            final long[] bases = textAt[r & 7];
            final long[] open = textOpen[r & 7];
            for (int k = 0; k < BAND; k++) {
                final int z = r + k & RING - 1;
                inText(gap[k], score[k + 1], gap[k + 1], first, next);
                counts(counts, score[k], ins, rise, top, last, k * ONE);
                pairs(y, score[k], counts, rise, bases, libAt[z]);
                open(y, ins, gap[k], libOpen[z], open);
                inLib(x, y, ins);
                best(top, place, x, k * ONE);
                alive(score[k], now, x, top, k * ONE);
            }
            for (int w = 0; w < WORDS; w++) {
                rise[w] = top[w] - TOP * ONE;
                last[w] = now[w];
                for (long z = rise[w]; z != 0; ) {
                    final int l = 8 * w + (Long.numberOfTrailingZeros(z) >> 3);
                    best[l] += at(rise, l);
                    bestText[l] = r - begin[l] + 1;
                    bestLib[l] = bestText[l] + at(place, l) - middle[l];
                    z &= ~(0xFFL << 8 * (l & 7));
                }
            }
        }

        private boolean isAtEdge() {
            final long[] a = score[0];
            final long[] b = score[BAND - 1];
            long z = 0;
            for (int w = 0; w < WORDS; w++) {
                z |= a[w] | b[w];
            }
            return z != 0;
        }

        /**
         * Reads the cells of a lane after row r, and with them those beyond the band: a gap that
         * reaches its last place goes on there. Returns their end, and leaves the first in {@code alive}.
         */
        private int cells(int l, int r) {
            int end = 0;
            alive = BAND;
            for (int k = 0; k < BAND; k++) {
                cells[k] = at(score[k], l);
                gaps[k] = at(gap[k], l);
                if (cells[k] != 0) {
                    alive = Math.min(alive, k);
                    end = k + 1;
                }
            }
            if (end == BAND) {
                final int limit = at(rise, l) + TOP - DROP;
                final int width = width(task[l]);
                final int base = r - begin[l] + 1 - middle[l];
                for (int v = at(ins, l); v >= limit && base + end <= width; v -= GAP_NEXT) {
                    cells[end] = v;
                    gaps[end++] = 0;
                }
            }
            return end;
        }

        private int alive;

        /** Moves the band of a lane after row r so that its cells are in the middle; false if they are too many. */
        private boolean center(int l, int r, int block) {
            final int end = cells(l, r);
            final int n = end - alive;
            if (n > BAND - SPARE) {
                return false;
            }
            final int by = alive - (BAND - n) / 2;
            for (int k = 0; k < BAND; k++) {
                final boolean in = k + by >= alive && k + by < end;
                set(score[k], l, in ? cells[k + by] : 0);
                set(gap[k], l, in ? gaps[k + by] : 0);
            }
            middle[l] -= by;
            set(last, l, end - 1 - by);
            lib(l, r + 1, block + BAND);
            return true;
        }

        /** Takes the alignment out of its lane after row r, and calculates the rest of it alone. */
        private void finish(int l, int r) {
            final int t = task[l];
            final int end = cells(l, r);
            final int row = r - begin[l] + 1;
            final int base = best[l] - at(rise, l) - TOP;
            final int j = row - middle[l];
            room(Math.max(width(t), j + end));
            for (int k = alive; k < end; k++) {
                h[j + k] = (cells[k] == 0) ? NEG : cells[k] + base;
                del[j + k] = (gaps[k] == 0) ? NEG : gaps[k] + base;
            }
            one(t, row + 1, j + alive, j + end, best[l], bestText[l], bestLib[l]);
            task[l] = -1;
            for (int k = 0; k < BAND; k++) {
                set(score[k], l, 0);
                set(gap[k], l, 0);
            }
            set(rise, l, 0);
            set(last, l, 0x7F);
        }

        // The steps of a cell, each in a loop of its own: in one they would not be vectorised. With the
        // eighth bit of a set, that bit of a - b tells whether a >= b, and m - (m >>> 7) makes 7F of it.

        /** Scores that end with a gap in lib: a new one or one that goes on; no less than 0. */
        private static void inText(long[] gap, long[] up, long[] upGap, long[] first, long[] next) {
            for (int w = 0; w < WORDS; w++) {
                final long a = (up[w] | HIGH) - first[w];
                final long am = a & HIGH;
                final long a7 = a & am - (am >>> 7);
                final long b = (upGap[w] | HIGH) - next[w];
                final long bm = b & HIGH;
                final long b7 = b & bm - (bm >>> 7);
                final long m = (a7 | HIGH) - b7 & HIGH;
                gap[w] = b7 ^ (a7 ^ b7) & m - (m >>> 7);
            }
        }

        /** 7F where a pair can follow: the cell is alive, and not the last one while it and the gap are both below the limit. */
        private static void counts(long[] counts, long[] score, long[] ins, long[] rise, long[] top, long[] last, long k) {
            for (int w = 0; w < WORDS; w++) {
                final long limit = top[w] - DROP * ONE;
                final long other = (last[w] ^ k) + LOW;
                final long gap = (ins[w] | HIGH) - limit;
                final long cell = (score[w] | HIGH) - limit - rise[w];
                final long m = (other | gap | cell) & score[w] + LOW & HIGH;
                counts[w] = m - (m >>> 7);
            }
        }

        /** Scores that end with a pair: 5 for equal bases, and 8 less for a transition or an unknown base, 12 for a transversion. */
        private static void pairs(long[] y, long[] score, long[] counts, long[] rise, long[] text, long[] lib) {
            for (int w = 0; w < WORDS; w++) {
                final long z = text[w] ^ lib[w];
                final long unknown = (text[w] | lib[w]) >>> 2;
                final long unlike = (z | z >>> 1 | unknown) & ONE;
                final long transversion = z & ~unknown & ONE;
                final long a = (score[w] + 5 * ONE | HIGH) - (unlike << 3) - (transversion << 2) - rise[w];
                final long m = a & HIGH;
                y[w] = a & m - (m >>> 7) & counts[w];
            }
        }

        /** The better one of a pair and a gap in lib; nothing where one of the sequences has ended. */
        private static void open(long[] y, long[] ins, long[] gap, long[] lib, long[] text) {
            for (int w = 0; w < WORDS; w++) {
                final long a = gap[w];
                final long b = y[w];
                final long m = (a | HIGH) - b & HIGH;
                final long open = lib[w] & text[w];
                y[w] = (b ^ (a ^ b) & m - (m >>> 7)) & open;
                ins[w] &= open;
            }
        }

        /** The score of the cell, with the gap in the text, and that gap for the next cell. */
        private static void inLib(long[] x, long[] y, long[] ins) {
            for (int w = 0; w < WORDS; w++) {
                final long a = y[w];
                final long b = ins[w];
                final long m = (a | HIGH) - b & HIGH;
                x[w] = b ^ (a ^ b) & m - (m >>> 7);
                final long c = (a | HIGH) - GAP_FIRST * ONE;
                final long cm = c & HIGH;
                final long c7 = c & cm - (cm >>> 7);
                final long d = (b | HIGH) - GAP_NEXT * ONE;
                final long dm = d & HIGH;
                final long d7 = d & dm - (dm >>> 7);
                final long n = (c7 | HIGH) - d7 & HIGH;
                ins[w] = d7 ^ (c7 ^ d7) & n - (n >>> 7);
            }
        }

        private static void best(long[] top, long[] place, long[] x, long k) {
            for (int w = 0; w < WORDS; w++) {
                final long a = top[w];
                final long b = x[w];
                final long m = (a | HIGH) - b & HIGH;
                final long old = m - (m >>> 7);
                top[w] = b ^ (a ^ b) & old;
                place[w] = k ^ (k ^ place[w]) & old;
            }
        }

        private static void alive(long[] score, long[] now, long[] x, long[] top, long k) {
            for (int w = 0; w < WORDS; w++) {
                final long m = (x[w] | HIGH) - (top[w] - DROP * ONE) & HIGH;
                final long alive = m - (m >>> 7);
                score[w] = x[w] & alive;
                now[w] ^= (now[w] ^ k) & alive;
            }
        }
    }
}
