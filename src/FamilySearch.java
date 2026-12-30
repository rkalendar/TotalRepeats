import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.stream.IntStream;

/**
 * The {@code -sensitive} step: looks for old copies of the families that the masker missed.
 *
 * <p>The masker needs exact k-mers in common between copies, and two old copies are each other's
 * farthest relatives. The consensus of a family ({@link RepeatDivergence}) is only half as far
 * from each of them, so the sequence is searched with the consensuses of all families, on both
 * strands: a hit of a spaced seed (11 of 18 bases, which bears mismatches better than 11 in a
 * row) is extended without gaps, and when that is promising, with gaps. An alignment counts when
 * chance would give less than {@link #MAX_EVALUE} as good ones in a sequence of this size.
 *
 * <p>The alignments then take what is free, the best ones first: a stretch of at least the
 * minimal block length becomes a block of the family, and one that touches a block of the family
 * extends it, so that pieces of one copy grow together. Blocks of other families and STRs stay
 * as they are; an unclustered block that is mostly covered joins the family.
 */
final class FamilySearch {

    /** Copies from which the consensus of a family is made. */
    private static final int CONSENSUS_COPIES = 100;

    // Scores in thirds of a bit, for copies about 25 % away with twice as many transitions as transversions
    private static final int MATCH = 5;
    private static final int TRANSITION = -3;
    private static final int TRANSVERSION = -7;
    private static final int UNKNOWN = -3;
    private static final int BARRIER = -10_000;    // between two consensuses
    private static final int GAP_FIRST = 17;
    private static final int GAP_NEXT = 4;
    private static final int[][] SCORE = scores();

    static final double MAX_EVALUE = 1e-3;
    private static final double KARLIN_K = 0.35;

    /** The places of a seed that must be equal. */
    private static final int[] SEED = {0, 1, 2, 4, 7, 9, 12, 13, 15, 16, 17};
    private static final int SPAN = 18;
    /** A seed is left out when it is more frequent in the consensuses than this, and than eight times the average. */
    private static final int MIN_FREQUENT = 100;
    private static final int DIAGONALS = 1 << 20;

    private static final int UNGAPPED_DROP = 35;
    private static final int UNGAPPED_SCORE = 85;
    private static final int GAPPED_DROP = 80;
    private static final int CHUNK = 1 << 19;
    /** Longer copies make a better consensus, so the search is repeated while it adds this share of the repeats. */
    private static final double WORTHWHILE = 0.05;
    private static final int MAX_ROUNDS = 3;
    /** Bound on the length of all consensuses, both strands. */
    private static final int MAX_LIBRARY = 1 << 30;
    private static final int NEG = Integer.MIN_VALUE / 2;

    private final SeqStore store;
    private final int minBlock;
    private final boolean parallel;

    // the consensuses one after another, each forward and reversed, with a barrier around each
    private byte[] lib;
    private int[] from;             // where entry e begins; it ends before from[e + 1] - 1
    private int[] family;           // row of entry e; the reverse complement is negative
    private int[] entryOf;          // entry of a place of lib, by blocks of 64
    private int[] first;            // seed -> its places in 'places'
    private int[] places;
    private int frequent;

    private int addedBlocks;
    private long addedBp;
    private long repeatBp;          // all blocks after the last round, without the STRs

    /** @param minBlock shortest new block */
    FamilySearch(SeqStore store, int minBlock, boolean parallel) {
        this.store = store;
        this.minBlock = minBlock;
        this.parallel = parallel;
    }

    /** Blocks that were not there before, and bases that belonged to no block. */
    int addedBlocks() {
        return addedBlocks;
    }

    long addedBp() {
        return addedBp;
    }

    /** An alignment: global place of the sequence, the end exclusive. */
    record Hit(long start, long end, int row, boolean minus, int score) {
    }

    /**
     * The rows of the annotation table with the copies found. The rows are those of the clusters:
     * STR, UCRP and the families, each start, signed length, start ... with the longest block first.
     */
    ArrayList<long[]> extend(List<long[]> rows) {
        ArrayList<long[]> now = new ArrayList<>(rows);
        long bp = 0;
        int blocks = 0;
        for (int round = 0; round < MAX_ROUNDS; round++) {
            now = assign(now, search(new RepeatDivergence(store, CONSENSUS_COPIES, parallel).consensuses(now), now));
            bp += addedBp;
            blocks += addedBlocks;
            if (addedBp < WORTHWHILE * repeatBp) {
                break;
            }
        }
        addedBp = bp;
        addedBlocks = blocks;
        return now;
    }

    // ── Library ─────────────────────────────────────────────────────────────────

    private static int[][] scores() {
        final int[][] s = new int[6][6];
        for (int a = 0; a < 6; a++) {
            for (int b = 0; b < 6; b++) {
                s[a][b] = (a == 5 || b == 5) ? BARRIER : (a == 4 || b == 4) ? UNKNOWN
                        : (a == b) ? MATCH : ((a ^ b) == 2) ? TRANSITION : TRANSVERSION;
            }
        }
        return s;
    }

    private void index(byte[][] consensus) {
        int entries = 0;
        long size = 1;
        for (byte[] c : consensus) {
            if (c != null && c.length >= SPAN && size + 2L * (c.length + 1) < MAX_LIBRARY) {
                entries += 2;
                size += 2L * (c.length + 1);
            }
        }
        lib = new byte[(int) size];
        from = new int[entries + 1];
        family = new int[entries];
        entryOf = new int[(lib.length >> 6) + 1];
        int at = 1;
        int e = 0;
        lib[0] = 5;
        for (int row = 0; row < consensus.length; row++) {
            final byte[] c = consensus[row];
            if (c == null || c.length < SPAN || at + 2L * (c.length + 1) >= MAX_LIBRARY) {
                continue;
            }
            for (byte[] x : new byte[][]{c, FamilyAligner.reverseComplement(c)}) {
                from[e] = at;
                family[e] = (x == c) ? row : -row;
                System.arraycopy(x, 0, lib, at, x.length);
                at += x.length;
                lib[at++] = 5;
                e++;
            }
        }
        from[e] = at;
        e = 0;
        for (int i = 0; i < entryOf.length; i++) {
            while (e + 1 < entries && from[e + 1] <= (i << 6)) {
                e++;
            }
            entryOf[i] = e;
        }

        first = new int[(1 << 2 * SEED.length) + 1];
        for (int p = 0; p + SPAN <= lib.length; p++) {
            final int s = seed(lib, p);
            if (s >= 0) {
                first[s + 1]++;
            }
        }
        for (int s = 0; s + 1 < first.length; s++) {
            first[s + 1] += first[s];
        }
        places = new int[first[first.length - 1]];
        frequent = (int) Math.max(MIN_FREQUENT, 8L * places.length / (first.length - 1));
        final int[] next = Arrays.copyOf(first, first.length - 1);
        for (int p = 0; p + SPAN <= lib.length; p++) {
            final int s = seed(lib, p);
            if (s >= 0) {
                places[next[s]++] = p;
            }
        }
    }

    private static int seed(byte[] b, int p) {
        int s = 0;
        for (int o : SEED) {
            final int c = b[p + o];
            if (c > 3) {
                return -1;
            }
            s = s << 2 | c;
        }
        return s;
    }

    private int entry(int place) {
        int e = entryOf[place >> 6];
        while (e + 1 < family.length && from[e + 1] <= place) {
            e++;
        }
        return e;
    }

    // ── Search ──────────────────────────────────────────────────────────────────

    /** Significant alignments of the consensuses to the sequence; only those that reach free bases are looked for. */
    List<Hit> search(byte[][] consensus, List<long[]> rows) {
        index(consensus);
        final List<Hit> all = new ArrayList<>();
        if (family.length == 0) {
            return all;
        }
        for (int s = 0; s < store.segmentCount(); s++) {
            final byte[] text = FamilyAligner.encode(store.segment(s));
            final boolean[] taken = taken(rows, s, text.length);
            final double lambda = lambda(text);
            final double[] pairs = pairs(text);
            final int chunks = (text.length + CHUNK - 1) / CHUNK;
            final List<List<Hit>> found = new ArrayList<>();
            for (int c = 0; c < chunks; c++) {
                found.add(null);
            }
            final long base = store.segmentStart(s);
            final IntStream of = IntStream.range(0, chunks);
            (parallel ? of.parallel() : of).forEach(c -> {
                final List<Hit> h = new Extender(text, taken, lambda, pairs, base).run(c * CHUNK, Math.min(text.length, (c + 1) * CHUNK));
                synchronized (found) {
                    found.set(c, h);
                }
            });
            found.forEach(all::addAll);
        }
        return all;
    }

    private boolean[] taken(List<long[]> rows, int segment, int length) {
        final boolean[] t = new boolean[length];
        final long base = store.segmentStart(segment);
        for (int r = 0; r < rows.size(); r++) {
            if (r == 1) {
                continue;                            // unclustered blocks may still join a family
            }
            final long[] z = rows.get(r);
            for (int j = 0; j + 1 < z.length; j += 2) {
                if (z[j] >= base && z[j] < base + length) {
                    Arrays.fill(t, (int) (z[j] - base), (int) Math.min(length, z[j] - base + Math.abs(z[j + 1])), true);
                }
            }
        }
        return t;
    }

    /** Chance reaches a score of S about exp(-lambda S) times as often as 0, for the bases of the sequence and the consensuses. */
    private double lambda(byte[] text) {
        final double[] f = frequencies(text);
        final double[] g = frequencies(lib);
        double lo = 0.01;
        double hi = 1.0;
        for (int it = 0; it < 50; it++) {
            final double x = (lo + hi) / 2;
            double sum = 0;
            for (int a = 0; a < 4; a++) {
                for (int b = 0; b < 4; b++) {
                    sum += f[a] * g[b] * Math.exp(x * SCORE[a][b]);
                }
            }
            if (sum > 1) {
                hi = x;
            } else {
                lo = x;
            }
        }
        return lo;
    }

    /** Shares of the pairs of neighbouring bases; one that does not occur counts as one. */
    private static double[] pairs(byte[] text) {
        final long[] n = new long[16];
        Arrays.fill(n, 1);
        long all = 16;
        for (int i = 1; i < text.length; i++) {
            if ((text[i - 1] | text[i]) < 4) {
                n[text[i - 1] << 2 | text[i]]++;
                all++;
            }
        }
        final double[] f = new double[16];
        for (int i = 0; i < 16; i++) {
            f[i] = (double) n[i] / all;
        }
        return f;
    }

    private static double[] frequencies(byte[] b) {
        final long[] n = new long[6];
        for (byte x : b) {
            n[x]++;
        }
        final double all = Math.max(1, n[0] + n[1] + n[2] + n[3]);
        return new double[]{n[0] / all, n[1] / all, n[2] / all, n[3] / all};
    }

    /** The search of one stretch of the sequence. */
    private final class Extender {

        private final byte[] text;
        private final boolean[] taken;
        private final int minScore;
        private final double lambda;
        private final double[] pairs;
        private final long base;
        private final List<Hit> hits = new ArrayList<>();
        private final long[] done;         // by diagonal: which it is, and up to where it was extended
        private int[] h = new int[1024];
        private int[] del = new int[1024];
        private int endText;
        private int endLib;

        // the last alignments, each {text from, text to, lib from, lib to}
        private final int[][] recent = new int[256][];
        private int recentAt;

        Extender(byte[] text, boolean[] taken, double lambda, double[] pairs, long base) {
            this.text = text;
            this.taken = taken;
            this.lambda = lambda;
            this.pairs = pairs;
            this.minScore = (int) Math.ceil(Math.log(KARLIN_K * store.length() * lib.length / MAX_EVALUE) / lambda);
            this.base = base;
            this.done = new long[Math.min(DIAGONALS, Integer.highestOneBit(lib.length) << 1)];
        }

        List<Hit> run(int begin, int end) {
            final int mask = done.length - 1;
            for (int p = begin; p < Math.min(end, text.length - SPAN + 1); p++) {
                if (taken[p + SPAN / 2]) {
                    continue;
                }
                final int s = seed(text, p);
                if (s < 0) {
                    continue;
                }
                final int to = first[s + 1];
                if (to - first[s] > frequent) {
                    continue;
                }
                for (int i = first[s]; i < to; i++) {
                    final int q = places[i];
                    final int d = (p - q) & mask;
                    if ((int) (done[d] >> 32) == p - q && (int) done[d] > p) {
                        continue;
                    }
                    extend(p, q, d);
                }
            }
            return hits;
        }

        private void extend(int p, int q, int d) {
            // without gaps: right from the seed, then left of it
            int score = 0;
            int best = 0;
            int bestAt = 0;
            for (int i = 0; p + i < text.length; i++) {
                score += SCORE[text[p + i]][lib[q + i]];
                if (score > best) {
                    best = score;
                    bestAt = i + 1;
                } else if (score < best - UNGAPPED_DROP) {
                    break;
                }
            }
            int left = best;
            score = best;
            for (int i = 1; p - i >= 0; i++) {
                score += SCORE[text[p - i]][lib[q - i]];
                if (score > left) {
                    left = score;
                } else if (score < left - UNGAPPED_DROP) {
                    break;
                }
            }
            done[d] = (long) (p - q) << 32 | (p + Math.max(bestAt, 1));
            if (left < UNGAPPED_SCORE) {
                return;
            }
            for (int[] r : recent) {
                if (r != null && p >= r[0] && p < r[1] && q >= r[2] && q < r[3]) {
                    return;
                }
            }
            final int e = entry(q);
            final int lo = from[e];
            final int hi = from[e + 1] - 1;
            final int mid = Math.min(SPAN / 2, bestAt);
            final int right = gapped(p + mid, q + mid, hi - q - mid, 1);
            final int t1 = p + mid + endText;
            final int l1 = q + mid + endLib;
            final int total = right + gapped(p + mid - 1, q + mid - 1, q + mid - lo, -1);
            final int t0 = p + mid - endText;
            final int l0 = q + mid - endLib;
            recent[recentAt++ & 255] = new int[]{t0, t1, l0, l1};
            if (total >= minScore && total - simplicity(t0, t1) >= minScore) {
                hits.add(new Hit(base + t0, base + t1, Math.abs(family[e]), family[e] < 0, total));
            }
        }

        /**
         * What of a score is owed to the text being simple, such as GGTGGTGGT: unrelated sequences of
         * that kind are alike. It is the information, in units of the score, by which the pairs of
         * neighbouring bases differ from those of the whole sequence, less what a text of this
         * length would show by chance.
         */
        private double simplicity(int t0, int t1) {
            final int[] n = new int[16];
            int all = 0;
            for (int i = t0 + 1; i < t1; i++) {
                if ((text[i - 1] | text[i]) < 4) {
                    n[text[i - 1] << 2 | text[i]]++;
                    all++;
                }
            }
            double nats = 0;
            for (int i = 0; i < 16; i++) {
                if (n[i] > 0) {
                    nats += n[i] * Math.log(n[i] / (all * pairs[i]));
                }
            }
            return Math.max(0, nats - 7.5) / lambda;          // (16 - 1) / 2 are expected
        }

        /**
         * Extends an alignment from text[p] and lib[q] in the direction {@code dir}, over at most
         * {@code width} bases of lib, until the score falls GAPPED_DROP below the best. Returns the
         * best score and leaves the numbers of bases it takes in endText and endLib.
         */
        private int gapped(int p, int q, int width, int dir) {
            if (h.length < width + 2) {
                h = new int[width + 1024];
                del = new int[width + 1024];
            }
            endText = 0;
            endLib = 0;
            int best = 0;
            h[0] = 0;
            del[0] = NEG;
            int lo = 0;
            int hi = 1;                            // cells lo .. hi - 1 are alive
            while (hi <= width && -GAP_FIRST - (hi - 1) * GAP_NEXT >= -GAPPED_DROP) {
                h[hi] = -GAP_FIRST - (hi - 1) * GAP_NEXT;
                del[hi++] = NEG;
            }
            final int rows = (dir > 0) ? text.length - p : p + 1;
            for (int i = 1; i <= rows && lo < hi; i++) {
                final int[] s = SCORE[text[p + dir * (i - 1)]];
                int diag = NEG;
                int ins = NEG;
                int left = NEG;
                int newLo = -1;
                int newHi = lo;
                int j = lo;
                for (; j <= width; j++) {
                    final boolean alive = j < hi;
                    if (!alive && Math.max(diag, Math.max(left - GAP_FIRST, ins - GAP_NEXT)) < best - GAPPED_DROP) {
                        break;
                    }
                    final int up = alive ? h[j] : NEG;
                    final int v = alive ? Math.max(up - GAP_FIRST, del[j] - GAP_NEXT) : NEG;
                    ins = Math.max(left - GAP_FIRST, ins - GAP_NEXT);
                    int x = (diag > NEG && j > 0) ? diag + s[lib[q + dir * (j - 1)]] : NEG;
                    x = Math.max(x, Math.max(v, ins));
                    diag = up;
                    if (x < best - GAPPED_DROP) {
                        x = NEG;
                    } else {
                        if (newLo < 0) {
                            newLo = j;
                        }
                        newHi = j + 1;
                        if (x > best) {
                            best = x;
                            endText = i;
                            endLib = j;
                        }
                    }
                    h[j] = x;
                    del[j] = v;
                    left = x;
                }
                if (newLo < 0) {
                    break;
                }
                lo = newLo;
                hi = newHi;
            }
            return best;
        }
    }

    // ── Blocks ──────────────────────────────────────────────────────────────────

    private static final class Block {

        long start;
        long end;
        final int row;
        final boolean minus;

        Block(long start, long end, int row, boolean minus) {
            this.start = start;
            this.end = end;
            this.row = row;
            this.minus = minus;
        }
    }

    ArrayList<long[]> assign(List<long[]> rows, List<Hit> hits) {
        final TreeMap<Long, Block> blocks = new TreeMap<>();
        long before = 0;
        int count = 0;
        for (int r = 0; r < rows.size(); r++) {
            final long[] z = rows.get(r);
            for (int j = 0; j + 1 < z.length; j += 2) {
                blocks.put(z[j], new Block(z[j], z[j] + Math.abs(z[j + 1]), r, z[j + 1] < 0));
                before += (r > 0) ? Math.abs(z[j + 1]) : 0;
                count += (r > 0) ? 1 : 0;
            }
        }
        final List<Hit> order = new ArrayList<>(hits);
        order.sort(Comparator.comparingInt((Hit x) -> -x.score()).thenComparingLong(Hit::start)
                .thenComparingInt(Hit::row).thenComparing(Hit::minus).thenComparingLong(Hit::end));
        for (Hit x : order) {
            take(blocks, x);
        }

        final List<List<Block>> of = new ArrayList<>();
        for (int r = 0; r < rows.size(); r++) {
            of.add(new ArrayList<>());
        }
        long after = 0;
        int now = 0;
        for (Block b : blocks.values()) {
            of.get(b.row).add(b);
            after += (b.row > 0) ? b.end - b.start : 0;
            now += (b.row > 0) ? 1 : 0;
        }
        addedBp = after - before;
        repeatBp = after;
        addedBlocks = now - count;

        final ArrayList<long[]> result = new ArrayList<>();
        for (int r = 0; r < rows.size(); r++) {
            result.add(r < 1 ? rows.get(r) : row(of.get(r)));
        }
        return result;
    }

    /** The blocks with the longest first, their strands relative to it. */
    private static long[] row(List<Block> blocks) {
        blocks.sort(Comparator.comparingLong((Block b) -> b.start - b.end).thenComparingLong(b -> b.start));
        final long[] z = new long[2 * blocks.size()];
        for (int i = 0; i < blocks.size(); i++) {
            final Block b = blocks.get(i);
            z[2 * i] = b.start;
            z[2 * i + 1] = (b.minus == blocks.get(0).minus) ? b.end - b.start : b.start - b.end;
        }
        return z;
    }

    /** Gives the free bases under an alignment to its family. */
    private void take(TreeMap<Long, Block> blocks, Hit x) {
        final int segment = store.segmentOf(x.start());                   // no block goes on in the next record
        final long begin = store.segmentStart(segment);
        final long finish = begin + store.segment(segment).length();
        final Map.Entry<Long, Block> before = blocks.floorEntry(x.start());
        final long key = (before != null && before.getKey() >= begin && before.getValue().end >= x.start()) ? before.getKey() : x.start();
        final List<Block> under = new ArrayList<>(blocks.subMap(key, true, x.end(), x.end() < finish).values());

        Block own = null;              // the block of this family that ends at 'at'
        boolean fresh = false;         // it is new, and must reach the minimal length
        long at = x.start();
        for (Block b : under) {
            final long covered = Math.min(b.end, x.end()) - Math.max(b.start, x.start());
            final boolean joins = b.row == 1 && 2 * covered >= b.end - b.start;
            final boolean same = b.row == x.row() && b.minus == x.minus();
            if (b.start > at || (own != null && b.start == at)) {
                if (b.start > at && own == null) {
                    own = new Block(at, b.start, x.row(), x.minus());
                    fresh = true;
                } else if (own != null) {
                    own.end = b.start;
                }
            }
            if (same || joins) {
                blocks.remove(b.start);
                if (own != null && own.end == b.start) {
                    if (!fresh) {
                        blocks.remove(own.start);
                    }
                    b.start = own.start;
                }
                own = same ? b : new Block(b.start, b.end, x.row(), x.minus());
                blocks.put(own.start, own);
                fresh = false;
            } else {
                keep(blocks, own, fresh);
                own = null;
                fresh = false;
            }
            at = Math.max(at, b.end);
        }
        if (at < x.end()) {
            if (own == null) {
                own = new Block(at, x.end(), x.row(), x.minus());
                fresh = true;
            } else {
                own.end = x.end();
            }
        }
        keep(blocks, own, fresh);
    }

    private void keep(TreeMap<Long, Block> blocks, Block own, boolean fresh) {
        if (own != null && fresh && own.end - own.start >= minBlock) {
            blocks.put(own.start, own);
        }
    }
}
