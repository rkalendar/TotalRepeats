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
 *
 * <p>The elements of a library, if there is one, are looked for in the same way and at the same
 * time. An element belongs to the family whose consensus it covers at least by half, the one it is
 * most like; without such a family it makes one of its own as soon as a copy is found.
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
    private static final int[] FOUR = fours();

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
    /** From this far below the best, four pairs cannot fall below UNGAPPED_DROP. */
    private static final int SAFE_FOR_FOUR = -UNGAPPED_DROP - 4 * TRANSVERSION;
    private static final int GAPPED_DROP = 80;
    private static final int CHUNK = 1 << 19;
    private static final int BATCH = 128;
    private static final int MAX_AT_ONCE = 4;      // seeds extended together, per place of a batch
    /** Longer copies make a better consensus, so the search is repeated while it adds this share of the repeats. */
    private static final double WORTHWHILE = 0.05;
    private static final int MAX_ROUNDS = 3;
    /** Bound on the length of all consensuses, both strands. */
    private static final int MAX_LIBRARY = 1 << 30;
    private static final int NEG = Integer.MIN_VALUE / 2;

    /** Share of a consensus that an element of the library must cover to belong to the family. */
    private static final double SAME_ELEMENT = 0.5;
    /** Unknown bases between two consensuses in one text: more than an alignment can cross. */
    private static final int BETWEEN = 1 + GAPPED_DROP / -UNKNOWN;
    private static final int FIRST_FAMILY = 2;

    private final SeqStore store;
    private final int minBlock;
    private final boolean parallel;

    // the consensuses one after another, each forward and reversed, with a barrier around each
    private byte[] lib;
    private long[] libBases;        // the same, see pack and unknown
    private long[] libUnknown;
    private int[] from;             // where entry e begins; it ends before from[e + 1] - 1
    private int[] family;           // row of entry e
    private boolean[] reversed;     // whether it is the reverse complement
    private int[] entryOf;          // entry of a place of lib, by blocks of 64
    private int[] first;            // seed -> its places in 'places'
    private int[] places;
    private int frequent;

    private int addedBlocks;
    private long addedBp;
    private long repeatBp;          // all blocks after the last round, without the STRs
    private boolean[] turned;       // rows whose strands the last round has reversed
    private int[] names;            // by ClusterID: number of the library element, 0 = none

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

    /** The library elements of the families after {@link #extend}, by ClusterID; counted from 1, 0 = none. */
    int[] names() {
        return names;
    }

    /** A sequence to be looked for, and the row of its family, in the direction of the family. */
    record Entry(int row, byte[] bases) {
    }

    /** An alignment: global place of the sequence, the end exclusive. */
    record Hit(long start, long end, int row, boolean minus, int score) {
    }

    /**
     * The rows of the annotation table with the copies found. The rows are those of the clusters:
     * STR, UCRP and the families, each start, signed length, start ... with the longest block first.
     */
    ArrayList<long[]> extend(List<long[]> rows) {
        return extend(rows, new byte[0][], null);
    }

    /**
     * The same with the elements of a library, whose new families follow the others.
     *
     * @param library the elements, A C G T as 0 to 3 and unknown bases as 4
     * @param known   the elements after which families are named already, as {@link #names}; or null
     */
    ArrayList<long[]> extend(List<long[]> rows, byte[][] library, int[] known) {
        ArrayList<long[]> now = new ArrayList<>(rows);
        final RepeatDivergence divergence = new RepeatDivergence(store, CONSENSUS_COPIES, parallel);
        byte[][] consensus = divergence.consensuses(now);
        final List<Entry> elements = elements(now, consensus, library, known);
        long bp = 0;
        int blocks = 0;
        for (int round = 0; round < MAX_ROUNDS; round++) {
            final ArrayList<long[]> before = now;
            now = assign(now, search(consensus, elements, now));
            elements.replaceAll(e -> turned[e.row()] ? new Entry(e.row(), FamilyAligner.reverseComplement(e.bases())) : e);
            bp += addedBp;
            blocks += addedBlocks;
            if (addedBp < WORTHWHILE * repeatBp || round + 1 == MAX_ROUNDS) {
                break;
            }
            consensus = consensuses(divergence, now, before, consensus);
        }
        addedBp = bp;
        addedBlocks = blocks;
        for (int r = now.size() - 1; r >= Math.max(FIRST_FAMILY, rows.size()); r--) {
            if (now.get(r).length == 0) {               // no copy of this element
                now.remove(r);
                System.arraycopy(names, r + 2, names, r + 1, names.length - r - 2);
                names = Arrays.copyOf(names, names.length - 1);
            }
        }
        return now;
    }

    /** The consensuses of {@code now}; those of rows that are as they were are taken from {@code known}. */
    private static byte[][] consensuses(RepeatDivergence divergence, List<long[]> now, List<long[]> before, byte[][] known) {
        final List<long[]> changed = new ArrayList<>(now);
        for (int r = 0; r < known.length; r++) {
            if (Arrays.equals(now.get(r), before.get(r))) {
                changed.set(r, new long[0]);
            }
        }
        final byte[][] made = divergence.consensuses(changed);
        for (int r = 0; r < known.length; r++) {
            if (made[r] == null && changed.get(r).length == 0) {
                made[r] = known[r];
            }
        }
        return made;
    }

    /**
     * Finds the families of the library elements, and adds an empty row for each other element. A family is
     * named after the element most like its consensus. That is also what its new copies are like, so it
     * replaces the name by which the family was known.
     */
    private List<Entry> elements(ArrayList<long[]> rows, byte[][] consensus, byte[][] library, int[] known) {
        final int[][] match = match(consensus, library);        // {row, score, reversed} of each element
        while (library.length > 0 && rows.size() < FIRST_FAMILY) {
            rows.add(new long[0]);
        }
        final int families = rows.size();
        final int[] best = new int[families];
        final List<Entry> elements = new ArrayList<>();
        final int[] of = new int[families + library.length + 1];
        if (known != null) {
            System.arraycopy(known, 0, of, 0, Math.min(known.length, families + 1));
        }
        for (int e = 0; e < library.length; e++) {
            final byte[] bases = library[e];
            if (bases.length < SPAN) {
                continue;
            }
            if (match[e] == null) {
                rows.add(new long[0]);
                of[rows.size()] = e + 1;
                elements.add(new Entry(rows.size() - 1, bases));
                continue;
            }
            final int row = match[e][0];
            elements.add(new Entry(row, match[e][2] == 1 ? FamilyAligner.reverseComplement(bases) : bases));
            if (match[e][1] > best[row]) {
                best[row] = match[e][1];
                of[row + 1] = e + 1;
            }
        }
        names = Arrays.copyOf(of, rows.size() + 1);
        return elements;
    }

    /** For each element the row of its family, the score and whether they lie in opposite directions; null without a family. */
    private int[][] match(byte[][] consensus, byte[][] library) {
        final int[][] match = new int[library.length][];
        final List<Entry> entries = new ArrayList<>();
        for (int e = 0; e < library.length; e++) {
            entries.add(new Entry(e, library[e]));
        }
        final StringBuilder text = new StringBuilder();
        final TreeMap<Long, Integer> rowAt = new TreeMap<>();
        for (int row = 0; row < consensus.length; row++) {
            if (consensus[row] != null && text.length() + (long) consensus[row].length < MAX_LIBRARY) {
                rowAt.put((long) text.length(), row);
                for (byte b : consensus[row]) {
                    text.append("acgtn".charAt(b));
                }
                text.append("n".repeat(BETWEEN));
            }
        }
        if (library.length == 0 || rowAt.isEmpty()) {
            return match;
        }

        final FamilySearch inFamilies = new FamilySearch(new SeqStore(new String[]{text.toString()}), minBlock, parallel);
        final List<Hit> hits = new ArrayList<>(inFamilies.search(new byte[0][], entries, List.of()));
        hits.sort(Comparator.comparingInt(Hit::row).thenComparingLong(Hit::start).thenComparingLong(Hit::end));
        for (int i = 0; i < hits.size(); ) {
            final int e = hits.get(i).row();
            final Map.Entry<Long, Integer> at = rowAt.floorEntry(hits.get(i).start());
            final long next = at.getKey() + consensus[at.getValue()].length;
            long covered = 0;
            long upTo = at.getKey();
            Hit top = hits.get(i);
            for (; i < hits.size() && hits.get(i).row() == e && hits.get(i).start() < next; i++) {
                final Hit h = hits.get(i);
                covered += Math.max(0, h.end() - Math.max(h.start(), upTo));
                upTo = Math.max(upTo, h.end());
                top = (h.score() > top.score()) ? h : top;
            }
            if (covered >= SAME_ELEMENT * consensus[at.getValue()].length && (match[e] == null || top.score() > match[e][1])) {
                match[e] = new int[]{at.getValue(), top.score(), top.minus() ? 1 : 0};
            }
        }
        return match;
    }

    // ── Library ─────────────────────────────────────────────────────────────────

    /**
     * What four pairs do to a score, by the differences of their bases, two bits each, the first
     * pair lowest: the sum, the best partial sum and after how many pairs it is first reached,
     * as sum << 16 | best << 8 | pairs.
     */
    private static int[] fours() {
        final int[] f = new int[256];
        for (int x = 0; x < 256; x++) {
            int sum = 0;
            int best = 0;
            int pairs = 0;
            for (int i = 0; i < 4; i++) {
                sum += SCORE[0][x >> 2 * i & 3];
                if (sum > best) {
                    best = sum;
                    pairs = i + 1;
                }
            }
            f[x] = sum << 16 | best << 8 | pairs;
        }
        return f;
    }

    /** The bases with two bits each, 32 in a word, the first lowest. */
    private static long[] pack(byte[] b) {
        final long[] w = new long[(b.length >> 5) + 2];
        for (int i = 0; i < b.length; i++) {
            w[i >> 5] |= (long) (b[i] & 3) << 2 * (i & 31);
        }
        return w;
    }

    /** A bit for every 32 places of which one holds no base; so few bits stay in the cache. */
    private static long[] unknown(byte[] b) {
        final long[] w = new long[(b.length >> 11) + 2];
        for (int i = 0; i < b.length; i++) {
            if (b[i] > 3) {
                w[i >> 11] |= 1L << (i >> 5);
            }
        }
        return w;
    }

    /** The 32 bases from {@code p} on. */
    private static long word(long[] packed, int p) {
        final int i = p >> 5;
        final int s = 2 * (p & 31);
        return packed[i] >>> s | packed[i + 1] << 1 << 63 - s;
    }

    /** Whether one of the 32 places from {@code p} on may hold no base. */
    private static boolean anyUnknown(long[] bits, int p) {
        final int a = p >> 5;
        final int b = (p + 31) >> 5;
        return ((bits[a >> 6] >>> a | bits[b >> 6] >>> b) & 1) != 0;
    }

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

    private void index(List<Entry> wanted) {
        int entries = 0;
        long size = 1;
        for (Entry c : wanted) {
            if (size + 2L * (c.bases().length + 1) < MAX_LIBRARY) {
                entries += 2;
                size += 2L * (c.bases().length + 1);
            }
        }
        lib = new byte[(int) size];
        from = new int[entries + 1];
        family = new int[entries];
        reversed = new boolean[entries];
        entryOf = new int[(lib.length >> 6) + 1];
        int at = 1;
        int e = 0;
        lib[0] = 5;
        for (Entry w : wanted) {
            final byte[] c = w.bases();
            if (at + 2L * (c.length + 1) >= MAX_LIBRARY) {
                continue;
            }
            for (byte[] x : new byte[][]{c, FamilyAligner.reverseComplement(c)}) {
                from[e] = at;
                family[e] = w.row();
                reversed[e] = x != c;
                System.arraycopy(x, 0, lib, at, x.length);
                at += x.length;
                lib[at++] = 5;
                e++;
            }
        }
        from[e] = at;
        libBases = pack(lib);
        libUnknown = unknown(lib);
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

    /** The bases at the places of a seed, the first lowest; -1 if one is unknown. */
    private static int seed(byte[] b, int p) {
        int s = 0;
        for (int k = 0; k < SEED.length; k++) {
            final int c = b[p + SEED[k]];
            if (c > 3) {
                return -1;
            }
            s |= c << 2 * k;
        }
        return s;
    }

    /** The same from the packed bases: runs of neighbouring places move together. */
    private static int seed(long w) {
        return (int) (w & 0x3F | w >> 2 & 0xC0 | w >> 6 & 0x300 | w >> 8 & 0xC00 | w >> 12 & 0xF000 | w >> 14 & 0x3F0000);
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
        return search(consensus, List.of(), rows);
    }

    private List<Hit> search(byte[][] consensus, List<Entry> elements, List<long[]> rows) {
        final List<Entry> wanted = new ArrayList<>();
        for (int row = 0; row < consensus.length; row++) {
            wanted.add(new Entry(row, consensus[row]));
        }
        wanted.addAll(elements);
        wanted.removeIf(e -> e.bases() == null || e.bases().length < SPAN);
        index(wanted);
        final List<Hit> all = new ArrayList<>();
        if (family.length == 0) {
            return all;
        }
        for (int s = 0; s < store.segmentCount(); s++) {
            final byte[] text = FamilyAligner.encode(store.segment(s));
            final long[] bases = pack(text);
            final long[] unknown = unknown(text);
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
                final List<Hit> h = new Extender(text, bases, unknown, taken, lambda, pairs, base).run(c * CHUNK, Math.min(text.length, (c + 1) * CHUNK));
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
        private final long[] bases;
        private final long[] unknown;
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
        private long fetched;              // only so that the reading ahead is not left out

        Extender(byte[] text, long[] bases, long[] unknown, boolean[] taken, double lambda, double[] pairs, long base) {
            this.text = text;
            this.bases = bases;
            this.unknown = unknown;
            this.taken = taken;
            this.lambda = lambda;
            this.pairs = pairs;
            this.minScore = (int) Math.ceil(Math.log(KARLIN_K * store.length() * lib.length / MAX_EVALUE) / lambda);
            this.base = base;
            this.done = new long[Math.min(DIAGONALS, Integer.highestOneBit(lib.length) << 1)];
        }

        /**
         * Looks up the seeds of {@link #BATCH} places at a time, step by step: each step reads places
         * of memory that are far apart but do not depend on each other, so the processor fetches
         * them together. The seeds are then extended in their order.
         */
        List<Hit> run(int begin, int end) {
            final int mask = done.length - 1;
            final int[] at = new int[BATCH];
            final int[] seeds = new int[BATCH];
            final int[] firsts = new int[BATCH];
            final int[] counts = new int[BATCH];
            final int[] ps = new int[BATCH * MAX_AT_ONCE];
            final int[] qs = new int[BATCH * MAX_AT_ONCE];
            final int last = Math.min(end, text.length - SPAN + 1);
            for (int p = begin; p < last; ) {
                int n = 0;
                for (; p < last && n < BATCH; p++) {
                    if (!taken[p + SPAN / 2]) {
                        final int s = anyUnknown(unknown, p) ? seed(text, p) : seed(word(bases, p));
                        at[n] = p;
                        seeds[n] = s;
                        n += (s < 0) ? 0 : 1;
                    }
                }
                for (int i = 0; i < n; i++) {
                    firsts[i] = first[seeds[i]];
                    counts[i] = first[seeds[i] + 1] - firsts[i];
                }
                int m = 0;
                for (int i = 0; i < n; i++) {
                    if (counts[i] > frequent) {
                        continue;
                    }
                    if (m + counts[i] > ps.length) {
                        extend(ps, qs, m, mask);
                        m = 0;
                    }
                    if (counts[i] > ps.length) {
                        for (int k = 0; k < counts[i]; k++) {
                            extend(at[i], places[firsts[i] + k], mask);
                        }
                        continue;
                    }
                    for (int k = 0; k < counts[i]; k++) {
                        ps[m] = at[i];
                        qs[m++] = places[firsts[i] + k];
                    }
                }
                extend(ps, qs, m, mask);
            }
            return hits;
        }

        private void extend(int[] ps, int[] qs, int m, int mask) {
            long x = 0;
            for (int i = 0; i < m; i++) {
                x ^= done[ps[i] - qs[i] & mask] ^ libBases[qs[i] >> 5];
            }
            fetched = x;
            for (int i = 0; i < m; i++) {
                extend(ps[i], qs[i], mask);
            }
        }

        /**
         * Extends without gaps to the right until the score falls UNGAPPED_DROP below the best, which
         * is returned with the number of its pairs in the lower half. Four pairs are taken at once
         * where the score cannot fall so far among them.
         */
        private long right(int p, int q) {
            int score = 0;
            int best = 0;
            int bestAt = 0;
            int i = 0;
            while (p + i + 32 <= text.length && q + i + 32 <= lib.length
                    && !anyUnknown(unknown, p + i) && !anyUnknown(libUnknown, q + i)) {
                long x = word(bases, p + i) ^ word(libBases, q + i);
                for (final int to = i + 32; i < to; i += 4, x >>>= 8) {
                    if (score - best < SAFE_FOR_FOUR) {
                        for (int k = 0; k < 4; k++) {
                            score += SCORE[0][(int) (x >> 2 * k) & 3];
                            if (score > best) {
                                best = score;
                                bestAt = i + k + 1;
                            } else if (score < best - UNGAPPED_DROP) {
                                return (long) best << 32 | bestAt;
                            }
                        }
                        continue;
                    }
                    final int f = FOUR[(int) x & 255];
                    final int high = score + (f >> 8 & 255);
                    if (high > best) {
                        best = high;
                        bestAt = i + (f & 255);
                    }
                    score += f >> 16;
                }
            }
            for (; p + i < text.length; i++) {
                score += SCORE[text[p + i]][lib[q + i]];
                if (score > best) {
                    best = score;
                    bestAt = i + 1;
                } else if (score < best - UNGAPPED_DROP) {
                    break;
                }
            }
            return (long) best << 32 | bestAt;
        }

        /** The same to the left of p and q, from the score {@code best} on. */
        private int left(int p, int q, int best) {
            int score = best;
            int i = 0;
            while (p - i >= 32 && q - i >= 32 && !anyUnknown(unknown, p - i - 32) && !anyUnknown(libUnknown, q - i - 32)) {
                long x = Long.reverse(word(bases, p - i - 32) ^ word(libBases, q - i - 32));
                x = x >>> 1 & 0x5555555555555555L | (x & 0x5555555555555555L) << 1;       // the pairs backwards
                for (final int to = i + 32; i < to; i += 4, x >>>= 8) {
                    if (score - best < SAFE_FOR_FOUR) {
                        for (int k = 0; k < 4; k++) {
                            score += SCORE[0][(int) (x >> 2 * k) & 3];
                            if (score > best) {
                                best = score;
                            } else if (score < best - UNGAPPED_DROP) {
                                return best;
                            }
                        }
                        continue;
                    }
                    final int f = FOUR[(int) x & 255];
                    best = Math.max(best, score + (f >> 8 & 255));
                    score += f >> 16;
                }
            }
            for (i++; p - i >= 0; i++) {
                score += SCORE[text[p - i]][lib[q - i]];
                if (score > best) {
                    best = score;
                } else if (score < best - UNGAPPED_DROP) {
                    break;
                }
            }
            return best;
        }

        private void extend(int p, int q, int mask) {
            final int d = p - q & mask;
            if ((int) (done[d] >> 32) == p - q && (int) done[d] > p) {
                return;
            }

            // without gaps: right from the seed, then left of it
            final long side = right(p, q);
            final int bestAt = (int) side;
            final int left = left(p, q, (int) (side >> 32));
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
                hits.add(new Hit(base + t0, base + t1, family[e], reversed[e], total));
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
            final int[] h = this.h;
            final int[] del = this.del;
            final byte[] lib = FamilySearch.this.lib;
            for (int i = 1; i <= rows && lo < hi; i++) {
                final int[] s = SCORE[text[p + dir * (i - 1)]];
                int limit = best - GAPPED_DROP;
                int diag = NEG;                    // the cell before 'lo' is not alive
                int ins = NEG;
                int l = q + dir * (lo - 1);
                int j = lo;
                if (j == 0) {                      // no base of lib before the first cell
                    final int v = Math.max(h[0] - GAP_FIRST, del[0] - GAP_NEXT);
                    diag = h[0];
                    del[0] = v;
                    h[0] = (v < limit) ? NEG : v;
                    ins = v - GAP_FIRST;
                    j = 1;
                    l += dir;
                }
                for (; j < hi; j++, l += dir) {
                    final int up = h[j];
                    final int v = Math.max(up - GAP_FIRST, del[j] - GAP_NEXT);
                    final int x = Math.max(Math.max(v, ins), diag + s[lib[l]]);
                    diag = up;
                    del[j] = v;
                    h[j] = (x < limit) ? NEG : x;
                    ins = Math.max(ins - GAP_NEXT, x - GAP_FIRST);       // of no use when x is below the limit
                    if (x > best) {
                        best = x;
                        limit = x - GAPPED_DROP;
                        endText = i;
                        endLib = j;
                    }
                }
                for (; j <= width && Math.max(diag, ins) >= limit; j++, l += dir) {      // beyond the last row
                    final int x = Math.max(ins, diag + s[lib[l]]);
                    diag = NEG;
                    del[j] = NEG;
                    h[j] = (x < limit) ? NEG : x;
                    ins = Math.max(ins - GAP_NEXT, x - GAP_FIRST);
                    if (x > best) {
                        best = x;
                        limit = x - GAPPED_DROP;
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
        turned = new boolean[rows.size()];
        for (int r = 0; r < rows.size(); r++) {
            result.add(r < 1 ? rows.get(r) : row(of.get(r)));
            turned[r] = r > 0 && !of.get(r).isEmpty() && of.get(r).get(0).minus;     // sorted by now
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
