import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.function.IntConsumer;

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
    static final int GAP_FIRST = 17;
    static final int GAP_NEXT = 4;
    static final int[][] SCORE = scores();
    /** Pairs that are scored at once, and what they do to a score, see {@link #runs}. */
    private static final int RUN = 6;
    private static final int[] RUNS = runs();

    static final double MAX_EVALUE = 1e-3;
    private static final double KARLIN_K = 0.35;

    /** The places of a seed that must be equal. */
    private static final int[] SEED = {0, 1, 2, 4, 7, 9, 12, 13, 15, 16, 17};
    private static final int SPAN = 18;
    /** A seed is left out when it is more frequent in the consensuses than this, and than eight times the average. */
    private static final int MIN_FREQUENT = 100;
    private static final int DIAGONALS = 1 << 20;
    private static final int SLOTS = 1 << 14;
    private static final int RANGE_BITS = 6;
    private static final int RANGES = 1 << RANGE_BITS;        // of seeds, for the threads that make the index
    private static final int RANGE_SHIFT = 2 * SEED.length - RANGE_BITS;
    private static final int BLOCK = 1 << 18;      // places of the library that are sorted together
    private static final int BLOCKS = 16;          // blocks at a time

    static final int UNGAPPED_DROP = 35;
    private static final int UNGAPPED_SCORE = 85;
    static final int GAPPED_DROP = 80;
    private static final int CHUNK = 1 << 19;
    static final int RECENT = 256;                 // alignments in which a seed is not extended again
    private static final int GAPPED = 4096;        // seeds that are extended with gaps together
    private static final int BATCH = 128;
    private static final int MAX_AT_ONCE = 4;      // seeds extended together, per place of a batch
    private static final int DENSE = 256;          // so many seeds are faster extended side by side
    /** Longer copies make a better consensus, so the search is repeated while it adds this share of the repeats. */
    private static final double WORTHWHILE = 0.05;
    private static final int MAX_ROUNDS = 3;
    /** Bound on the length of all consensuses, both strands. */
    private static final int MAX_LIBRARY = 1 << 30;

    /** Share of a consensus that an element of the library must cover to belong to the family. */
    private static final double SAME_ELEMENT = 0.5;
    /** Unknown bases between two consensuses in one text: more than an alignment can cross. */
    private static final int BETWEEN = 1 + GAPPED_DROP / -UNKNOWN;
    private static final int FIRST_FAMILY = 2;

    private final SeqStore store;
    private final int minBlock;
    private final boolean parallel;

    // the consensuses one after another, each forward and reversed, with a barrier around each
    byte[] lib;
    private long[] libBases;        // the same, see pack and unknown
    private long[] libUnknown;
    private long[] libGaps;
    private int[] from;             // where entry e begins; it ends before from[e + 1] - 1
    private int[] family;           // row of entry e
    private boolean[] reversed;     // whether it is the reverse complement
    private int[] entryOf;          // entry of a place of lib, by blocks of 64
    int[] first;            // seed -> its places in 'places'
    int[] places;

    // for the tests
    int dense = DENSE;
    List<String> collected;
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
     * What {@link #RUN} pairs do to a score, by the differences of their bases, two bits each, the
     * first pair lowest. From the lowest bits: after how many pairs the best partial sum is first
     * reached (4), that sum (6), how far below 0 the partial sums fall (6), whether one falls more
     * than UNGAPPED_DROP below an earlier one (1), and the sum of all (the rest, with its sign).
     */
    private static int[] runs() {
        final int[] f = new int[1 << 2 * RUN];
        for (int x = 0; x < f.length; x++) {
            int sum = 0;
            int best = 0;
            int pairs = 0;
            int low = 0;
            int drop = 0;
            for (int i = 0; i < RUN; i++) {
                sum += SCORE[0][x >> 2 * i & 3];
                low = Math.max(low, -sum);
                drop = Math.max(drop, best - sum);
                if (sum > best) {
                    best = sum;
                    pairs = i + 1;
                }
            }
            f[x] = sum << 17 | (drop > UNGAPPED_DROP ? 1 << 16 : 0) | low << 10 | best << 4 | pairs;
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

    /** A bit for every place without a base. */
    private static long[] gaps(byte[] b) {
        final long[] w = new long[(b.length >> 6) + 2];
        for (int i = 0; i < b.length; i++) {
            if (b[i] > 3) {
                w[i >> 6] |= 1L << i;
            }
        }
        return w;
    }

    /** The bits of the 32 places from {@code p} on. */
    private static int gaps(long[] bits, int p) {
        final int i = p >> 6;
        return (int) (bits[i] >>> p | bits[i + 1] << 1 << ~p);
    }

    private static int[][] scores() {
        final int[][] s = new int[6][8];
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
        forEach(3, i -> {
            switch (i) {
                case 0 -> libBases = pack(lib);
                case 1 -> libUnknown = unknown(lib);
                default -> libGaps = gaps(lib);
            }
        });
        e = 0;
        for (int i = 0; i < entryOf.length; i++) {
            while (e + 1 < entries && from[e + 1] <= (i << 6)) {
                e++;
            }
            entryOf[i] = e;
        }

        first = new int[(1 << 2 * SEED.length) + 1];
        places = null;
        seeds(null);
        for (int s = 0; s + 1 < first.length; s++) {
            first[s + 1] += first[s];
        }
        places = new int[first[first.length - 1]];
        frequent = (int) Math.max(MIN_FREQUENT, 8L * places.length / (first.length - 1));
        seeds(first.clone());
    }

    /**
     * Counts the seeds of the library in {@code first}, or puts their places where {@code next} says.
     * The threads first sort the seeds of some blocks by ranges; then each takes the ranges one by one,
     * so none touches what is another's, and the places of a seed stay in their order.
     */
    private void seeds(int[] next) {
        final int all = Math.max(0, lib.length - SPAN + 1);
        final int blocks = (all + BLOCK - 1) / BLOCK;
        final long[][] sorted = new long[Math.min(blocks, BLOCKS)][Math.min(all, BLOCK)];       // seed << 32 | place
        final int[][] ends = new int[sorted.length][];
        for (int b = 0; b < blocks; b += BLOCKS) {
            final int begin = b;
            final int n = Math.min(BLOCKS, blocks - b);
            forEach(n, i -> ends[i] = sort((begin + i) * BLOCK, (int) Math.min(all, (begin + i + 1L) * BLOCK), sorted[i]));
            forEach(RANGES, r -> {
                for (int i = 0; i < n; i++) {
                    final long[] z = sorted[i];
                    for (int j = (r == 0) ? 0 : ends[i][r - 1]; j < ends[i][r]; j++) {
                        final int s = (int) (z[j] >> 32);
                        if (next == null) {
                            first[s + 1]++;
                        } else {
                            places[next[s]++] = (int) z[j];
                        }
                    }
                }
            });
        }
    }

    /** Sorts the seeds of the places a to b - 1 by ranges, each in the order of the places. Returns the ends of the ranges. */
    private int[] sort(int a, int b, long[] sorted) {
        final int[] s = new int[b - a];
        final int[] n = new int[RANGES + 1];
        for (int p = a; p < b; p++) {
            s[p - a] = seed(p);
            n[(s[p - a] >> RANGE_SHIFT) + 1]++;                // the unknown ones are counted at 0
        }
        n[0] = 0;
        for (int r = 1; r < RANGES; r++) {
            n[r] += n[r - 1];
        }
        for (int p = a; p < b; p++) {
            if (s[p - a] >= 0) {
                sorted[n[s[p - a] >> RANGE_SHIFT]++] = (long) s[p - a] << 32 | p;
            }
        }
        return n;
    }

    private void forEach(int n, IntConsumer step) {
        if (parallel) {
            SequencesClustering.forEachInTurn(n, step);
        } else {
            for (int i = 0; i < n; i++) {
                step.accept(i);
            }
        }
    }

    /** The seed at a place of the library; -1 if one of its bases is unknown. */
    private int seed(int p) {
        return anyUnknown(libUnknown, p) ? seed(lib, p) : seed(word(libBases, p));
    }

    /** The bases at the places of a seed, the first lowest; -1 if one is unknown. */
    static int seed(byte[] b, int p) {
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
        if (family.length == 0 || store.segmentCount() == 0) {
            return all;
        }
        final Segment[] segments = segments(rows);
        final int chunks = segments[segments.length - 1].firstChunk + segments[segments.length - 1].chunks;
        final int[] segmentOf = new int[chunks];
        for (int s = 0; s < segments.length; s++) {
            Arrays.fill(segmentOf, segments[s].firstChunk, segments[s].firstChunk + segments[s].chunks, s);
        }
        final List<List<Hit>> found = new ArrayList<>(Collections.nCopies(chunks, null));
        final double[] libFrequencies = frequencies(lib);
        forEach(chunks, c -> {                        // one queue for all sequences: no thread waits at the end of each
            final Segment s = segments[segmentOf[c]];
            final List<Hit> h = new Extender(s.read(libFrequencies)).run(c - s.firstChunk);
            s.release();
            synchronized (found) {
                found.set(c, h);
            }
        });
        found.forEach(all::addAll);
        return all;
    }

    /** The sequences of the store with the blocks that lie in each. */
    private Segment[] segments(List<long[]> rows) {
        final int n = store.segmentCount();
        final int[] count = new int[n];
        for (int r = 0; r < rows.size(); r++) {
            for (int j = 0; r != 1 && j + 1 < rows.get(r).length; j += 2) {      // unclustered blocks may still join a family
                count[store.segmentOf(rows.get(r)[j])]++;
            }
        }
        final Segment[] segments = new Segment[n];
        int chunk = 0;
        for (int s = 0; s < n; s++) {
            segments[s] = new Segment(s, chunk, new long[2 * count[s]]);
            chunk += segments[s].chunks;
        }
        for (int r = 0; r < rows.size(); r++) {
            final long[] z = rows.get(r);
            for (int j = 0; r != 1 && j + 1 < z.length; j += 2) {
                final int s = store.segmentOf(z[j]);
                final int k = 2 * --count[s];
                segments[s].blocks[k] = z[j];
                segments[s].blocks[k + 1] = Math.abs(z[j + 1]);
            }
        }
        return segments;
    }

    /** One sequence. What the search needs of it is made for the first of its chunks and dropped after the last. */
    private final class Segment {

        final int number;
        final int length;
        final long base;
        final int firstChunk;
        final int chunks;
        final long[] blocks;             // start, length, start ...
        private int left;                // chunks that are not finished

        byte[] text;
        long[] bases;
        long[] unknown;
        long[] gaps;
        long[] taken;                    // a bit for each base that belongs to a block
        double lambda;
        double[] pairs;

        Segment(int number, int firstChunk, long[] blocks) {
            this.number = number;
            this.length = store.segment(number).length();
            this.base = store.segmentStart(number);
            this.firstChunk = firstChunk;
            this.chunks = (int) (((long) length + CHUNK - 1) / CHUNK);
            this.blocks = blocks;
            this.left = chunks;
        }

        synchronized Segment read(double[] libFrequencies) {
            if (text == null) {
                final byte[] t = FamilyAligner.encode(store.segment(number));
                bases = pack(t);
                unknown = unknown(t);
                gaps = gaps(t);
                taken = new long[(length >> 6) + 1];
                for (int i = 0; i < blocks.length; i += 2) {
                    fill(taken, (int) (blocks[i] - base), (int) Math.min(length, blocks[i] - base + blocks[i + 1]));
                }
                lambda = lambda(frequencies(t), libFrequencies);
                pairs = pairs(t);
                text = t;
            }
            return this;
        }

        synchronized void release() {
            if (--left == 0) {
                text = null;
                bases = null;
                unknown = null;
                gaps = null;
                taken = null;
            }
        }
    }

    /** Sets the bits from {@code a} to {@code b}, the end exclusive. */
    private static void fill(long[] bits, int a, int b) {
        for (int i = a; i < b; ) {
            final int to = Math.min(b, (i | 63) + 1);
            bits[i >> 6] |= -1L >>> 64 - (to - i) << i;
            i = to;
        }
    }

    /** Chance reaches a score of S about exp(-lambda S) times as often as 0, for the bases of the sequence and the consensuses. */
    private static double lambda(double[] f, double[] g) {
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
        private final long[] gaps;
        private final long[] taken;
        private final int minScore;
        private final double lambda;
        private final double[] pairs;
        private final long base;
        private final List<Hit> hits = new ArrayList<>();
        private final Diagonals done;
        private UngappedExtensions ungapped;
        private GappedExtensions gapped;

        // the last alignments, each {text from, text to, lib from, lib to}
        private final int[] recent = new int[4 * RECENT];
        private int recentAt;
        private final boolean[] alone = new boolean[BATCH * MAX_AT_ONCE];
        private long fetched;              // only so that the reading ahead is not left out

        Extender(Segment s) {
            this.text = s.text;
            this.bases = s.bases;
            this.unknown = s.unknown;
            this.gaps = s.gaps;
            this.taken = s.taken;
            this.lambda = s.lambda;
            this.pairs = s.pairs;
            this.minScore = (int) Math.ceil(Math.log(KARLIN_K * store.length() * lib.length / MAX_EVALUE) / lambda);
            this.base = s.base;
            this.done = new Diagonals(Math.min(DIAGONALS, Integer.highestOneBit(lib.length) << 1));
        }

        /**
         * Looks up the seeds of {@link #BATCH} places at a time, step by step: each step reads places
         * of memory that are far apart but do not depend on each other, so the processor fetches
         * them together. The seeds are then extended in their order,
         * those worth it also with gaps, see {@link #gapped}.
         */
        List<Hit> run(int chunk) {
            final int begin = chunk * CHUNK;
            final int[] at = new int[BATCH];
            final int[] seeds = new int[BATCH];
            final int[] firsts = new int[BATCH];
            final int[] counts = new int[BATCH];
            final int[] ps = new int[BATCH * MAX_AT_ONCE];
            final int[] qs = new int[BATCH * MAX_AT_ONCE];
            final int last = (int) Math.min((long) begin + CHUNK, text.length - SPAN + 1);
            for (int p = begin; p < last; ) {
                int n = 0;
                for (; p < last && n < BATCH; p++) {
                    if ((taken[p + SPAN / 2 >> 6] >>> p + SPAN / 2 & 1) == 0) {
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
                        extend(ps, qs, m);
                        m = 0;
                    }
                    if (counts[i] > ps.length) {
                        for (int k = 0; k < counts[i]; k++) {
                            extend(at[i], places[firsts[i] + k]);
                        }
                        continue;
                    }
                    for (int k = 0; k < counts[i]; k++) {
                        ps[m] = at[i];
                        qs[m++] = places[firsts[i] + k];
                    }
                }
                extend(ps, qs, m);
            }
            gapped();
            return hits;
        }

        private void extend(int[] ps, int[] qs, int m) {
            long x = 0;
            for (int i = 0; i < m; i++) {
                x ^= libBases[qs[i] >> 5];
            }
            fetched = x;
            if (m >= dense) {
                sideBySide(ps, qs, m);
                return;
            }
            for (int i = 0; i < m; i++) {
                extend(ps[i], qs[i]);
            }
        }

        /** The same as {@link #extend(int, int)} for one seed after the other. */
        private void sideBySide(int[] ps, int[] qs, int m) {
            if (ungapped == null) {
                ungapped = new UngappedExtensions(ps.length);
            }
            final boolean[] alone = this.alone;
            for (int i = 0; i < m; i++) {
                final int p = ps[i];
                final int q = qs[i];
                alone[i] = p < 32 || q < 32 || p + 32 > text.length || q + 32 > lib.length
                        || anyUnknown(unknown, p) || anyUnknown(unknown, p - 32)
                        || anyUnknown(libUnknown, q) || anyUnknown(libUnknown, q - 32);
                if (alone[i]) {
                    ungapped.set(i, 0, 0);
                } else {
                    ungapped.set(i, word(bases, p) ^ word(libBases, q), word(bases, p - 32) ^ word(libBases, q - 32));
                }
            }
            ungapped.calculate(m);
            for (int i = 0; i < m; i++) {
                final int p = ps[i];
                final int q = qs[i];
                if (alone[i]) {
                    extend(p, q);
                    continue;
                }
                if (done.covers(p - q, p)) {
                    continue;
                }
                int best = ungapped.best(i);
                int bestAt = ungapped.bestAt(i);
                if (ungapped.isOpenRight(i)) {
                    final long side = right(p, q, UngappedExtensions.RIGHT, ungapped.score(i), best, bestAt);
                    best = (int) (side >> 32);
                    bestAt = (int) side;
                }
                done.set(p - q, p + Math.max(bestAt, 1), p);
                final int total = best + ungapped.gain(i);
                if (total >= UNGAPPED_SCORE || ungapped.isOpenLeft(i) && left(p, q, best) >= UNGAPPED_SCORE) {
                    collect(p, q, bestAt);
                }
            }
        }

        /**
         * Extends without gaps to the right until the score falls UNGAPPED_DROP below the best, which
         * is returned with the number of its pairs in the lower half.
         */
        private long right(int p, int q) {
            return right(p, q, 0, 0, 0, 0);
        }

        /** Goes on after i pairs with this score, where the best one so far is reached after bestAt pairs. */
        private long right(int p, int q, int i, int score, int best, int bestAt) {
            for (int n = 32; n == 32 && p + i + 32 <= text.length && q + i + 32 <= lib.length; ) {
                if (anyUnknown(unknown, p + i) || anyUnknown(libUnknown, q + i)) {
                    n = Integer.numberOfTrailingZeros(gaps(gaps, p + i) | gaps(libGaps, q + i));
                }
                long x = word(bases, p + i) ^ word(libBases, q + i);
                for (final int to = i + n - RUN; i <= to; i += RUN, x >>>= 2 * RUN) {
                    final int f = RUNS[(int) x & RUNS.length - 1];
                    final int high = score + (f >> 4 & 63);
                    if ((f & 1 << 16) != 0 || score - (f >> 10 & 63) < best - UNGAPPED_DROP) {       // it ends here
                        for (int k = 0; high > best; k++) {
                            score += SCORE[0][(int) (x >> 2 * k) & 3];
                            if (score > best) {
                                best = score;
                                bestAt = i + k + 1;
                            } else if (score < best - UNGAPPED_DROP) {
                                break;
                            }
                        }
                        return (long) best << 32 | bestAt;
                    }
                    if (high > best) {
                        best = high;
                        bestAt = i + (f & 15);
                    }
                    score += f >> 17;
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
            for (int n = 32; n == 32 && p - i >= 32 && q - i >= 32; ) {
                if (anyUnknown(unknown, p - i - 32) || anyUnknown(libUnknown, q - i - 32)) {
                    n = Integer.numberOfLeadingZeros(gaps(gaps, p - i - 32) | gaps(libGaps, q - i - 32));
                }
                long x = Long.reverse(word(bases, p - i - 32) ^ word(libBases, q - i - 32));
                x = x >>> 1 & 0x5555555555555555L | (x & 0x5555555555555555L) << 1;       // the pairs backwards
                for (final int to = i + n - RUN; i <= to; i += RUN, x >>>= 2 * RUN) {
                    final int f = RUNS[(int) x & RUNS.length - 1];
                    final int high = score + (f >> 4 & 63);
                    if ((f & 1 << 16) != 0 || score - (f >> 10 & 63) < best - UNGAPPED_DROP) {
                        for (int k = 0; high > best; k++) {
                            score += SCORE[0][(int) (x >> 2 * k) & 3];
                            if (score > best) {
                                best = score;
                            } else if (score < best - UNGAPPED_DROP) {
                                break;
                            }
                        }
                        return best;
                    }
                    best = Math.max(best, high);
                    score += f >> 17;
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

        private void extend(int p, int q) {
            if (done.covers(p - q, p)) {
                return;
            }

            // without gaps: right from the seed, then left of it
            final long side = right(p, q);
            final int bestAt = (int) side;
            final int left = left(p, q, (int) (side >> 32));
            done.set(p - q, p + Math.max(bestAt, 1), p);
            if (left >= UNGAPPED_SCORE) {
                collect(p, q, bestAt);
            }
        }

        /** Takes a seed that is worth an extension with gaps; to the right it is extended by bestAt pairs. */
        private void collect(int p, int q, int bestAt) {
            if (collected != null) {
                collected.add((base + p) + " " + q + " " + bestAt);
            }
            if (gapped == null) {
                gapped = new GappedExtensions(text, lib, from, GAPPED);
            }
            if (!gapped.add(p, q, Math.min(SPAN / 2, bestAt), entry(q))) {
                gapped();
            }
        }

        /** Extends with gaps the seeds that are collected, and takes them in their order: one that lies in a recent alignment is left out. */
        private void gapped() {
            if (gapped == null) {
                return;
            }
            gapped.calculate();
            for (int i = 0; i < gapped.size(); i++) {
                if (isRecent(gapped.seedText(i), gapped.seedLib(i))) {
                    continue;
                }
                gapped.need(i);
                final int t0 = gapped.textFrom(i);
                final int t1 = gapped.textTo(i);
                recent[recentAt] = t0;
                recent[recentAt + 1] = t1;
                recent[recentAt + 2] = gapped.libFrom(i);
                recent[recentAt + 3] = gapped.libTo(i);
                recentAt = (recentAt + 4) % recent.length;
                final int total = gapped.score(i);
                if (total >= minScore && total - simplicity(t0, t1) >= minScore) {
                    final int e = gapped.entry(i);
                    hits.add(new Hit(base + t0, base + t1, family[e], reversed[e], total));
                }
            }
            gapped.clear();
        }

        private boolean isRecent(int p, int q) {
            for (int r = 0; r < recent.length; r += 4) {
                if (p >= recent[r] && p < recent[r + 1] && q >= recent[r + 2] && q < recent[r + 3]) {
                    return true;
                }
            }
            return false;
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
    }

    /**
     * Up to where the diagonals are extended. It acts as a table with one entry for each value of the
     * lower bits of a diagonal, but holds only what lies ahead of the place reached: that is little,
     * and stays in the cache.
     */
    static final class Diagonals {

        private final int same;            // these bits of two diagonals are equal: one takes the entry of the other
        private final long[] slots;        // diagonal << 32 | end
        private long[] more = new long[16];                 // what found its slot taken
        private int count;

        /** @param size entries of the table, a power of 2 */
        Diagonals(int size) {
            same = size - 1;
            slots = new long[Math.min(size, SLOTS)];
        }

        /** Whether the diagonal is extended beyond {@code p}. The places must come in ascending order. */
        boolean covers(int diagonal, int p) {
            final long z = slots[diagonal & slots.length - 1];
            if ((int) (z >> 32) == diagonal && (int) z > p) {
                return true;
            }
            for (int i = 0; i < count; i++) {
                if ((int) (more[i] >> 32) == diagonal && (int) more[i] > p) {
                    return true;
                }
            }
            return false;
        }

        /** Notes that the diagonal is extended up to {@code end}; the search has reached {@code p}. */
        void set(int diagonal, int end, int p) {
            int n = 0;
            for (int i = 0; i < count; i++) {
                if ((int) more[i] > p && (((int) (more[i] >> 32) ^ diagonal) & same) != 0) {
                    more[n++] = more[i];
                }
            }
            count = n;
            final int at = diagonal & slots.length - 1;
            final long z = slots[at];
            if ((int) z > p && (((int) (z >> 32) ^ diagonal) & same) != 0) {
                if (count == more.length) {
                    more = Arrays.copyOf(more, 2 * count);
                }
                more[count++] = z;
            }
            slots[at] = (long) diagonal << 32 | end & 0xFFFFFFFFL;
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
