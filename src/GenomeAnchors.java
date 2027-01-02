import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;
import java.util.function.IntConsumer;
import java.util.stream.IntStream;

/**
 * Finds the stretches that two genomes have in common in the same order, without aligning them.
 *
 * <p>An anchor is a k-mer that occurs exactly once in each of the two genomes, on either strand.
 * Anchors that follow each other at the same distance in both genomes make a {@link Run}, and runs
 * that follow each other, with or without something between them that only one genome has, make a
 * chain. A sequence that stands at two different places of the two genomes, such as a transposon
 * with a single copy in each, has anchors too; they are off the chain that runs past it.
 *
 * <p>To save memory only one k-mer in {@value #SAMPLE} is looked at. Which one depends on
 * its letters alone, so the same are taken in all genomes. They need 8 bytes each, half a byte per base.
 */
final class GenomeAnchors {

    /** Length of the anchors; odd, so that no k-mer is its own reverse complement. */
    static final int K = 25;

    /** One k-mer in so many is looked at; a power of two. */
    static final int SAMPLE = 16;

    /** The longest stretch that a chain passes over, bp. */
    static final int MAX_GAP = 200_000;

    /** Anchors whose distances in the two genomes differ by more do not belong to one run, bp. */
    static final int DRIFT = 10;

    /** A run is closed at this length, so that a place within it can be told from its ends, bp. */
    private static final int RUN_LENGTH = 1000;

    /** So many earlier runs are tried to continue a chain. */
    private static final int LOOKBACK = 300;

    /** A chain needs a score, its anchors less the cost of its gaps, of at least this. */
    private static final double MIN_SCORE = 10;

    private static final int SAMPLE_BITS = Integer.numberOfTrailingZeros(SAMPLE);
    private static final int BUCKETS = 1 << 12;
    private static final int CHUNK = 1 << 20;
    private static final int WINDOW_BITS = 20;
    /** The stretches taken by chains are marked in steps of 256 bp. */
    private static final int BIN_BITS = 8;

    private static final byte[] CODE = codes();

    private final SeqStore store;
    private final int[] recordGenome;
    private final boolean parallel;

    /** An entry is a hash of the k-mer, then its position in so many bits, then its strand. */
    private final int posBits;
    private final int hashShift;

    /** The single k-mers of every genome by bucket and hash, and where each bucket begins. */
    private final long[][] entries;
    private final int[][] starts;

    /**
     * Anchors at the same distances in the genomes x and y: first and last, by the beginning of
     * their k-mers in the coordinates of the {@link SeqStore}. If {@code reverse}, they come in
     * the opposite order in y.
     */
    static final class Run {

        int recordX, recordY;
        boolean reverse;
        long x1, x2;
        long y1, y2;
        int anchors;

        private double score;
        private int previous = -1;
        private boolean used;
    }

    /** A run of a chain with the whole of its last k-mer: h1 to h2 in the one genome, c1 to c2 in the other; backwards if c2 < c1. */
    record Step(long h1, long h2, long c1, long c2, int chain) {

        boolean reverse() {
            return c2 < c1;
        }
    }

    private static Step step(Run r, int chain) {
        return r.reverse ? new Step(r.x1, r.x2 + K, r.y1 + K, r.y2, chain) : new Step(r.x1, r.x2 + K, r.y1, r.y2 + K, chain);
    }

    /** The runs of all chains in the order of the genome x, or of y if it is {@code turned} to the first place. */
    static Step[] steps(List<List<Run>> chains, boolean turned) {
        final List<Step> all = new ArrayList<>();
        for (int c = 0; c < chains.size(); c++) {
            for (Run r : chains.get(c)) {
                final Step s = step(r, c);
                all.add(!turned ? s : r.reverse ? new Step(s.c2, s.c1, s.h2, s.h1, c) : new Step(s.c1, s.c2, s.h1, s.h2, c));
            }
        }
        all.sort(Comparator.comparingLong(Step::h1));
        return all.toArray(Step[]::new);
    }

    /** The last step that begins at or before {@code pos}, or -1. */
    static int at(Step[] steps, long pos) {
        int lo = 0, hi = steps.length;
        while (lo < hi) {
            final int mid = lo + hi >>> 1;
            if (steps[mid].h1 <= pos) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        return lo - 1;
    }

    /** @param recordGenome the genome of every record of the store, from 0 to {@code genomes - 1} */
    GenomeAnchors(SeqStore store, int[] recordGenome, int genomes, boolean parallel) {
        this.store = store;
        this.recordGenome = recordGenome;
        this.parallel = parallel;
        posBits = Math.max(WINDOW_BITS, Long.SIZE - Long.numberOfLeadingZeros(store.length()));
        hashShift = posBits + 1;
        entries = new long[genomes][];
        starts = new int[genomes][];
        for (int g = 0; g < genomes; g++) {
            collect(g);
        }
    }

    private static byte[] codes() {
        byte[] c = new byte[128];
        Arrays.fill(c, (byte) -1);
        String letters = "acgtACGT";
        for (int i = 0; i < letters.length(); i++) {
            c[letters.charAt(i)] = (byte) (i & 3);
        }
        c['u'] = c['U'] = 3;
        return c;
    }

    /** 0 to 3 for a, c, g and t, so that 3 - code is the complement; -1 for anything else. */
    static int code(char c) {
        return c < 128 ? CODE[c] : -1;
    }

    private void each(int n, IntConsumer work) {
        IntStream r = IntStream.range(0, n);
        (parallel ? r.parallel() : r).forEach(work);
    }

    // ── single k-mers ───────────────────────────────────────────────────────

    private interface Sink {

        void add(int bucket, long entry);
    }

    /** A bijection, so different k-mers have different hashes before they are cut. */
    private static long hash(long h) {
        h ^= h >>> 33;
        h *= 0xff51afd7ed558ccdL;
        h ^= h >>> 33;
        h *= 0xc4ceb9fe1a85ec53L;
        return h ^ h >>> 33;
    }

    /** The k-mers that begin at {@code from} to {@code to - 1} of a record. */
    private void scan(int record, int from, int to, Sink sink) {
        final String s = store.segment(record);
        final long base = store.segmentStart(record) - K + 1;
        final long mask = (1L << 2 * K) - 1;
        final int end = (int) Math.min(s.length(), (long) to + K - 1);
        long forward = 0, back = 0;
        int n = 0;
        for (int i = from; i < end; i++) {
            final int c = code(s.charAt(i));
            if (c < 0) {
                n = 0;
                continue;
            }
            forward = (forward << 2 | c) & mask;
            back = back >>> 2 | (long) (3 - c) << 2 * K - 2;
            if (++n >= K) {
                final long h = hash(Math.min(forward, back));
                if ((h & SAMPLE - 1) == 0) {
                    sink.add((int) (h >>> SAMPLE_BITS) & BUCKETS - 1,
                            h >>> hashShift << hashShift | base + i << 1 | (back < forward ? 1 : 0));
                }
            }
        }
    }

    private void collect(int genome) {
        final List<int[]> chunks = new ArrayList<>();
        for (int r = 0; r < recordGenome.length; r++) {
            final int length = recordGenome[r] == genome ? store.segment(r).length() : 0;
            for (long p = 0; p < length; p += CHUNK) {
                chunks.add(new int[]{r, (int) p, (int) Math.min(length, p + CHUNK)});
            }
        }
        final int[][] next = new int[chunks.size()][BUCKETS];
        each(next.length, c -> {
            final int[] x = chunks.get(c), n = next[c];
            scan(x[0], x[1], x[2], (b, e) -> n[b]++);
        });
        final int[] begin = new int[BUCKETS + 1];
        int sum = 0;
        for (int b = 0; b < BUCKETS; b++) {
            begin[b] = sum;
            for (int[] n : next) {
                final int count = n[b];
                n[b] = sum;
                sum = Math.addExact(sum, count);
            }
        }
        begin[BUCKETS] = sum;
        final long[] all = new long[sum];
        each(next.length, c -> {
            final int[] x = chunks.get(c), n = next[c];
            scan(x[0], x[1], x[2], (b, e) -> all[n[b]++] = e);
        });

        final int[] kept = new int[BUCKETS];
        each(BUCKETS, b -> kept[b] = keepSingle(all, begin[b], begin[b + 1]));
        int n = 0;
        for (int b = 0; b < BUCKETS; b++) {
            System.arraycopy(all, begin[b], all, n, kept[b]);
            begin[b] = n;
            n += kept[b];
        }
        begin[BUCKETS] = n;
        entries[genome] = Arrays.copyOf(all, n);
        starts[genome] = begin;
    }

    /** Sorts a bucket and moves the entries whose hash occurs once to its beginning; their number. */
    private int keepSingle(long[] e, int from, int to) {
        Arrays.sort(e, from, to);
        int kept = from;
        for (int i = from, next; i < to; i = next) {
            next = i + 1;
            while (next < to && e[next] >> hashShift == e[i] >> hashShift) {
                next++;
            }
            if (next == i + 1) {
                e[kept++] = e[i];
            }
        }
        return kept - from;
    }

    // ── anchors, runs and chains ────────────────────────────────────────────

    private interface Pair {

        void add(long x, long y, long turned);
    }

    private void join(int x, int y, Pair pair) {
        final long[] a = entries[x], b = entries[y];
        final long position = (1L << posBits) - 1;
        for (int k = 0; k < BUCKETS; k++) {
            int i = starts[x][k], j = starts[y][k];
            final int ie = starts[x][k + 1], je = starts[y][k + 1];
            while (i < ie && j < je) {
                final long u = a[i] >> hashShift, v = b[j] >> hashShift;
                if (u < v) {
                    i++;
                } else if (u > v) {
                    j++;
                } else {
                    pair.add(a[i] >>> 1 & position, b[j] >>> 1 & position, (a[i++] ^ b[j++]) & 1);
                }
            }
        }
    }

    /** The chains of the genomes x and y, the best first; the runs of each are in the order of x. */
    List<List<Run>> chains(int x, int y) {
        return chains(runs(x, y));
    }

    private Run[] runs(int x, int y) {
        // the anchors by their place in x: windows of 1 Mb, sorted each on its own
        final int windows = (int) (store.length() >>> WINDOW_BITS) + 1;
        final int[] begin = new int[windows + 1];
        join(x, y, (a, b, turned) -> begin[(int) (a >>> WINDOW_BITS) + 1]++);
        for (int w = 0; w < windows; w++) {
            begin[w + 1] += begin[w];
        }
        final int[] next = begin.clone();
        final long[] anchors = new long[begin[windows]];
        final long within = (1L << WINDOW_BITS) - 1;
        join(x, y, (a, b, turned) -> anchors[next[(int) (a >>> WINDOW_BITS)]++] = (a & within) << hashShift | b << 1 | turned);
        each(windows, w -> Arrays.sort(anchors, begin[w], begin[w + 1]));

        final List<Run> runs = new ArrayList<>();
        final long position = (1L << posBits) - 1;
        Run r = null;
        long endX = 0, startY = 0, endY = 0;          // of the records of the run
        for (int w = 0; w < windows; w++) {
            for (int i = begin[w]; i < begin[w + 1]; i++) {
                final long a = ((long) w << WINDOW_BITS) + (anchors[i] >>> hashShift);
                final long b = anchors[i] >>> 1 & position;
                final boolean reverse = (anchors[i] & 1) != 0;
                final boolean sameX = r != null && a < endX, sameY = r != null && b >= startY && b < endY;
                if (sameX && sameY && reverse == r.reverse && a - r.x1 <= RUN_LENGTH) {
                    final long db = reverse ? r.y2 - b : b - r.y2;
                    if (db > 0 && Math.abs(a - r.x2 - db) <= DRIFT) {
                        r.x2 = a;
                        r.y2 = b;
                        r.anchors++;
                        continue;
                    }
                }
                final Run q = new Run();
                q.recordX = sameX ? r.recordX : store.segmentOf(a);
                q.recordY = sameY ? r.recordY : store.segmentOf(b);
                q.reverse = reverse;
                q.x1 = q.x2 = a;
                q.y1 = q.y2 = b;
                q.anchors = 1;
                endX = store.segmentStart(q.recordX) + store.segment(q.recordX).length();
                startY = store.segmentStart(q.recordY);
                endY = startY + store.segment(q.recordY).length();
                runs.add(q);
                r = q;
            }
        }
        return runs.toArray(Run[]::new);
    }

    private List<List<Run>> chains(Run[] runs) {
        final double[] best = new double[runs.length + 1];        // the best score of the first runs
        for (int j = 0; j < runs.length; j++) {
            link(runs, j, best);
            best[j + 1] = Math.max(best[j], runs[j].score);
        }
        final Integer[] order = new Integer[runs.length];
        Arrays.setAll(order, i -> i);
        Arrays.sort(order, (u, v) -> {
            final int c = Double.compare(runs[v].score, runs[u].score);
            return c != 0 ? c : u - v;
        });

        final List<List<Run>> chains = new ArrayList<>();
        final BitSet takenX = new BitSet(), takenY = new BitSet();
        for (int last : order) {
            if (runs[last].score < MIN_SCORE) {
                break;
            }
            final List<Run> chain = new ArrayList<>();
            int i = last;
            while (i >= 0 && !runs[i].used) {
                runs[i].used = true;
                chain.add(runs[i]);
                i = runs[i].previous;
            }
            if (chain.isEmpty() || runs[last].score - (i < 0 ? 0 : runs[i].score) < MIN_SCORE) {
                continue;
            }
            Collections.reverse(chain);
            if (isTaken(chain, takenX, false) || isTaken(chain, takenY, true)) {
                continue;                       // copies at different places of the genomes
            }
            final Run a = chain.getFirst(), z = chain.getLast();
            takenX.set((int) (a.x1 >> BIN_BITS), (int) (z.x2 >> BIN_BITS) + 1);
            takenY.set((int) (Math.min(a.y1, z.y2) >> BIN_BITS), (int) (Math.max(a.y1, z.y2) >> BIN_BITS) + 1);
            chains.add(chain);
        }
        return chains;
    }

    /** Finds the run that {@code runs[j]} best follows. */
    private static void link(Run[] runs, int j, double[] best) {
        final Run q = runs[j];
        q.score = q.anchors;
        for (int i = j - 1; i >= Math.max(0, j - LOOKBACK); i--) {
            final Run p = runs[i];
            final long dx = q.x1 - p.x2;
            if (dx > MAX_GAP || p.recordX != q.recordX || best[i + 1] + q.anchors <= q.score) {
                break;
            }
            final long dy = q.reverse ? p.y2 - q.y1 : q.y1 - p.y2;
            if (p.recordY != q.recordY || p.reverse != q.reverse || dy <= 0 || dy > MAX_GAP) {
                continue;
            }
            final double score = p.score + q.anchors - cost(dx, dy);
            if (score > q.score) {
                q.score = score;
                q.previous = i;
            }
        }
    }

    /** What a gap costs, in anchors: little if it is long, as an insertion is one event. */
    private static double cost(long dx, long dy) {
        final long shift = Math.abs(dx - dy);
        return (shift <= DRIFT ? 0 : 1 + 0.5 * log2(shift)) + 0.25 * log2(1 + Math.min(dx, dy) / 100.0);
    }

    private static double log2(double x) {
        return Math.log(x) / Math.log(2);
    }

    /** Whether better chains pass over more than half of the runs of this one. */
    private static boolean isTaken(List<Run> chain, BitSet taken, boolean y) {
        long bins = 0, hits = 0;
        for (Run r : chain) {
            final long from = y ? Math.min(r.y1, r.y2) : r.x1, to = y ? Math.max(r.y1, r.y2) : r.x2;
            for (long b = from >> BIN_BITS; b <= to >> BIN_BITS; b++) {
                bins++;
                if (taken.get((int) b)) {
                    hits++;
                }
            }
        }
        return 2 * hits > bins;
    }
}
