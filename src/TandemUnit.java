import java.util.Arrays;

/**
 * Finds the unit of a repeat family that stands in tandem — a satellite, a minisatellite, a
 * cluster of rRNA genes — from the distances at which its k-mers recur.
 *
 * <p>In a tandem array every k-mer comes back one unit further on, so the distances from each
 * k-mer to its previous occurrence in the same block pile up at the unit length, and in a
 * diverged array also at its multiples. The distances of all blocks of a family are counted
 * together; the most frequent one is the <em>period</em>. When a shorter distance divides it
 * and its multiples are met too, that one is the unit; the period is a <em>higher-order</em> repeat,
 * made of several units that differ from each other, as in the centromeric arrays of human
 * chromosomes, if it stands out among the multiples.
 *
 * <p>A block counts as an array when it is at least two units long and enough of its k-mers
 * recur at the unit or at a multiple of it. Without the first condition the two terminal
 * repeats of a retrotransposon would pass for an array of two units.
 *
 * <p>Alignment-free and linear in the length of the blocks. An instance holds the working
 * arrays (about 1 MB) and serves one thread.
 */
final class TandemUnit {

    /** Longest unit looked for: the rRNA gene repeat of most plants and fungi is within it. */
    static final int MAX_UNIT = 12_000;

    /** Short enough to survive the divergence of old units, long enough to be rare by chance. */
    private static final int K = 9;
    private static final int KMERS = 1 << (2 * K);

    /** Shortest unit accepted for a higher-order repeat; any distance is a multiple of a tiny one. */
    private static final int MIN_SUBUNIT = 10;

    /** Units in the longest higher-order repeats known, 34 in the centromere of human chromosome Y. */
    private static final int MAX_SUBUNITS = 35;

    /** Support every multiple of the unit needs, as a share of the support of the period. */
    private static final double MULTIPLE_SUPPORT = 0.02;

    /** How many times more often a multiple of the unit is met than the distances halfway to the next. */
    private static final int CONTRAST = 3;

    /** How many times more often a higher-order repeat is met than the other multiples of the unit. */
    private static final double STANDS_OUT = 1.5;

    /** Share of the k-mers of a block that recur in step with the unit when it is an array. */
    private static final double ARRAY_SUPPORT = 0.15;

    /** Bases read from one block; the positions of the k-mers must stay within an int. */
    private static final int MAX_READ = 1 << 30;

    /**
     * What was found in a family.
     *
     * @param unit        length of the unit, bp; 0 = no array
     * @param higherOrder length of the higher-order repeat, bp; 0 = none
     * @param arrays      blocks that are arrays of this unit
     * @param bp          their length together
     */
    record Found(int unit, int higherOrder, int arrays, long bp) {
    }

    static final Found NONE = new Found(0, 0, 0, 0);

    private final SeqStore store;
    private final int[] last = new int[KMERS];          // place of the previous occurrence of each k-mer
    private final int[] count = new int[MAX_UNIT + 1];  // how often each distance was seen
    private final long[] near = new long[MAX_UNIT + 1]; // the same, with the distances around it
    private int bound;                                  // longest unit the blocks at hand can show
    private int next = MAX_UNIT + 1;                    // place of the first base of the next block

    TandemUnit(SeqStore store) {
        this.store = store;
    }

    /** The unit of the family whose blocks are {@code z}: start, length, start, length ... */
    Found find(long[] z) {
        return find(z, 0, z.length);
    }

    /** The unit of the blocks {@code z[from .. to)}. */
    Found find(long[] z, int from, int to) {
        long longest = 0;
        for (int j = from; j + 1 < to; j += 2) {
            longest = Math.max(longest, Math.abs(z[j + 1]));
        }
        bound = (int) Math.min(MAX_UNIT, longest / 2);     // an array holds two units at least
        if (bound < 1) {
            return NONE;
        }
        Arrays.fill(count, 0, bound + 1, 0);
        long recurring = 0;
        for (int j = from; j + 1 < to; j += 2) {
            recurring += read(z[j], z[j + 1], 0);
        }
        if (recurring == 0) {
            return NONE;
        }
        addNeighbours();
        final int top = highest();
        final int found = unitOf(top);
        final int unit = peak(found);
        int arrays = 0;
        long bp = 0;
        for (int j = from; j + 1 < to; j += 2) {
            final long length = Math.abs(z[j + 1]);
            if (length >= 2L * unit) {
                final long read = Math.min(length, MAX_READ);
                if (read(z[j], z[j + 1], unit) >= ARRAY_SUPPORT * (read - unit)) {
                    arrays++;
                    bp += length;
                }
            }
        }
        if (arrays == 0) {
            return NONE;
        }
        return new Found(unit, (found != top && standsOut(top, unit)) ? peak(top) : 0, arrays, bp);
    }

    /**
     * Goes through the k-mers of one block and measures how far back each was last seen. With
     * {@code unit} 0 the distances are counted, otherwise nothing is kept.
     *
     * @return k-mers seen again within the longest unit possible, in step with {@code unit} if it is given
     */
    private long read(long start, long signedLength, int unit) {
        final int length = (int) Math.min(Math.abs(signedLength), MAX_READ);
        if (next > Integer.MAX_VALUE - length - MAX_UNIT - 2) {
            Arrays.fill(last, 0);
            next = MAX_UNIT + 1;
        }
        final int segment = store.segmentOf(start);
        final String s = store.segment(segment);
        final int at = (int) (start - store.segmentStart(segment));
        final int end = Math.min(length, s.length() - at);
        final byte[] code = Tables.dx2;
        long seen = 0;
        int kmer = 0;
        int run = 0;
        for (int i = 0; i < end; i++) {
            final int c = code[s.charAt(at + i) | 32];
            if (c > 3) {
                run = 0;
                continue;
            }
            kmer = ((kmer << 2) | c) & (KMERS - 1);
            if (++run >= K) {
                final int distance = next + i - last[kmer];
                last[kmer] = next + i;
                if (distance <= bound) {
                    if (unit == 0) {
                        count[distance]++;
                        seen++;
                    } else if (inStep(distance, unit)) {
                        seen++;
                    }
                }
            }
        }
        next += length + MAX_UNIT + 1;       // nothing of this block is within reach of the next one
        return seen;
    }

    /** Units differ by a few inserted or lost bases, and the differences add up along an array. */
    private static boolean inStep(int distance, int unit) {
        final int times = (distance + unit / 2) / unit;
        return times > 0 && Math.abs(distance - (long) times * unit)
                <= Math.max(1, Math.min(distance / 50, unit / 10));
    }

    /**
     * Whether a higher-order repeat of {@code period} bp can be made of units of about {@code d} bp.
     * Stricter than {@link #inStep}: a short distance divides any long one with some remainder.
     */
    private boolean divides(int d, int period) {
        final int unit = peak(d);
        final int whole = peak(period);
        final int times = (whole + unit / 2) / unit;
        return times > 1 && times <= MAX_SUBUNITS && Math.abs(whole - (long) times * unit) <= Math.max(1, unit / 20);
    }

    /** How far the distances of one unit scatter: 2 %, at most 10 bp. */
    private static int spread(int distance) {
        return Math.min(distance / 50, 10);
    }

    private void addNeighbours() {
        long sum = 0;
        int lo = 1;                 // sum holds count[lo .. hi]
        int hi = 0;
        for (int d = 1; d <= bound; d++) {
            final int w = spread(d);
            while (hi < Math.min(bound, d + w)) {
                sum += count[++hi];
            }
            while (lo < d - w) {
                sum -= count[lo++];
            }
            near[d] = sum;
        }
    }

    /** The best supported distance; the shortest of equal ones. */
    private int highest() {
        int best = 1;
        for (int d = 2; d <= bound; d++) {
            if (near[d] > near[best]) {
                best = d;
            }
        }
        return best;
    }

    /** The single most frequent distance around a supported one. */
    private int peak(int d) {
        final int w = spread(d);
        int best = d;
        for (int j = Math.max(1, d - w); j <= Math.min(bound, d + w); j++) {
            if (count[j] > count[best]) {
                best = j;
            }
        }
        return best;
    }

    /** The shortest distance that divides {@code period} and is met with all its multiples up to it. */
    private int unitOf(int period) {
        for (int d = Math.max(MIN_SUBUNIT, period / (MAX_SUBUNITS + 1)); d <= period / 2 + spread(period); d++) {
            if (divides(d, period) && isSummit(d) && combs(d, period)) {
                return d;
            }
        }
        return period;
    }

    /** Whether no distance within 7 % is better supported. */
    private boolean isSummit(int d) {
        final int w = Math.max(1, d * 7 / 100);
        for (int j = Math.max(1, d - w); j <= Math.min(bound, d + w); j++) {
            if (near[j] > near[d] || (near[j] == near[d] && j < d)) {
                return false;
            }
        }
        return near[d] > 0;
    }

    /**
     * Whether the multiples of {@code d} below {@code period} are all met, and more often than the
     * distances between them. A short tandem repeat inside a long unit gives only the first few.
     */
    private boolean combs(int d, int period) {
        final int unit = peak(d);
        final double enough = Math.max(3, MULTIPLE_SUPPORT * near[period]);
        for (int m = unit; m < period - unit / 2; m += unit) {
            final long between = Math.max(near[m - unit / 2], near[Math.min(bound, m + unit / 2)]);
            if (near[m] < enough || near[m] < CONTRAST * between) {
                return false;
            }
        }
        return true;
    }

    /** Whether {@code period} is met more often than the other multiples of {@code unit} on the average. */
    private boolean standsOut(int period, int unit) {
        double sum = 0;
        int n = 0;
        for (int m = unit; m <= bound && n < 2 * MAX_SUBUNITS; m += unit) {
            if (Math.abs(m - period) > unit / 2) {
                sum += near[m];
                n++;
            }
        }
        return n == 0 || near[period] >= STANDS_OUT * Math.max(near[unit], sum / n);
    }
}
