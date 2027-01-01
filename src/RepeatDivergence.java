import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Objects;
import java.util.function.IntConsumer;
import java.util.stream.IntStream;

/**
 * The divergence of the copies of each family from the consensus of the family, the measure of
 * their age: copies of an element that was active recently are alike, old ones have collected
 * mutations independently of each other.
 *
 * <p>The copies are aligned to the seed ({@link FamilyAligner}), the consensus is the most
 * frequent base at each place of the seed, and the copies are aligned again to the consensus,
 * from which an old copy is only half as far as from another old copy. The substitutions
 * between a copy and the consensus give its distance by the two-parameter model of Kimura
 * (1980), which counts transitions and transversions apart and corrects for repeated changes at
 * one place. Insertions and deletions are not counted.
 *
 * <p>Where several bases are equally frequent, as wherever two copies differ and there is no
 * third, any of them may be the ancestral one: each counts for its share. So the distance
 * between two copies is divided equally between them. A place covered by a single copy tells
 * nothing and is left out.
 */
final class RepeatDivergence {

    /** Copies aligned per family unless the option says otherwise. */
    static final int DEFAULT_COPIES = 1000;

    /** Divergences are counted in steps of 1 %; the last step holds everything above. */
    static final int BINS = 41;

    /** Fewest compared places from which a distance is calculated. */
    static final int MIN_SITES = 30;

    /** A distance that the model cannot give, because the substitutions are saturated. */
    static final double SATURATED = 1.0;

    /** Longest comparison, in cells, made without looking for exact matches first. */
    private static final long EXACT_CELLS = 1_000_000L;
    /** Bound on seed length x copies, i.e. on the memory of one family. */
    private static final long MAX_MATRIX = 500_000_000L;
    /** A longer seed is a tandem array or a duplicated segment, which gain little from a consensus. */
    private static final int MAX_CONSENSUS = 50_000;
    private static final long LARGE_MATRIX = 20_000_000L;
    private static final int FIRST_FAMILY = 2;     // rows 0 and 1 are STR and UCRP, not families

    private final SeqStore store;
    private final int maxCopies;
    private final boolean parallel;

    /** @param maxCopies copies aligned per family; 0 = all */
    RepeatDivergence(SeqStore store, int maxCopies, boolean parallel) {
        this.store = store;
        this.maxCopies = maxCopies;
        this.parallel = parallel;
    }

    /**
     * What is known of a family. Distances are substitutions per site, 0 to {@link #SATURATED}.
     *
     * @param copies   blocks of the family
     * @param used     blocks aligned: all, or a sample of every length
     * @param measured blocks with a distance
     * @param bp       bases of the family
     * @param mean     mean distance of the measured blocks, weighted by the places compared
     * @param median   half of the measured blocks are nearer to the consensus
     * @param ts       transitions per compared place
     * @param tv       transversions per compared place
     * @param bins     bases of the family by divergence, in steps of 1 %; what was not measured is missing
     */
    record Family(int id, int copies, int used, int measured, long bp, double mean, double median,
            double ts, double tv, double[] bins) {

        double measuredBp() {
            return Arrays.stream(bins).sum();
        }
    }

    /** The consensus of every family of {@code clusters}, by row; null for a row without blocks and for STR and UCRP. */
    byte[][] consensuses(List<long[]> clusters) {
        final byte[][] done = new byte[clusters.size()][];
        // the largest first: at the end, the threads without a family help with the copies of the others
        final int[] order = IntStream.range(FIRST_FAMILY, done.length).filter(c -> clusters.get(c).length > 1).boxed()
                .sorted(Comparator.comparingLong(c -> -work(clusters.get(c)))).mapToInt(c -> c).toArray();
        forEach(order.length, i -> done[order[i]] = consensus(clusters.get(order[i])));
        return done;
    }

    /** The threads take the numbers one by one: the first copies of a family are the longest, and may take longer than all others. */
    private void forEach(int n, IntConsumer step) {
        if (parallel) {
            SequencesClustering.forEachInTurn(n, step);
        } else {
            IntStream.range(0, n).forEach(step);
        }
    }

    /** What the consensus of a family costs, about; that of a seed taken as it is costs nothing. */
    private long work(long[] z) {
        final long seedLen = Math.abs(z[1]);
        return (seedLen > MAX_CONSENSUS) ? 0 : seedLen * copiesToAlign(z.length / 2, seedLen);
    }

    /** The families of {@code clusters}, the rows of the annotation table, by ClusterID. */
    List<Family> families(List<long[]> clusters) {
        final Family[] done = new Family[clusters.size()];
        final IntStream small = IntStream.range(FIRST_FAMILY, done.length).filter(c -> !isLarge(clusters.get(c)));
        final IntStream large = IntStream.range(FIRST_FAMILY, done.length).filter(c -> isLarge(clusters.get(c)));
        (parallel ? small.parallel() : small).forEach(c -> done[c] = family(c + 1, clusters.get(c)));
        large.forEach(c -> done[c] = family(c + 1, clusters.get(c)));      // the copies of each in parallel
        return Arrays.stream(done).filter(Objects::nonNull).toList();
    }

    private boolean isLarge(long[] z) {
        return z.length >= 4 && Math.abs(z[1]) * copiesToAlign(z.length / 2, Math.abs(z[1])) > LARGE_MATRIX;
    }

    private int copiesToAlign(int n, long seedLen) {
        final long take = (maxCopies > 0) ? Math.min(n, maxCopies) : n;
        return (int) Math.max(2, Math.min(take, MAX_MATRIX / Math.max(1, seedLen)));
    }

    /** One family, given as start, signed length, start ... with the longest block first; null if it has one block. */
    Family family(int id, long[] z) {
        final int n = z.length / 2;
        if (n < 2) {
            return null;
        }
        final byte[][] copies = sample(z);
        final int take = copies.length;
        final FamilyAligner.Alignment[] a = new FamilyAligner.Alignment[take];
        byte[] ref = copies[0];
        align(ref, copies, a);
        int[][] count = count(ref.length, copies, a);
        ref = consensus(ref, count);
        align(ref, copies, a);
        count = count(ref.length, copies, a);
        return measure(id, z, copies, a, count);
    }

    /**
     * The consensus of a family, A C G T as 0 to 3 and unknown bases as 4, in the direction of its
     * seed; the seed itself when it is longer than {@link #MAX_CONSENSUS} or alone.
     */
    byte[] consensus(long[] z) {
        if (Math.abs(z[1]) > MAX_CONSENSUS) {
            return FamilyAligner.encode(store.substring(z[0], z[0] + z[1]));
        }
        final byte[][] copies = sample(z);
        if (copies.length <= 2 && new FamilyAligner(copies[0], EXACT_CELLS).isWholeAlone()) {
            return copies[0];                   // the base of the seed is as frequent as that of the only other copy
        }
        final FamilyAligner.Alignment[] a = new FamilyAligner.Alignment[copies.length];
        align(copies[0], copies, a);
        return consensus(copies[0], count(copies[0].length, copies, a));
    }

    /** The seed and a sample spread evenly over the other blocks, which are ordered by length, as they lie to the seed. */
    private byte[][] sample(long[] z) {
        final int n = z.length / 2;
        final int take = Math.min(n, copiesToAlign(n, Math.abs(z[1])));
        final byte[][] copies = new byte[take][];
        forEach(take, i -> {
            final int k = (i == 0) ? 0 : 1 + (int) ((i - 1) * (long) (n - 1) / (take - 1));
            final long start = z[2 * k];
            final long len = Math.abs(z[2 * k + 1]);
            final byte[] q = FamilyAligner.encode(store.substring(start, Math.min(start + len, store.length())));
            copies[i] = (z[2 * k + 1] < 0) ? FamilyAligner.reverseComplement(q) : q;
        });
        return copies;
    }

    /** Aligns every copy to {@code ref}; a copy that fits only on the other strand is turned round for good. */
    private void align(byte[] ref, byte[][] copies, FamilyAligner.Alignment[] a) {
        final FamilyAligner aligner = new FamilyAligner(ref, EXACT_CELLS);
        forEach(copies.length, i -> {
            a[i] = aligner.align(copies[i]);
            if (a[i] == null) {                 // clustering infers the strand from composition
                final byte[] rc = FamilyAligner.reverseComplement(copies[i]);
                a[i] = aligner.align(rc);
                if (a[i] != null) {
                    copies[i] = rc;
                }
            }
        });
    }

    /** How often each base stands at each place of the reference; row 4: copies with a gap there. */
    private static int[][] count(int length, byte[][] copies, FamilyAligner.Alignment[] a) {
        final int[][] count = new int[5][length];
        for (int i = 0; i < a.length; i++) {
            if (a[i] == null) {
                continue;
            }
            int p = a[i].seedStart();
            int c = a[i].copyStart();
            for (byte op : a[i].ops()) {
                if (op == FamilyAligner.PAIR) {
                    final byte b = copies[i][c++];
                    if (b < 4) {
                        count[b][p]++;
                    }
                    p++;
                } else if (op == FamilyAligner.INSERT) {
                    c++;
                } else {
                    count[4][p++]++;
                }
            }
        }
        return count;
    }

    /** The most frequent base at each place, that of the reference among equals; no place where most copies have a gap. */
    private static byte[] consensus(byte[] ref, int[][] count) {
        final byte[] r = new byte[ref.length];
        int n = 0;
        for (int p = 0; p < ref.length; p++) {
            byte best = ref[p];
            int top = (best < 4) ? count[best][p] : 0;
            int bases = 0;
            for (byte b = 0; b < 4; b++) {
                bases += count[b][p];
                if (count[b][p] > top) {
                    top = count[b][p];
                    best = b;
                }
            }
            if (count[4][p] <= bases) {
                r[n++] = best;
            }
        }
        return Arrays.copyOf(r, n);
    }

    private Family measure(int id, long[] z, byte[][] copies, FamilyAligner.Alignment[] a, int[][] count) {
        final int n = z.length / 2;
        long bp = 0;
        for (int i = 0; i < n; i++) {
            bp += Math.abs(z[2 * i + 1]);
        }
        long sampled = 0;
        for (int i = 1; i < copies.length; i++) {
            sampled += copies[i].length;
        }
        // the sample stands for all blocks, the seed only for itself
        final double weight = (sampled > 0) ? (double) (bp - copies[0].length) / sampled : 0;

        final double[] bins = new double[BINS];
        final double[] distance = new double[copies.length];
        int measured = 0;
        double sum = 0;
        double sites = 0;
        double ts = 0;
        double tv = 0;
        for (int i = 0; i < copies.length; i++) {
            if (a[i] == null) {
                continue;
            }
            final double[] s = substitutions(copies[i], a[i], count);
            final double places = s[0] + s[3];
            if (places < MIN_SITES) {
                continue;
            }
            final double k = distance(s);
            distance[measured++] = k;
            sum += k * places;
            sites += places;
            ts += s[1] + s[4];
            tv += s[2] + s[5];
            bins[bin(k)] += copies[i].length * (i == 0 ? 1 : weight);
        }
        Arrays.sort(distance, 0, measured);
        final double median = (measured == 0) ? 0 : (distance[(measured - 1) / 2] + distance[measured / 2]) / 2;
        final double all = Math.max(1, sites);
        return new Family(id, n, copies.length, measured, bp, sum / all, median, ts / all, tv / all, bins);
    }

    /**
     * Compared places, transitions and transversions of a copy against the consensus, and the
     * same three for the places where there is only one other copy to compare with.
     */
    private static double[] substitutions(byte[] copy, FamilyAligner.Alignment a, int[][] count) {
        final double[] s = new double[6];
        int p = a.seedStart();
        int c = a.copyStart();
        for (byte op : a.ops()) {
            if (op == FamilyAligner.INSERT) {
                c++;
                continue;
            }
            if (op == FamilyAligner.DELETE) {
                p++;
                continue;
            }
            final byte b = copy[c++];
            final int at = p++;
            if (b > 3) {
                continue;
            }
            int top = 0;
            int bases = 0;
            for (int x = 0; x < 4; x++) {
                bases += count[x][at];
                top = Math.max(top, count[x][at]);
            }
            if (bases < 2) {
                continue;                      // nothing to compare with
            }
            final int from = (bases == 2) ? 3 : 0;
            s[from]++;
            if (top == bases) {
                continue;
            }
            int tied = 0;
            int transitions = 0;
            int transversions = 0;
            for (int x = 0; x < 4; x++) {
                if (count[x][at] == top) {
                    tied++;
                    if (x != b) {
                        if ((x ^ b) == 2) {    // A-G, C-T
                            transitions++;
                        } else {
                            transversions++;
                        }
                    }
                }
            }
            s[from + 1] += (double) transitions / tied;
            s[from + 2] += (double) transversions / tied;
        }
        return s;
    }

    /**
     * The distance of a copy from the consensus. Where there are only two copies it is half of
     * the distance between them, which is not the distance of half the substitutions.
     */
    private static double distance(double[] s) {
        final double many = (s[0] > 0) ? s[0] * kimura(s[1] / s[0], s[2] / s[0]) : 0;
        final double two = (s[3] > 0) ? s[3] * kimura(2 * s[4] / s[3], 2 * s[5] / s[3]) / 2 : 0;
        return (many + two) / (s[0] + s[3]);
    }

    /** Distance of Kimura (1980) from the shares of transitions and transversions, at most {@link #SATURATED}. */
    static double kimura(double p, double q) {
        final double x = 1 - 2 * p - q;
        final double y = 1 - 2 * q;
        if (x <= 0 || y <= 0) {
            return SATURATED;
        }
        return Math.min(SATURATED, Math.max(0, -0.5 * Math.log(x) - 0.25 * Math.log(y)));
    }

    static int bin(double distance) {
        return Math.min(BINS - 1, (int) (100 * distance + 1e-9));
    }
}
