import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.PriorityQueue;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

/**
 * Finds microsatellites: tandem repeats with a unit of 1 to 6 bases, with the motif, the number of units
 * and the place of each. {@link MicrosatelliteTable} writes them.
 *
 * <p>A locus begins as a stretch of enough units without an error. It is then extended to both sides by
 * aligning the sequence with the endless row of its motif, as long as the score grows: a match counts 1, a
 * substituted, an inserted or a lost base {@link #ERROR}. So a repeat with a few errors is one locus. Of two
 * loci with different motifs at the same place the one with the better score is kept, and of the other its
 * longest stretch without an error, if that is for the most part outside.
 *
 * <p>These are not the STR blocks of the annotation table: those are stretches of low complexity of at least
 * 50 bp, with or without a unit, while most microsatellites are shorter.
 */
final class Microsatellites {

    /** The longest unit. */
    static final int UNITS = 6;

    /** Units without an error that a locus has at least, by the length of the unit; the same as in the program MISA. */
    static final int[] MIN_UNITS = {10, 6, 5, 5, 5, 5};

    /** Fewer units are met everywhere by chance. */
    static final int[] FEWEST = {6, 3, 3, 3, 3, 3};

    private static final int ERROR = -5;

    /** An extension ends when the score is so much below its best. */
    private static final int DROP = 12;

    /** Bases that one task looks through. */
    private static final int STRETCH = 1 << 20;

    private static final int WORST = Integer.MIN_VALUE / 2;

    /** By length and code of a motif: the smallest code of its rotations, or -1 if it has a shorter unit itself. */
    private static final int[][] TURN = new int[UNITS + 1][];

    static {
        for (int p = 1; p <= UNITS; p++) {
            final int n = 1 << 2 * p;
            TURN[p] = new int[n];
            for (int m = 0; m < n; m++) {
                int least = m, turned = m;
                boolean shorter = false;
                for (int k = 1; k < p; k++) {
                    turned = turned << 2 & n - 1 | turned >>> 2 * p - 2;
                    shorter |= turned == m;
                    least = Math.min(least, turned);
                }
                TURN[p][m] = shorter ? -1 : least;
            }
        }
    }

    /**
     * A microsatellite, 0-based, {@code end} exclusive.
     *
     * @param motif   the unit as it begins at {@code start}
     * @param core    where the longest stretch without an error begins
     * @param perfect its length
     */
    record Locus(int start, int end, String motif, int core, int perfect, int matches, int errors) {

        int length() {
            return end - start;
        }

        int score() {
            return matches + ERROR * errors;
        }

        /** Share of the bases that are those of the motif; a lost base counts, too. */
        double purity() {
            return 100.0 * matches / (matches + errors);
        }
    }

    private final int[] least = new int[UNITS + 1];     // bases without an error, by the length of the unit; 0 = not looked for

    /** @param minUnits by the length of the unit, 0 for one that is not looked for */
    Microsatellites(int[] minUnits) {
        for (int p = 1; p <= UNITS; p++) {
            least[p] = p * minUnits[p - 1];
        }
    }

    /** Reads six numbers, such as 10/6/5/5/5/5; null if it is something else, or if one is too small to mean anything. */
    static int[] minUnits(String option) {
        final String[] x = option.trim().split("\\s*[/,:;]\\s*", -1);
        final int[] units = new int[UNITS];
        for (int i = 0; i < UNITS; i++) {
            if (x.length != UNITS || !x[i].matches("\\d{1,6}")) {
                return null;
            }
            units[i] = Integer.parseInt(x[i]);
            if (units[i] != 0 && units[i] < FEWEST[i]) {
                return null;
            }
        }
        return units;
    }

    // ── the loci of one sequence ────────────────────────────────────────────

    /** All loci of a sequence by position. */
    List<Locus> find(String s) {
        final int tasks = (int) (((long) s.length() + STRETCH - 1) / STRETCH);
        final IntStream t = IntStream.range(0, tasks);
        final int[][][] seeds = (tasks > 1 ? t.parallel() : t)
                .mapToObj(i -> seeds(s, i * STRETCH, (int) Math.min(s.length(), (i + 1L) * STRETCH))).toArray(int[][][]::new);
        final IntStream units = IntStream.rangeClosed(1, UNITS);
        final List<Locus> all = (tasks > 1 ? units.parallel() : units)
                .mapToObj(p -> new Extension(s, p).loci(seeds)).flatMap(List::stream).collect(Collectors.toCollection(ArrayList::new));
        all.sort(Comparator.comparingInt(Locus::start).thenComparingInt(Locus::end).thenComparingInt(l -> l.motif.length()));
        return withoutRivals(s, all);
    }

    /** The number of bases that are known. */
    static long known(String s) {
        return IntStream.range(0, (int) (((long) s.length() + STRETCH - 1) / STRETCH)).parallel().mapToLong(i -> {
            int n = 0;
            for (int j = i * STRETCH, end = (int) Math.min(s.length(), (i + 1L) * STRETCH); j < end; j++) {
                n += code(s, j) < 4 ? 1 : 0;
            }
            return n;
        }).sum();
    }

    /** 0 to 3 for a, t, c and g, whatever the case, and 4 for any other letter. */
    static int code(String s, int i) {
        return Tables.dx2[s.charAt(i) | 32];
    }

    /**
     * Stretches without an error by their start: first base and the base behind the last one of each, for every
     * length of the unit.
     *
     * <p>In such a stretch every base but those of the first unit is as the one a unit before it, {@code run} of them
     * or more in a row. So one of them has a place that is a multiple of {@code run}, and only these places are looked at.
     * The stretch belongs to the task that has the first of them.
     */
    private int[][] seeds(String s, int from, int to) {
        final int[][] found = new int[UNITS + 1][];
        for (int p = 1; p <= UNITS; p++) {
            final int run = least[p] - p;
            int[] f = new int[32];
            int n = 0;
            for (long i = least[p] == 0 ? to : Math.ceilDiv(from, run) * (long) run; i < to; i += run) {
                int first = (int) i, end = first;
                while (first >= p && end - first <= run && same(s, first, p)) {
                    first--;
                }
                if (first == end) {
                    continue;
                }
                do {
                    end++;
                } while (end < s.length() && same(s, end, p));
                if (end - first > run && i - first <= run) {
                    if (n == f.length) {
                        f = Arrays.copyOf(f, 2 * n);
                    }
                    f[n++] = first + 1 - p;
                    f[n++] = end;
                }
                i += (end - i) / run * run;             // the last place in this stretch
            }
            found[p] = Arrays.copyOf(f, n);
        }
        return found;
    }

    private static boolean same(String s, int i, int p) {
        final int c = code(s, i);
        return c < 4 && c == code(s, i - p);
    }

    /** Extends the stretches of one length of the unit to loci. */
    private static final class Extension {

        private final String s;
        private final int p;
        private final int[] motif;                      // the codes of the unit
        private int[] score, matches, errors, score2, matches2, errors2;       // by the base of the motif that was the last
        // the best extension
        private int bases, phase, gain, good, bad;

        Extension(String s, int p) {
            this.s = s;
            this.p = p;
            motif = new int[p];
            score = new int[p];
            matches = new int[p];
            errors = new int[p];
            score2 = new int[p];
            matches2 = new int[p];
            errors2 = new int[p];
        }

        List<Locus> loci(int[][][] seeds) {
            final List<Locus> loci = new ArrayList<>();
            final int[] last = new int[1 << 2 * p];     // the last locus of a motif, whatever its turn, counted from 1
            for (int[][] f : seeds) {
                for (int j = 0; j < f[p].length; j += 2) {
                    add(loci, last, f[p][j], f[p][j + 1]);
                }
            }
            return loci;
        }

        private void add(List<Locus> loci, int[] last, int start, int end) {
            int code = 0;
            for (int i = 0; i < p; i++) {
                motif[i] = code(s, start + i);
                code = code << 2 | motif[i];
            }
            final int turn = TURN[p][code];
            if (turn < 0) {
                return;
            }
            final Locus before = last[turn] == 0 ? null : loci.get(last[turn] - 1);
            if (before != null && end <= before.end) {            // a part of it
                if (end - start > before.perfect) {
                    loci.set(last[turn] - 1, new Locus(before.start, before.end, before.motif, start, end - start, before.matches, before.errors));
                }
                return;
            }
            extend(end, 1, s.length() - end, (end - start - 1) % p);
            final int to = end + bases;
            int right = good, wrong = bad;
            // not into the locus before: if that is longer, the score grows on the way back though it did not on the way here
            extend(start - 1, -1, Math.max(0, start - (before == null ? 0 : before.end)), 0);
            right += good;
            wrong += bad;
            final StringBuilder unit = new StringBuilder(p);
            for (int i = 0; i < p; i++) {
                unit.append("ATCG".charAt(motif[(phase + i) % p]));
            }
            loci.add(new Locus(start - bases, to, unit.toString(), start, end - start, end - start + right, wrong));
            last[turn] = loci.size();
        }

        /**
         * Aligns what follows a stretch with the endless row of the motif.
         *
         * @param from   the first base
         * @param step   1 or -1
         * @param most   so many bases there are
         * @param origin the base of the motif that was the last one
         */
        private void extend(int from, int step, int most, int origin) {
            Arrays.fill(score, WORST);
            score[origin] = 0;
            matches[origin] = errors[origin] = 0;
            lose(score, matches, errors, step);
            bases = gain = good = bad = 0;
            phase = origin;
            for (int n = 0; n < most; n++) {
                final int c = code(s, from + n * step);
                int top = WORST, at = 0;
                for (int j = 0; j < p; j++) {
                    final int i = before(j, step);
                    final boolean same = motif[j] == c;
                    score2[j] = score[i] + (same ? 1 : ERROR);
                    matches2[j] = matches[i] + (same ? 1 : 0);
                    errors2[j] = errors[i] + (same ? 0 : 1);
                    if (score[j] + ERROR > score2[j]) {          // an inserted base
                        score2[j] = score[j] + ERROR;
                        matches2[j] = matches[j];
                        errors2[j] = errors[j] + 1;
                    }
                    if (score2[j] > top) {
                        top = score2[j];
                        at = j;
                    }
                }
                if (top > gain) {
                    gain = top;
                    bases = n + 1;
                    phase = at;
                    good = matches2[at];
                    bad = errors2[at];
                } else if (top < gain - DROP) {
                    return;
                }
                lose(score2, matches2, errors2, step);
                int[] x = score;
                score = score2;
                score2 = x;
                x = matches;
                matches = matches2;
                matches2 = x;
                x = errors;
                errors = errors2;
                errors2 = x;
            }
        }

        /** Takes lost bases into account: some of the motif have nothing in the sequence. */
        private void lose(int[] score, int[] matches, int[] errors, int step) {
            for (int k = 0, j = step > 0 ? 0 : p - 1; k < 2 * p - 1; k++, j = before(j, -step)) {
                final int i = before(j, step);
                if (score[i] + ERROR > score[j]) {
                    score[j] = score[i] + ERROR;
                    matches[j] = matches[i];
                    errors[j] = errors[i] + 1;
                }
            }
        }

        /** The base of the motif before {@code j} in the direction of {@code step}. */
        private int before(int j, int step) {
            final int i = j - step;
            return i < 0 ? p - 1 : i == p ? 0 : i;
        }
    }

    /** Leaves out every locus of which at least a half belongs to better ones. */
    private static List<Locus> withoutRivals(String s, List<Locus> loci) {
        final List<Locus> kept = new ArrayList<>(loci.size());
        for (int i = 0; i < loci.size();) {
            int end = loci.get(i).end, j = i + 1;
            while (j < loci.size() && loci.get(j).start < end) {
                end = Math.max(end, loci.get(j++).end);
            }
            if (j == i + 1) {
                kept.add(loci.get(i));
            } else {
                kept.addAll(best(s, loci.subList(i, j)));
            }
            i = j;
        }
        return kept;
    }

    private static List<Locus> best(String s, List<Locus> loci) {
        final PriorityQueue<Locus> order = new PriorityQueue<>(
                Comparator.comparingInt(Locus::score).reversed().thenComparingInt(Locus::start));
        order.addAll(loci);
        final int from = loci.get(0).start;
        final BitSet taken = new BitSet();
        final List<Locus> kept = new ArrayList<>();
        while (!order.isEmpty()) {
            final Locus l = order.poll();
            if (2 * taken.get(l.start - from, l.end - from).cardinality() < l.length()) {
                taken.set(l.start - from, l.end - from);
                kept.add(l);
            } else if (l.errors > 0) {
                order.add(new Locus(l.core, l.core + l.perfect, s.substring(l.core, l.core + l.motif.length()).toUpperCase(Locale.ROOT),
                        l.core, l.perfect, l.perfect, 0));
            }
        }
        kept.sort(Comparator.comparingInt(Locus::start).thenComparingInt(Locus::end));
        return kept;
    }

    // ── motifs ──────────────────────────────────────────────────────────────

    /** The first in the alphabet of all turns of a motif on both strands: AC for CA, GT and TG. */
    static String classOf(String motif) {
        String first = motif;
        for (String m : new String[]{motif, Dna.ComplementDNA(motif).toUpperCase(Locale.ROOT)}) {
            for (int k = 0; k < m.length(); k++) {
                final String turned = m.substring(k) + m.substring(0, k);
                if (turned.compareTo(first) < 0) {
                    first = turned;
                }
            }
        }
        return first;
    }
}
