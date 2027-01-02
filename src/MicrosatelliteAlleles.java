import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.function.IntFunction;
import java.util.stream.IntStream;

/**
 * Compares the microsatellites of several genomes ({@code -microsat} in a combined run): the number of units that
 * a locus has in every genome.
 *
 * <p>{@link GenomeAnchors} tells where the surroundings of a locus are in another genome. There the locus and
 * {@value #FLANK} bases on both sides of it are aligned as a whole. Within a microsatellite, this one or a
 * neighbour, the alignment gains or loses whole units at a small cost; any other gap is dear. So a change of length
 * comes into the repeat that has changed, even if two of them stand side by side. What lies between the two flanks is the
 * allele of the other genome, however short it is.
 */
final class MicrosatelliteAlleles {

    /** File suffix; also used to keep a folder run from taking the table for input. */
    static final String SUFFIX = "_alleles.tsv";

    /** The columns before those of the genomes. */
    static final String HEADER = "ID\tGenome\tSeqid\tStart\tStop\tLength\tUnit\tMotif\tClass\tUnits\tPurity\tClusterID\tRepeat"
            + "\tKnown\tAlleles\tMinUnits\tMaxUnits";

    /** Bases on each side of a locus that are aligned with it. */
    static final int FLANK = 40;

    /** Finds the repeats beside a locus, also those that are long in another genome alone. */
    private static final Microsatellites BESIDE = new Microsatellites(Microsatellites.FEWEST);

    /** With fewer bases up to the end of the record nothing is said about a locus. */
    private static final int LEAST_FLANK = 20;

    private static final int MATCH = 2, MISMATCH = -4, GAP = -6, UNIT = -2;

    /** What an aligned flank scores per base at least: as much as with three bases in four alike. */
    private static final double FLANK_SCORE = 0.5;

    /** An allele fits the motif by this share, the bases that do less those that do not. */
    private static final double FITS = 0.5;

    /** A locus is sought so far around the place where it should be. */
    private static final int AROUND = 40;

    /** Common sequence on one side alone must be so near, bp. */
    private static final int NEAR = 500;

    /** The longest stretch of the other genome that is searched, and the most cells of an alignment. */
    private static final int MAX_WINDOW = 5000, MAX_CELLS = 4_000_000;

    /** Loci that one task looks up. */
    private static final int BATCH = 256;

    /** Genomes up to this length are compared in pairs at the same time, each pair by one thread; bp. */
    private static final long SMALL_GENOME = 50_000_000;

    private final SeqStore store;
    private final String[] records;
    private final int[] recordGenome;
    private final String[] genomes;
    private final Microsatellites search;
    private final boolean parallel;

    private GenomeAnchors.Step[][][] common;               // of every two genomes, [of][with]

    /** A locus of {@code genome} and where it is in all genomes; -1 where that is unknown. */
    static final class Row {

        final int genome, record;
        final Microsatellites.Locus locus;
        final long start, end;
        final long[] from, to;
        private final boolean[] skip;                      // the genomes where it is not sought
        private Row into;                                  // the row of another genome that has become one with this

        private Row(int genome, int record, Microsatellites.Locus locus, long base, int genomes) {
            this.genome = genome;
            this.record = record;
            this.locus = locus;
            start = base + locus.start();
            end = base + locus.end();
            from = new long[genomes];
            to = new long[genomes];
            Arrays.fill(from, -1);
            Arrays.fill(to, -1);
            from[genome] = start;
            to[genome] = end;
            skip = new boolean[genomes];
            skip[genome] = true;
        }

        private Row last() {
            Row r = this;
            while (r.into != null) {
                r = r.into;
            }
            return r;
        }

        /** Makes one row of two of different genomes; that of the earlier genome stays. */
        private Row join(Row r) {
            if (r.genome == genome) {
                return this;
            }
            if (r.genome < genome) {
                return r.join(this);
            }
            learn(r);
            r.into = this;
            return this;
        }

        /** Takes over the places that only the other row of this locus has. */
        private void learn(Row r) {
            for (int g = 0; g < from.length; g++) {
                if (from[g] < 0) {
                    from[g] = r.from[g];
                    to[g] = r.to[g];
                }
            }
        }

        /** The lengths of the locus in the genomes where it is known, each once and sorted: its alleles. */
        long[] lengths() {
            return IntStream.range(0, from.length).filter(g -> from[g] >= 0).mapToLong(g -> to[g] - from[g]).sorted().distinct().toArray();
        }

        int known() {
            return (int) Arrays.stream(from).filter(x -> x >= 0).count();
        }

        private double units(long length) {
            return (double) length / locus.motif().length();
        }
    }

    MicrosatelliteAlleles(SeqStore store, String[] records, int[] recordGenome, String[] genomes, Microsatellites search, boolean parallel) {
        this.store = store;
        this.records = records;
        this.recordGenome = recordGenome;
        this.genomes = genomes;
        this.search = search;
        this.parallel = parallel;
    }

    /**
     * Writes the table, or none if no two genomes have a place in common.
     *
     * @param clusters the rows of the annotation table of a record, as for {@link MicrosatelliteTable#add}
     */
    void write(String base, IntFunction<List<int[]>> clusters, int[] refclust, String[] refsname) throws IOException {
        final List<Row> rows = rows();
        if (rows.isEmpty()) {
            System.out.println("No microsatellite has its place in two of the genomes, so there is no table of alleles");
            return;
        }
        final String file = base + SUFFIX;
        System.out.println("Saving microsatellite alleles: " + file);
        try (BufferedWriter w = Files.newBufferedWriter(Path.of(file), StandardCharsets.UTF_8)) {
            final StringBuilder b = new StringBuilder(HEADER);
            for (String g : genomes) {
                b.append('\t').append(clean(g));
            }
            for (String g : genomes) {
                b.append('\t').append(clean(g)).append(":site");
            }
            w.write(b.append('\n').toString());
            List<MicrosatelliteTable.Block> blocks = null;
            for (int i = 0; i < rows.size(); i++) {
                final Row r = rows.get(i);
                if (i == 0 || r.record != rows.get(i - 1).record) {
                    blocks = MicrosatelliteTable.blocks(clusters.apply(r.record));
                }
                final int id = MicrosatelliteTable.beside(blocks, r.locus);
                b.setLength(0);
                line(b.append(i + 1).append('\t'), r, id, id == 0 ? "" : MicrosatelliteTable.typeOf(id, refclust, refsname));
                w.write(b.append('\n').toString());
            }
        }
        System.out.println(summary(rows));
    }

    /** The loci with a place in two genomes or more, each once, in the order of the genomes. */
    List<Row> rows() {
        final IntStream records = IntStream.range(0, recordGenome.length);
        final List<List<Microsatellites.Locus>> loci = (parallel ? records.parallel() : records).mapToObj(r -> search.find(store.segment(r))).toList();
        compareGenomes();
        final List<List<Row>> all = new ArrayList<>();
        for (int g = 0; g < genomes.length; g++) {
            final List<Row> known = known(all, g), rows = new ArrayList<>(), further = new ArrayList<>(), owners = new ArrayList<>();
            for (int r = 0, at = 0; r < recordGenome.length; r++) {
                if (recordGenome[r] != g) {
                    continue;
                }
                for (Microsatellites.Locus locus : loci.get(r)) {
                    final Row row = new Row(g, r, locus, store.segmentStart(r), genomes.length);
                    while (at < known.size() && known.get(at).to[g] <= row.start) {
                        at++;
                    }
                    final Row owner = at < known.size() ? known.get(at) : null;
                    if (owner == null || !isSame(owner.from[g], owner.to[g], row.start, row.end)) {
                        rows.add(row);
                    } else if (owner.known() < genomes.length) {
                        // what the first genome does not tell of the others, this one may
                        for (int o = 0; o < genomes.length; o++) {
                            row.skip[o] = owner.from[o] >= 0;
                        }
                        further.add(row);
                        owners.add(owner);
                    }
                }
            }
            lookUp(rows);
            lookUp(further);
            for (int i = 0; i < owners.size(); i++) {
                hand(further.get(i), owners.get(i), all);
            }
            rows.removeIf(r -> hand(r, null, all));
            all.add(rows);
        }
        common = null;
        return all.stream().flatMap(List::stream).filter(r -> r.into == null && r.known() > 1).toList();
    }

    /** Whether at least half of the shorter one lies in the other. */
    private static boolean isSame(long from, long to, long start, long end) {
        return 2 * (Math.min(to, end) - Math.max(from, start)) >= Math.min(to - from, end - start) && from < end && start < to;
    }

    /** The loci of the earlier genomes that have a place in genome {@code g}, in their order there. */
    private static List<Row> known(List<List<Row>> earlier, int g) {
        final List<Row> rows = new ArrayList<>();
        for (List<Row> e : earlier) {
            for (Row r : e) {
                if (r.into == null && r.from[g] >= 0) {
                    rows.add(r);
                }
            }
        }
        rows.sort(Comparator.<Row>comparingLong(r -> r.from[g]).thenComparingLong(r -> r.to[g]));
        return rows;
    }

    /**
     * Hands over what is known of a locus to the row of the earlier genomes that has it: to {@code q}, if that is
     * not null. If several have it, as they did not know of each other, they become one.
     *
     * @return false if it is in none of the lists
     */
    private static boolean hand(Row r, Row q, List<List<Row>> earlier) {
        Row to = q == null ? null : q.last();
        for (int g = 0; g < earlier.size(); g++) {
            final Row listed = r.from[g] < 0 ? null : at(earlier.get(g), r.from[g], r.to[g]);
            if (listed != null) {
                to = to == null ? listed.last() : to.join(listed.last());
            }
        }
        if (to != null) {
            to.learn(r);
        }
        return to != null;
    }

    /** The locus of a genome that has a place; null if there is none in its list. */
    private static Row at(List<Row> rows, long from, long to) {
        int lo = 0, hi = rows.size();
        while (lo < hi) {
            final int mid = lo + hi >>> 1;
            if (rows.get(mid).end <= from) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        for (; lo < rows.size() && rows.get(lo).start < to; lo++) {
            if (isSame(rows.get(lo).start, rows.get(lo).end, from, to)) {
                return rows.get(lo);
            }
        }
        return null;
    }

    // ── a locus in another genome ───────────────────────────────────────────

    private void compareGenomes() {
        final int n = genomes.length;
        final long[] length = new long[n];
        for (int r = 0; r < recordGenome.length; r++) {
            length[recordGenome[r]] += store.segment(r).length();
        }
        final boolean pairs = parallel && n > 2 && Arrays.stream(length).max().orElse(0) <= SMALL_GENOME;
        final GenomeAnchors anchors = new GenomeAnchors(store, recordGenome, n, parallel);
        common = new GenomeAnchors.Step[n][n][];
        final IntStream r = IntStream.range(0, n * n).filter(i -> i / n < i % n);
        (pairs ? r.parallel() : r).forEach(i -> {
            final int x = i / n, y = i % n;
            final List<List<GenomeAnchors.Run>> chains = anchors.chains(x, y);
            common[x][y] = GenomeAnchors.steps(chains, false);
            common[y][x] = GenomeAnchors.steps(chains, true);
        });
    }

    private void lookUp(List<Row> rows) {
        final IntStream t = IntStream.range(0, (rows.size() + BATCH - 1) / BATCH);
        (parallel ? t.parallel() : t).forEach(b -> {
            final Aligner a = new Aligner();
            for (Row r : rows.subList(b * BATCH, Math.min(rows.size(), (b + 1) * BATCH))) {
                if (a.take(r)) {
                    for (int g = 0; g < genomes.length; g++) {
                        if (!r.skip[g]) {
                            lookUp(r, g, a);
                        }
                    }
                }
            }
        });
    }

    private void lookUp(Row r, int g, Aligner a) {
        final GenomeAnchors.Step[] steps = common[r.genome][g];
        final int i = GenomeAnchors.at(steps, r.start);
        final GenomeAnchors.Step left = i < 0 ? null : steps[i];
        final GenomeAnchors.Step right = left != null && left.h2() >= r.end ? left : i + 1 < steps.length ? steps[i + 1] : null;
        if (left != null && right != null && left.chain() == right.chain() && find(r, g, a, left, right)) {
            return;
        }
        // one side is enough if it is near: the other may be far behind something that only one genome has
        final long before = left == null ? Long.MAX_VALUE : Math.max(0, r.start - left.h2());
        final long after = right == null ? Long.MAX_VALUE : Math.max(0, right.h1() - r.end);
        if (before <= after) {
            if (before <= NEAR && !find(r, g, a, left, null) && after <= NEAR) {
                find(r, g, a, null, right);
            }
        } else if (after <= NEAR && !find(r, g, a, null, right) && before <= NEAR) {
            find(r, g, a, left, null);
        }
    }

    /** Seeks a locus in genome {@code g} where the common sequence before it, behind it or both says that it is. */
    private boolean find(Row r, int g, Aligner a, GenomeAnchors.Step left, GenomeAnchors.Step right) {
        final boolean reverse = (left != null ? left : right).reverse();
        long from = Long.MAX_VALUE, to = Long.MIN_VALUE;         // in the direction of this genome, so below 0 if reverse
        long distance = Long.MAX_VALUE;
        if (left != null) {
            final long shift = (reverse ? -left.c2() : left.c2()) - left.h2();
            from = r.start + shift;
            to = r.end + shift;
            distance = Math.max(0, r.start - left.h2());
        }
        if (right != null) {
            final long shift = (reverse ? -right.c1() : right.c1()) - right.h1();
            from = Math.min(from, r.start + shift);
            to = Math.max(to, r.end + shift);
            distance = Math.min(distance, Math.max(0, right.h1() - r.end));
        }
        final long more = FLANK + AROUND + distance / 20;
        from -= more;
        to += more;
        final GenomeAnchors.Step s = left != null ? left : right;
        final int record = store.segmentOf(Math.min(s.c1(), s.c2()));
        final long first = store.segmentStart(record), last = first + store.segment(record).length();
        final long a1 = Math.max(first, reverse ? -to : from), a2 = Math.min(last, reverse ? -from : to);
        if (a2 - a1 > MAX_WINDOW || !a.find(store.segment(record), (int) (a1 - first), (int) (a2 - first), reverse)) {
            return false;
        }
        r.from[g] = reverse ? a2 - a.to : a1 + a.from;
        r.to[g] = reverse ? a2 - a.from : a1 + a.to;
        return true;
    }

    private static int codes(String s, int from, int to, boolean reverse, byte[] out) {
        for (int i = from; i < to; i++) {
            final int c = GenomeAnchors.code(s.charAt(i));
            out[reverse ? to - 1 - i : i - from] = (byte) (c < 0 ? -1 : reverse ? 3 - c : c);
        }
        return Math.max(0, to - from);
    }

    /** Aligns a locus and its flanks with a stretch of another genome. An instance serves one thread. */
    private final class Aligner {

        private byte[] here = new byte[256];            // the flank, the locus, the other flank
        private int[] unit = new int[256];              // of the microsatellite that has this base, or 0
        private int[] first = new int[256];             // where that one begins
        private int n, left, right;                     // length of all this, where the locus begins and ends
        private final byte[] there = new byte[MAX_WINDOW];
        private int[] score = new int[1 << 16];
        private final int[] motif = new int[Microsatellites.UNITS];
        private int p;
        int from, to;                                   // the locus in that stretch

        /** Gets a locus ready; false if it cannot be looked up at all. */
        boolean take(Row r) {
            final String s = store.segment(r.record);
            final Microsatellites.Locus l = r.locus;
            final int a = Math.max(0, l.start() - FLANK), z = Math.min(s.length(), l.end() + FLANK);
            n = z - a;
            left = l.start() - a;
            right = l.end() - a;
            if (left < LEAST_FLANK || n - right < LEAST_FLANK || (long) n * (right - left) > MAX_CELLS) {
                return false;
            }
            if (here.length < n) {
                here = new byte[2 * n];
                unit = new int[2 * n];
                first = new int[2 * n];
            }
            codes(s, a, z, false, here);
            if (hasUnknown(here, left - 1, right + 1)) {
                return false;                             // it may go on in the gap of the assembly
            }
            Arrays.fill(unit, 0, n, 0);
            p = l.motif().length();
            for (int i = 0; i < p; i++) {
                motif[i] = GenomeAnchors.code(l.motif().charAt(i));
            }
            mark(l, a);
            for (Microsatellites.Locus x : BESIDE.find(s.substring(a, z))) {
                mark(x, 0);
            }
            return true;
        }

        private void mark(Microsatellites.Locus l, int a) {
            int begin = -1;
            for (int i = Math.max(0, l.start() - a); i < Math.min(n, l.end() - a); i++) {
                if (unit[i] != 0) {
                    begin = -1;
                } else {
                    begin = begin < 0 ? i : begin;
                    unit[i] = l.motif().length();
                    first[i] = begin;
                }
            }
        }

        boolean find(String s, int a, int z, boolean reverse) {
            final int m = codes(s, a, z, reverse, there);
            if (m < n - (right - left)) {
                return false;
            }
            for (int i = 0; i + n <= m; i++) {                    // most are the same in both genomes
                if (here[0] == there[i] && Arrays.equals(here, 0, n, there, i, i + n) && !hasUnknown(here, 0, n)) {
                    from = i + left;
                    to = i + right;
                    return true;
                }
            }
            if ((long) (n + 1) * (m + 1) > MAX_CELLS) {
                return false;
            }
            return align(m) && !hasUnknown(there, Math.max(0, from - 1), Math.min(m, to + 1)) && fits();
        }

        private static boolean hasUnknown(byte[] s, int from, int to) {
            for (int i = from; i < to; i++) {
                if (s[i] < 0) {
                    return true;
                }
            }
            return false;
        }

        private boolean align(int m) {
            final int w = m + 1;
            if (score.length < (n + 1) * w) {
                score = new int[Math.min(MAX_CELLS, 2 * (n + 1) * w)];
            }
            final int[] v = score;
            Arrays.fill(v, 0, w, 0);
            for (int i = 1; i <= n; i++) {
                final int row = i * w, c = here[i - 1], q = unit[i - 1];
                final boolean units = q > 0 && i - q >= first[i - 1];
                v[row] = v[row - w] + GAP;
                for (int j = 1; j <= m; j++) {
                    int top = v[row - w + j - 1] + (c >= 0 && c == there[j - 1] ? MATCH : MISMATCH);
                    top = Math.max(top, Math.max(v[row - w + j], v[row + j - 1]) + GAP);
                    if (units) {
                        top = Math.max(top, v[row - q * w + j] + q * MATCH + UNIT);
                        if (j >= q && v[row + j - q] + UNIT > top) {
                            top = Math.max(top, v[row + j - q] + more(i, j, q));
                        }
                    }
                    v[row + j] = top;
                }
            }
            int j = 0;
            for (int k = 1; k <= m; k++) {
                j = v[n * w + k] > v[n * w + j] ? k : j;
            }
            from = to = -1;
            int before = 0, behind = 0;                   // the scores of the flanks, without the units
            for (int i = n; i > 0 || from < 0;) {
                if (i == right && to < 0) {
                    to = j;
                }
                if (i == left && from < 0) {
                    from = j;
                }
                final int row = i * w, x = v[row + j], q = i > 0 ? unit[i - 1] : 0;
                final boolean units = q > 0 && i - q >= first[i - 1];
                int score = 0;
                if (i > 0 && j > 0 && x == v[row - w + j - 1] + like(i, j)) {
                    score = like(i, j);
                    i--;
                    j--;
                } else if (units && x == v[row - q * w + j] + q * MATCH + UNIT) {
                    i -= q;
                } else if (units && j >= q && x == v[row + j - q] + more(i, j, q)) {
                    j -= q;
                } else if (i > 0 && x == v[row - w + j] + GAP) {
                    score = GAP;
                    i--;
                } else {
                    score = GAP;
                    j--;
                }
                if (to < 0 || i >= right) {
                    behind += score;
                } else if (from >= 0 && i < left) {
                    before += score;
                }
            }
            return before >= FLANK_SCORE * left && behind >= FLANK_SCORE * (n - right);
        }

        private int like(int i, int j) {
            return here[i - 1] >= 0 && here[i - 1] == there[j - 1] ? MATCH : MISMATCH;
        }

        /** What a unit more before {@code j} costs, if it is like the last one before {@code i}. */
        private int more(int i, int j, int q) {
            int cost = UNIT;
            for (int k = 1; k <= q; k++) {
                cost += here[i - k] >= 0 && here[i - k] == there[j - k] ? 0 : MISMATCH;
            }
            return cost;
        }

        /** Whether what was found consists of the motif. */
        private boolean fits() {
            final int length = to - from;
            if (length < 2 * p) {
                return true;
            }
            int[] x = new int[p], y = new int[p];
            for (int i = from; i < to; i++) {
                for (int k = 0; k < p; k++) {
                    y[k] = Math.max(x[(k + p - 1) % p] + (motif[k] == there[i] ? 1 : -1), x[k] - 1);
                }
                for (int k = 0; k < 2 * p; k++) {
                    y[k % p] = Math.max(y[k % p], y[(k + p - 1) % p] - 1);
                }
                final int[] t = x;
                x = y;
                y = t;
            }
            return Arrays.stream(x).max().getAsInt() >= FITS * length;
        }
    }

    // ── output ──────────────────────────────────────────────────────────────

    private void line(StringBuilder b, Row r, int id, String repeat) {
        final Microsatellites.Locus l = r.locus;
        b.append(clean(genomes[r.genome])).append('\t').append(clean(records[r.record]))
                .append('\t').append(l.start() + 1).append('\t').append(l.end()).append('\t').append(l.length())
                .append('\t').append(l.motif().length()).append('\t').append(l.motif()).append('\t').append(Microsatellites.classOf(l.motif()));
        MicrosatelliteTable.decimal(b.append('\t'), r.units(l.length()));
        MicrosatelliteTable.decimal(b.append('\t'), l.purity());
        b.append('\t').append(id == 0 ? "" : id).append('\t').append(clean(repeat));
        final long[] alleles = r.lengths();
        b.append('\t').append(r.known()).append('\t').append(alleles.length);
        MicrosatelliteTable.decimal(b.append('\t'), r.units(alleles[0]));
        MicrosatelliteTable.decimal(b.append('\t'), r.units(alleles[alleles.length - 1]));
        for (int g = 0; g < genomes.length; g++) {
            b.append('\t');
            if (r.from[g] < 0) {
                b.append('?');
            } else {
                MicrosatelliteTable.decimal(b, r.units(r.to[g] - r.from[g]));
            }
        }
        for (int g = 0; g < genomes.length; g++) {
            site(b.append('\t'), r.from[g], r.to[g]);
        }
    }

    /** {@code name:start-stop}, or the last base before the place as {@code name:pos} if there is not one base of the locus. */
    private void site(StringBuilder b, long from, long to) {
        if (from < 0) {
            b.append('-');
            return;
        }
        final int record = store.segmentOf(Math.min(from, store.length() - 1));
        final long base = store.segmentStart(record);
        b.append(clean(records[record])).append(':');
        if (from == to) {
            b.append(from - base);
        } else {
            b.append(from - base + 1).append('-').append(to - base);
        }
    }

    private static String clean(String s) {
        return s.replace('\t', ' ');
    }

    private String summary(List<Row> rows) {
        final int[] all = new int[Microsatellites.UNITS + 1], differ = new int[all.length];
        int everywhere = 0;
        for (Row r : rows) {
            final int p = r.locus.motif().length(), d = r.lengths().length > 1 ? 1 : 0;
            all[p]++;
            all[0]++;
            differ[p] += d;
            differ[0] += d;
            everywhere += r.known() == genomes.length ? 1 : 0;
        }
        final StringBuilder b = new StringBuilder();
        for (int p = 1; p < all.length; p++) {
            b.append(p == 1 ? "" : " / ").append(differ[p]).append(" of ").append(all[p]);
        }
        return String.format(Locale.ROOT, "Microsatellites with a place in two genomes or more: %d, in all %d: %d; the length differs in %d (%.1f%%); units of 1-6 bp: %s",
                all[0], genomes.length, everywhere, differ[0], 100.0 * differ[0] / all[0], b);
    }
}
