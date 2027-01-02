import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Objects;
import java.util.TreeMap;
import java.util.stream.IntStream;
import java.util.stream.Stream;

/**
 * The repeats that one genome has at a place where another genome has nothing ({@code -insertions}).
 *
 * <p>{@link GenomeAnchors} gives for every two genomes the sequence that they have in common, in
 * order. Where the anchors on both sides of a stretch stand farther apart in one genome than in
 * the other, by the minimum block length or more, the sequence in the other genome is aligned
 * with both ends of the stretch. That gives the piece that is missing, to the base, and the direct
 * repeat at its ends: a transposon duplicates a few bases of its target. A piece is listed when at
 * least half of it is repeats, and each is looked up in all genomes.
 *
 * <p>Only the order of the two genomes is compared, not their ancestor: a piece that one of them
 * lacks may have been inserted in the one or lost by the other.
 */
final class RepeatInsertions {

    /** File suffix; also used to keep a folder run from taking the table for input. */
    static final String SUFFIX = "_insertions.tsv";

    static final String HEADER = "ID\tGenome\tSeqid\tStart\tStop\tLength\tClusterID\tRepeat\tStrand"
            + "\tRepeatPercent\tFamilies\tEnds\tDirectRepeat\tTSD\tPresent\tAbsent\tUnknown";

    static final char PRESENT = '1';
    static final char ABSENT = '0';
    static final char UNKNOWN = '?';

    /** Direct repeats of these lengths are written out as target site duplications. */
    static final int TSD_MIN = 2;
    static final int TSD_MAX = 30;

    /** A listed piece consists of repeats at least by this share. */
    private static final double REPEATS = 0.5;

    /** The sequence between two anchors around a piece, in the genome without it, is aligned up to this length. */
    private static final int MAX_SITE = 5000;

    /** The least score of that alignment per base; 1 is identity, unrelated sequences get less than 0. */
    private static final double SITE_SCORE = 0.4;

    /** The ends of a piece are exact if so many bases on both sides of it are alike in the two genomes, by the share below. */
    private static final int FLANK = 20;
    private static final double FLANK_ALIKE = 0.8;

    /** More N in a row are a gap of the assembly, and nothing is said about a place that has one. */
    private static final int MAX_N = 10;

    /** Letters at the two ends of a piece that tell it from another element at the same place. */
    private static final int ENDS = 300;

    /** Genomes up to this length are compared in pairs at the same time, each pair by one thread; bp. */
    private static final long SMALL_GENOME = 50_000_000;

    private static final Comparator<Piece> BETTER = Comparator.comparing(Piece::exact).thenComparingDouble(Piece::score);

    private static final int WORST = Integer.MIN_VALUE / 2;

    private final SeqStore store;
    private final int[] recordGenome;
    private final String[] genomes;
    private final String[] records;
    private final int[] refclust;
    private final String[] refsname;
    private final int minLength;
    private final boolean parallel;

    /** All blocks but the STRs by their position, and the greatest end up to each. */
    private final List<Block> blocks = new ArrayList<>();
    private long[] ends;

    /** The common sequence of every two genomes, [of][with]. */
    private Common[][] common;
    private int withoutRepeats;

    private record Block(long start, long end, int id, boolean reverse) {
    }

    /**
     * A piece of one genome that another lacks, and the place in the other; {@code score} is that of
     * its alignment per base. The {@code before} letters before the piece are also its last ones,
     * and the {@code after} letters after it its first ones: a direct repeat. The ends are not
     * {@code exact} where the genomes differ beside them, so that the piece may begin and end elsewhere.
     */
    record Piece(long start, long end, int before, int after, long site, double score, boolean exact) {

        int repeat() {
            return before + after;
        }

        long length() {
            return end - start;
        }
    }

    /** A row of the table: a piece of {@code genome}, the states of all genomes and where each has the piece or its place. */
    static final class Row {

        final int genome;
        final Piece piece;
        final char[] state;
        final long[] from;
        final long[] to;
        int id, family;
        boolean reverse;
        double repeats;
        Map<Integer, Long> families;

        Row(int genome, Piece piece, int genomes) {
            this.genome = genome;
            this.piece = piece;
            state = new char[genomes];
            Arrays.fill(state, UNKNOWN);
            from = new long[genomes];
            to = new long[genomes];
        }

        private void set(int g, char s, long a, long b) {
            state[g] = s;
            from[g] = a;
            to[g] = b;
        }

        int count(char s) {
            int n = 0;
            for (char c : state) {
                n += c == s ? 1 : 0;
            }
            return n;
        }
    }

    /** @param records the names of the records of the store; {@code recordGenome} gives the genome of each */
    RepeatInsertions(SeqStore store, String[] records, int[] recordGenome, String[] genomes,
            int[] refclust, String[] refsname, int minLength, boolean parallel) {
        this.store = store;
        this.records = records;
        this.recordGenome = recordGenome;
        this.genomes = genomes;
        this.refclust = refclust;
        this.refsname = refsname;
        this.minLength = minLength;
        this.parallel = parallel;
    }

    /** Writes the table for {@code clusters}, the rows of the annotation table. */
    void write(String base, List<long[]> clusters) throws IOException {
        final List<Row> rows = rows(clusters);
        final String file = base + SUFFIX;
        System.out.println("Saving insertions: " + file);
        try (BufferedWriter w = Files.newBufferedWriter(Path.of(file), StandardCharsets.UTF_8)) {
            final StringBuilder b = new StringBuilder(HEADER);
            for (String g : genomes) {
                b.append('\t').append(clean(g));
            }
            for (String g : genomes) {
                b.append('\t').append(clean(g)).append(":site");
            }
            w.write(b.append('\n').toString());
            for (Row r : rows) {
                w.write(line(r));
            }
        }
        System.out.println(summary(rows));
    }

    List<Row> rows(List<long[]> clusters) {
        sortBlocks(clusters);
        compareGenomes();
        final List<List<Row>> all = new ArrayList<>();
        withoutRepeats = 0;
        for (int g = 0; g < genomes.length; g++) {
            final List<Row> rows = new ArrayList<>();
            for (Piece p : pieces(g)) {
                final Row r = new Row(g, p, genomes.length);
                if (annotate(r)) {
                    rows.add(r);
                } else {
                    withoutRepeats++;
                }
            }
            lookUp(rows);
            rows.removeIf(r -> r.count(ABSENT) == 0 || isListed(r, all));
            all.add(rows);
        }
        common = null;
        final List<Row> rows = all.stream().flatMap(List::stream).toList();
        IntStream.range(0, rows.size()).forEach(i -> rows.get(i).id = i + 1);
        return rows;
    }

    // ── what two genomes have in common ─────────────────────────────────────

    /** The common sequence of two genomes in the order of the first, and the pieces that the second lacks. */
    private record Common(GenomeAnchors.Step[] steps, List<Piece> pieces) {

        /** The pieces that begin within a fifth of {@code length} of {@code start}. */
        List<Piece> near(long start, long length) {
            int lo = 0, hi = pieces.size();
            while (lo < hi) {
                final int mid = lo + hi >>> 1;
                if (pieces.get(mid).start < start - length / 5) {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
            while (hi < pieces.size() && pieces.get(hi).start <= start + length / 5) {
                hi++;
            }
            return pieces.subList(lo, hi);
        }
    }

    private void compareGenomes() {
        final int n = genomes.length;
        final long[] length = new long[n];
        for (int r = 0; r < recordGenome.length; r++) {
            length[recordGenome[r]] += store.segment(r).length();
        }
        final boolean small = Arrays.stream(length).max().orElse(0) <= SMALL_GENOME;
        final boolean pairs = parallel && small && n > 2;
        final GenomeAnchors anchors = new GenomeAnchors(store, recordGenome, n, parallel);
        common = new Common[n][n];
        IntStream r = IntStream.range(0, n * n).filter(i -> i / n < i % n);
        (pairs ? r.parallel() : r).forEach(i -> compare(anchors, i / n, i % n));
    }

    private void compare(GenomeAnchors anchors, int x, int y) {
        final List<List<GenomeAnchors.Run>> chains = anchors.chains(x, y);
        final List<GenomeAnchors.Run[]> gaps = new ArrayList<>();
        for (List<GenomeAnchors.Run> chain : chains) {
            GenomeAnchors.Run before = null;
            for (GenomeAnchors.Run r : chain) {
                if (before != null && Math.abs(shift(before, r)) >= minLength) {
                    gaps.add(new GenomeAnchors.Run[]{before, r});
                }
                before = r;
            }
        }
        final Piece[] found = new Piece[gaps.size()];
        IntStream r = IntStream.range(0, found.length);
        (parallel ? r.parallel() : r).forEach(i -> found[i] = piece(gaps.get(i)[0], gaps.get(i)[1]));
        final List<Piece> inX = new ArrayList<>(), inY = new ArrayList<>();
        for (int i = 0; i < found.length; i++) {
            if (found[i] != null) {
                (shift(gaps.get(i)[0], gaps.get(i)[1]) > 0 ? inX : inY).add(found[i]);
            }
        }
        inX.sort(Comparator.comparingLong(Piece::start));
        inY.sort(Comparator.comparingLong(Piece::start));
        common[x][y] = new Common(GenomeAnchors.steps(chains, false), inX);
        common[y][x] = new Common(GenomeAnchors.steps(chains, true), inY);
    }

    /** How much more sequence genome x has between two runs than genome y. */
    private static long shift(GenomeAnchors.Run p, GenomeAnchors.Run q) {
        return q.x1 - p.x2 - Math.abs(q.y1 - p.y2);
    }

    /** The piece between two runs that only one of the genomes has; null if the rest is not alike. */
    private Piece piece(GenomeAnchors.Run p, GenomeAnchors.Run q) {
        final long x = p.x2, toX = q.x1 + GenomeAnchors.K;
        final long y = Math.min(p.y2, q.y1), toY = Math.max(p.y2, q.y1) + GenomeAnchors.K;
        final Piece r = shift(p, q) > 0 ? align(x, toX, y, toY, p.reverse) : align(y, toY, x, toX, p.reverse);
        return r == null || r.length() < minLength ? null : r;
    }

    /**
     * Aligns the whole of a site with a beginning and an end of a longer stretch of another genome;
     * what is left of the stretch is the piece that the site lacks. If several divisions of the site
     * are equally good, there is a direct repeat at both ends of the piece, which is then placed after the first
     * copy and ends with the second.
     *
     * @return null if the two are not alike, or if the site has a gap
     */
    private Piece align(long from, long to, long siteFrom, long siteTo, boolean reverse) {
        final long n = siteTo - siteFrom;
        if (n > MAX_SITE || hasGap(siteFrom, siteTo)) {
            return null;
        }
        final int length = (int) (to - from), site = (int) n;
        final Letters s = letters(from, to, false), t = letters(siteFrom, siteTo, reverse);
        final int[][] left = prefixes(s, t, length, site, false), right = prefixes(s, t, length, site, true);
        int best = WORST, last = 0;
        boolean on = false;
        for (int p = 0; p <= site; p++) {
            final int score = left[0][p] + right[0][site - p];
            if (score > best) {
                best = score;
                last = p;
                on = true;
            } else if (on && score == best) {
                last = p;
            } else {
                on = false;
            }
        }
        final int begin = left[1][last], end = length - right[1][site - last];
        if (best < SITE_SCORE * site || begin >= end) {
            return null;
        }
        final int before = alike(s, begin - 1, end - 1, -1, end - begin), after = alike(s, begin, end, 1, end - begin - before);
        return new Piece(from + begin, from + end, before, after,
                reverse ? siteTo - last : siteFrom + last, (double) best / site,
                isAlike(s, begin - 1, t, last - 1, -1) && isAlike(s, end, t, last, 1));
    }

    /** Whether the letters from i on in s are those from j on in t in the main. */
    private static boolean isAlike(Letters s, int i, Letters t, int j, int step) {
        int same = 0;
        for (int k = 0; k < FLANK; k++) {
            final int c = s.at(i + k * step);
            same += c >= 0 && c == t.at(j + k * step) ? 1 : 0;
        }
        return same >= FLANK_ALIKE * FLANK;
    }

    /** How far the letters from i and from j on are the same, but for a few. */
    private static int alike(Letters s, int i, int j, int step, int most) {
        int best = 0, at = 0;
        for (int n = 0, score = 0; n < most && score > best - 20; n++) {
            final int c = s.at(i + n * step);
            score += c >= 0 && c == s.at(j + n * step) ? 1 : -3;
            if (score > best) {
                best = score;
                at = n + 1;
            }
        }
        return at;
    }

    private interface Letters {

        /** 0 to 3, or -1. The letters go on before 0, as far as the record does. */
        int at(int i);
    }

    private Letters letters(long from, long to, boolean reverse) {
        final int r = store.segmentOf(from);
        final String s = store.segment(r);
        final int a = (int) (from - store.segmentStart(r)), z = (int) (to - store.segmentStart(r)) - 1;
        return reverse ? i -> {
            final int c = code(s, z - i);
            return c < 0 ? c : 3 - c;
        } : i -> code(s, a + i);
    }

    private static int code(String s, int i) {
        return i < 0 || i >= s.length() ? -1 : GenomeAnchors.code(s.charAt(i));
    }

    /**
     * For every p the best score of the first p letters of the site with a beginning of the stretch,
     * and the length of that beginning; with {@code back} the last p letters and an end. A match
     * counts 1, a mismatch -1 and each letter of a gap -2.
     */
    private static int[][] prefixes(Letters s, Letters t, int length, int site, boolean back) {
        final int w = 16 + site / 16, n = 2 * w + 1;       // the band: gaps of up to w letters in all
        final int[] row = new int[n + 1], best = new int[site + 1], at = new int[site + 1];
        Arrays.fill(row, WORST);
        for (int d = w; d < n; d++) {
            row[d] = -2 * (d - w);
        }
        for (int p = 1; p <= site; p++) {
            final int c = t.at(back ? site - p : p - 1);
            int top = WORST, place = w, before = WORST;
            for (int d = Math.max(0, w - p); d < n && p + d - w <= length; d++) {
                final int i = p + d - w;
                int v = Math.max(row[d + 1], before) - 2;
                if (i > 0) {
                    final int l = s.at(back ? length - i : i - 1);
                    v = Math.max(v, row[d] + (l >= 0 && l == c ? 1 : -1));
                }
                row[d] = before = v;
                if (v > top || v == top && Math.abs(d - w) < Math.abs(place - w)) {
                    top = v;
                    place = d;
                }
            }
            best[p] = top;
            at[p] = p + place - w;
        }
        return new int[][]{best, at};
    }

    private boolean hasGap(long from, long to) {
        final Letters s = letters(from, to, false);
        for (int i = 0, n = 0; i < to - from; i++) {
            n = s.at(i) < 0 ? n + 1 : 0;
            if (n > MAX_N) {
                return true;
            }
        }
        return false;
    }

    // ── pieces in all genomes ───────────────────────────────────────────────

    /** The pieces of one genome that any other lacks, each once. */
    private List<Piece> pieces(int genome) {
        final List<Piece> all = new ArrayList<>(Arrays.stream(common[genome]).filter(Objects::nonNull)
                .map(Common::pieces).flatMap(Collection::stream).toList());
        all.sort(Comparator.comparingLong(Piece::start).thenComparingLong(Piece::end)
                .thenComparing(BETTER.reversed()));
        final List<Piece> kept = new ArrayList<>();
        for (Piece p : all) {
            int i = kept.size() - 1;
            while (i >= 0 && !isSame(kept.get(i), p.start, p.end) && p.start - kept.get(i).start < p.length()) {
                i--;
            }
            if (i < 0 || !isSame(kept.get(i), p.start, p.end)) {
                kept.add(p);
            } else if (BETTER.compare(p, kept.get(i)) > 0) {
                kept.set(i, p);
            }
        }
        kept.sort(Comparator.comparingLong(Piece::start).thenComparingLong(Piece::end));
        return kept;
    }

    /** Whether the stretch is the piece, but for a fifth of its length. */
    private static boolean isSame(Piece p, long start, long end) {
        return Math.min(p.end, end) - Math.max(p.start, start) >= 0.8 * Math.max(p.length(), end - start);
    }

    private void lookUp(List<Row> rows) {
        final Stream<Row> s = parallel ? rows.parallelStream() : rows.stream();
        s.forEach(r -> {
            r.set(r.genome, PRESENT, r.piece.start, r.piece.end);
            for (int g = 0; g < genomes.length; g++) {
                if (g != r.genome) {
                    lookUp(r, g);
                }
            }
        });
    }

    /** Tells from the common sequence on both sides of a piece whether genome {@code g} has it. */
    private void lookUp(Row r, int g) {
        final Common c = common[r.genome][g];
        final long start = r.piece.start, end = r.piece.end;
        for (Piece p : c.near(start, r.piece.length())) {
            if (isSame(p, start, end)) {
                r.set(g, ABSENT, p.site, p.site);
                return;
            }
        }
        final int i = GenomeAnchors.at(c.steps, start - 1);
        int j = Math.max(i, 0);
        while (j < c.steps.length && c.steps[j].h2() <= end && c.steps[j].h1() <= end + MAX_SITE) {
            j++;
        }
        if (i < 0 || j == c.steps.length || c.steps[i].chain() != c.steps[j].chain()) {
            return;
        }
        // the nearest places on both sides that the two genomes have in common
        final GenomeAnchors.Step a = c.steps[i], b = c.steps[j];
        final boolean within = a.h2() > start, into = b.h1() < end;
        final long left = within ? a.h1() : a.h2(), right = into ? b.h2() : b.h1();
        final long p = within ? a.c1() : a.c2(), q = into ? b.c2() : b.c1();
        final boolean reverse = a.reverse();
        final long other = reverse ? p - q : q - p;
        if (start - left > MAX_SITE || right - end > MAX_SITE || b.reverse() != reverse) {
            return;
        }
        final long more = right - left - other;             // than genome g has there
        // small gaps add up over the distance between the two places
        final long around = start - left + right - end;
        final long tolerance = Math.min(r.piece.length() / 3, Math.max(GenomeAnchors.DRIFT, Math.max(r.piece.length() / 10, around / 20)));
        if (Math.abs(more) <= tolerance) {
            final long from = reverse ? p - (start - left) : p + (start - left);
            final long to = reverse ? q + (right - end) : q - (right - end);
            if ((reverse ? from - to : to - from) > 0 && isThere(r.piece, Math.min(from, to), Math.max(from, to), reverse)) {
                r.set(g, PRESENT, Math.min(from, to), Math.max(from, to));
            }
        } else if (Math.abs(more - r.piece.length()) <= tolerance) {
            // k-mers on both sides may overlap in a genome without the piece: take in some letters more
            final int k = GenomeAnchors.K;
            final long wideL = Math.max(a.h1(), left - k), wideR = Math.min(b.h2(), right + k);
            final long wp = reverse ? p + (left - wideL) : p - (left - wideL), wq = reverse ? q - (wideR - right) : q + (wideR - right);
            final Piece there = align(wideL, wideR, Math.min(wp, wq), Math.max(wp, wq), reverse);
            if (there != null && isSame(there, start, end)) {
                r.set(g, ABSENT, there.site, there.site);
            }
        }
    }

    /** Whether a stretch as long as the piece begins or ends like it; another element may be at the same place. */
    private boolean isThere(Piece p, long from, long to, boolean reverse) {
        final int n = (int) Math.min(ENDS, Math.min(p.length(), to - from)), length = (int) p.length();
        final Letters s = letters(p.start, p.end, false);
        final Letters first = reverse ? letters(to - n, to, true) : letters(from, from + n, false);
        final Letters last = reverse ? letters(from, from + n, true) : letters(to - n, to, false);
        return prefixes(s, first, length, n, false)[0][n] >= SITE_SCORE * n || prefixes(s, last, length, n, true)[0][n] >= SITE_SCORE * n;
    }

    /** Whether an earlier genome has the piece in its list; what is known of this one is added there. */
    private static boolean isListed(Row r, List<List<Row>> earlier) {
        for (int g = 0; g < earlier.size(); g++) {
            if (r.state[g] != PRESENT) {
                continue;
            }
            final List<Row> rows = earlier.get(g);
            final long reach = r.piece.length() / 5;
            for (int i = firstAt(rows, r.from[g] - reach); i < rows.size() && rows.get(i).piece.start <= r.from[g] + reach; i++) {
                final Row q = rows.get(i);
                if (isSame(q.piece, r.from[g], r.to[g])) {
                    for (int o = 0; o < r.state.length; o++) {
                        if (q.state[o] == UNKNOWN && r.state[o] != UNKNOWN) {
                            q.set(o, r.state[o], r.from[o], r.to[o]);
                        }
                    }
                    return true;
                }
            }
        }
        return false;
    }

    /** The first row that begins at {@code pos} or later. */
    private static int firstAt(List<Row> rows, long pos) {
        int lo = 0, hi = rows.size();
        while (lo < hi) {
            final int mid = lo + hi >>> 1;
            if (rows.get(mid).piece.start < pos) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        return lo;
    }

    // ── repeats ─────────────────────────────────────────────────────────────

    private void sortBlocks(List<long[]> clusters) {
        blocks.clear();
        for (int c = 1; c < clusters.size(); c++) {            // 0 = STR
            final long[] z = clusters.get(c);
            for (int j = 0; z != null && j + 1 < z.length; j += 2) {
                blocks.add(new Block(z[j], z[j] + Math.abs(z[j + 1]), c + 1, z[j + 1] < 0));
            }
        }
        blocks.sort(Comparator.comparingLong(Block::start).thenComparingLong(Block::end).thenComparingInt(Block::id));
        ends = new long[blocks.size()];
        for (int i = 0; i < ends.length; i++) {
            ends[i] = Math.max(i == 0 ? 0 : ends[i - 1], blocks.get(i).end);
        }
    }

    /** Finds the families in a piece; false if it is not repeats in the main. */
    private boolean annotate(Row r) {
        final long start = r.piece.start, end = r.piece.end;
        int i = Arrays.binarySearch(ends, start);
        while (i > 0 && ends[i - 1] == start) {
            i--;
        }
        final Map<Integer, Long> bp = new TreeMap<>();
        final Map<Integer, Block> longest = new TreeMap<>();
        long covered = 0, upTo = start;
        for (i = i < 0 ? -i - 1 : i; i < ends.length && blocks.get(i).start < end; i++) {
            final Block b = blocks.get(i);
            final long a = Math.max(start, b.start), z = Math.min(end, b.end);
            if (a < z) {
                covered += Math.max(0, z - Math.max(a, upTo));
                upTo = Math.max(upTo, z);
                bp.merge(b.id, z - a, Long::sum);
                longest.merge(b.id, new Block(a, z, b.id, b.reverse), (u, v) -> v.end - v.start > u.end - u.start ? v : u);
            }
        }
        r.repeats = (double) covered / (end - start);
        if (r.repeats < REPEATS) {
            return false;
        }
        r.families = bp;
        for (int id : bp.keySet()) {
            if (r.family == 0 || bp.get(id) > bp.get(r.family)) {
                r.family = id;
            }
        }
        r.reverse = r.family > 2 && longest.get(r.family).reverse;
        return true;
    }

    // ── output ──────────────────────────────────────────────────────────────

    private String line(Row r) {
        final Piece p = r.piece;
        final int record = store.segmentOf(p.start);
        final long base = store.segmentStart(record);
        final StringBuilder b = new StringBuilder(200);
        b.append(r.id).append('\t').append(clean(genomes[r.genome])).append('\t').append(clean(records[record]))
                .append('\t').append(p.start - base + 1).append('\t').append(p.end - base).append('\t').append(p.length())
                .append('\t').append(r.family).append('\t').append(clean(label(r.family))).append('\t').append(r.reverse ? '-' : '+')
                .append('\t').append(String.format(Locale.ROOT, "%.1f", 100 * r.repeats)).append('\t');
        String comma = "";
        for (Map.Entry<Integer, Long> f : r.families.entrySet().stream()
                .sorted(Map.Entry.<Integer, Long>comparingByValue().reversed().thenComparing(Map.Entry.comparingByKey())).toList()) {
            b.append(comma).append(f.getKey()).append(':').append(f.getValue());
            comma = ",";
        }
        b.append('\t').append(p.exact ? "exact" : "near").append('\t').append(p.repeat()).append('\t').append(duplication(p));
        for (char s : new char[]{PRESENT, ABSENT, UNKNOWN}) {
            b.append('\t').append(r.count(s));
        }
        for (char s : r.state) {
            b.append('\t').append(s);
        }
        for (int g = 0; g < genomes.length; g++) {
            b.append('\t').append(site(r, g));
        }
        return b.append('\n').toString();
    }

    /** The direct repeat at the exact ends of a piece, if it has the length of a target site duplication. */
    private String duplication(Piece p) {
        if (!p.exact || p.repeat() < TSD_MIN || p.repeat() > TSD_MAX) {
            return "-";
        }
        final int record = store.segmentOf(p.start);
        final int at = (int) (p.end - store.segmentStart(record));
        return store.segment(record).substring(at - p.before, at + p.after).toUpperCase(Locale.ROOT);
    }

    /** Where a genome has the piece, as {@code name:start-stop}, or the last base before its place, as {@code name:pos}. */
    private String site(Row r, int g) {
        if (r.state[g] == UNKNOWN) {
            return "-";
        }
        final int record = store.segmentOf(Math.min(r.from[g], store.length() - 1));
        final long base = store.segmentStart(record);
        final String name = clean(records[record]) + ":";
        return r.state[g] == ABSENT ? name + (r.from[g] - base) : name + (r.from[g] - base + 1) + "-" + (r.to[g] - base);
    }

    private String label(int id) {
        if (id == 2) {
            return "UCRP";
        }
        if (refclust != null && id < refclust.length && refclust[id] > 0 && refsname != null) {
            return refclust[id] + ":" + refsname[refclust[id] - 1];
        }
        return "CRP";
    }

    private static String clean(String s) {
        return s.replace('\t', ' ');
    }

    String summary(List<Row> rows) {
        final long bp = rows.stream().mapToLong(r -> r.piece.length()).sum();
        final long families = rows.stream().filter(r -> r.family > 2).mapToInt(r -> r.family).distinct().count();
        final long tsd = rows.stream().filter(r -> r.piece.exact && r.piece.repeat() >= 4 && r.piece.repeat() <= TSD_MAX).count();
        final long open = rows.stream().filter(r -> r.count(UNKNOWN) > 0).count();
        final StringBuilder b = new StringBuilder();
        b.append("Repeats that at least one genome lacks: ").append(rows.size()).append(" (").append(bp).append(" bp, ")
                .append(families).append(" families); with a target site duplication of 4-").append(TSD_MAX).append(" bp: ").append(tsd);
        if (genomes.length > 2) {
            b.append("; unknown in some genome: ").append(open);
        }
        for (int g = 0; g < genomes.length; g++) {
            int has = 0, lacks = 0;
            for (Row r : rows) {
                has += r.state[g] == PRESENT ? 1 : 0;
                lacks += r.state[g] == ABSENT ? 1 : 0;
            }
            b.append("\n  ").append(genomes[g]).append(": has ").append(has).append(", lacks ").append(lacks);
        }
        return b.append("\nMissing stretches that are not repeats, not listed: ").append(withoutRepeats).toString();
    }
}
