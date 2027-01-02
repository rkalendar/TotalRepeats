import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.IntStream;
import java.util.stream.LongStream;

/**
 * The share of repeats along the sequences ({@code -density}), as bedGraph for genome browsers: one file for every
 * input file, whatever the number of its records.
 *
 * <p>Every record is cut into windows of the same length that follow each other; the last one ends with the record.
 * The value of a window is the percentage of its known bases (a, c, g, t) that lie in a block of the annotation table,
 * STRs included: the lower-case letters of the mask. Blocks that overlap count once. A window without a known base has
 * no line, so that a gap is not taken for a place without repeats.
 *
 * <p>{@code -density=100k/10} also gives files of the same kind for the STRs and for each of the 10 families with most
 * bases. In a combined run a ClusterID means the same family in all files, so the families with most bases in all of them
 * are taken, and every input file has one file for each. Otherwise the ClusterIDs of two records have nothing to do with
 * each other, and every record has files of its own.
 *
 * <p>There is no {@code track} line, because the programs that make bigWig files do not take one.
 */
final class RepeatDensity implements AutoCloseable {

    /** File suffix; see also {@link #isFile}. */
    static final String SUFFIX = ".density.bedgraph";
    static final String STR_SUFFIX = ".density.STR.bedgraph";

    static final int DEFAULT_WINDOW = 100_000;
    static final int LEAST_WINDOW = 100;
    static final int MOST_FAMILIES = 100;               // each is an open file

    private static final Pattern FILE = Pattern.compile(".*\\.density\\.((str|family_\\d+)\\.)?bedgraph");
    private static final Pattern PLAN = Pattern.compile("(?:(\\d{1,10})([km]?)(?:bp?)?)?(?:\\s*[/,:;]\\s*(\\d{1,3}))?", Pattern.CASE_INSENSITIVE);
    private static final int PARALLEL = 1 << 20;        // a record below this length is counted by one thread
    private static final int FIRST_FAMILY = 2;          // row of the annotation table; before it are the STRs and the UCRPs
    private static final int[] NONE = {};

    private final int window;
    private final int families;
    private final boolean strs;
    private int[] shared;                               // the families of a combined run, as rows; null = every record has its own
    private String input;                               // the file whose records are being written
    private String own;                                 // the same for the families: that file or a record of it
    private Track all, str;
    private int[] largest = NONE;                       // the families being written
    private final List<Track> tracks = new ArrayList<>();

    /** What the option asks for: the length of the windows, and of how many families there are files. */
    record Plan(int window, int families) {
    }

    /** @param strs whether STRs were looked for */
    RepeatDensity(Plan plan, boolean strs) {
        this.window = plan.window;
        this.families = plan.families;
        this.strs = strs;
    }

    /** Reads a length such as 50000, 50k or 1m, and behind a slash the number of families; null if it is something else. */
    static Plan plan(String option) {
        final Matcher m = PLAN.matcher(option.trim());
        if (option.isBlank() || !m.matches()) {
            return null;
        }
        long bp = DEFAULT_WINDOW;
        if (m.group(1) != null) {
            bp = Long.parseLong(m.group(1)) * (m.group(2).isEmpty() ? 1 : m.group(2).equalsIgnoreCase("k") ? 1_000 : 1_000_000);
        }
        final int families = (m.group(3) == null) ? 0 : Integer.parseInt(m.group(3));
        return (bp < LEAST_WINDOW || bp > Integer.MAX_VALUE || families > MOST_FAMILIES) ? null : new Plan((int) bp, families);
    }

    /** Whether a file of this name was written here; a folder run does not take it for input. */
    static boolean isFile(String name) {
        return FILE.matcher(name.toLowerCase(Locale.ROOT)).matches();
    }

    /** Takes the families of all records from the rows of a combined run. */
    void share(List<long[]> clusters) {
        shared = largest(clusters.stream().mapToLong(z -> {
            long bp = 0;
            for (int j = 1; j < z.length; j += 2) {
                bp += Math.abs(z[j]);
            }
            return bp;
        }).toArray(), families);
    }

    /** The families with most bases, the largest first, as rows of the annotation table. */
    static int[] largest(long[] bp, int families) {
        return IntStream.range(FIRST_FAMILY, Math.max(FIRST_FAMILY, bp.length)).filter(c -> bp[c] > 0).boxed()
                .sorted(Comparator.comparingLong((Integer c) -> -bp[c])).limit(families).mapToInt(c -> c).toArray();
    }

    private static long[] sizes(List<int[]> clusters) {
        final long[] bp = new long[clusters.size()];
        for (int c = 0; c < bp.length; c++) {
            final int[] z = clusters.get(c);
            for (int j = 1; j < z.length; j += 2) {
                bp[c] += Math.abs(z[j]);
            }
        }
        return bp;
    }

    /**
     * Adds a record. All records of a file must come one after the other.
     *
     * @param input    path of the files without their suffix
     * @param record   the same for what belongs to this record alone
     * @param clusters the rows of the annotation table: start, length, start, length ... by ClusterID
     */
    void add(String input, String record, String seqid, String s, List<int[]> clusters, int[] refclust, String[] refsname) throws IOException {
        if (!input.equals(this.input)) {
            finish();
            this.input = input;
            all = new Track(input + SUFFIX, "");
            if (families > 0) {
                removeOld(input, shared == null ? "_\\d+" : "");
                str = strs ? new Track(input + STR_SUFFIX, "STR") : null;
            }
        }
        final String base = (shared == null) ? record : input;
        if (families > 0 && !base.equals(own)) {
            finishFamilies();
            own = base;
            largest = (shared == null) ? largest(sizes(clusters), families) : shared;
            for (int c : largest) {
                final String type = MicrosatelliteTable.typeOf(c + 1, refclust, refsname);
                tracks.add(new Track(base + ".density.family_" + (c + 1) + ".bedgraph",
                        "family_" + (c + 1) + (type.equals("CRP") ? "" : ", " + type.replace('\t', ' '))));
            }
        }
        final String chrom = seqid.replaceAll("\\s", "_");      // as in the BED file
        final int[] known = known(s, window);
        all.add(chrom, s, known, covered(clusters));
        if (str != null) {
            str.add(chrom, s, known, covered(clusters.subList(0, Math.min(1, clusters.size()))));
        }
        for (int i = 0; i < tracks.size(); i++) {
            tracks.get(i).add(chrom, s, known, covered(clusters.subList(largest[i], largest[i] + 1)));
        }
    }

    /** Removes the family files of an earlier run, which may have had other families. */
    private static void removeOld(String input, String record) throws IOException {
        final Path file = Path.of(input).toAbsolutePath();
        final Pattern old = Pattern.compile(Pattern.quote(file.getFileName().toString()) + record + "\\.density\\.family_\\d+\\.bedgraph");
        try (DirectoryStream<Path> files = Files.newDirectoryStream(file.getParent(), f -> old.matcher(f.getFileName().toString()).matches())) {
            for (Path f : files) {
                Files.delete(f);
            }
        }
        Files.deleteIfExists(Path.of(input + STR_SUFFIX));
    }

    // ── the windows of one record ───────────────────────────────────────────

    /** The bases that lie in any of the blocks: start and end, 0-based, end exclusive, in order and apart from each other. */
    static int[] covered(List<int[]> clusters) {
        int n = 0;
        for (int[] z : clusters) {
            n += z.length / 2;
        }
        final long[] blocks = new long[n];
        n = 0;
        for (int[] z : clusters) {
            for (int j = 0; j + 1 < z.length; j += 2) {
                blocks[n++] = ((long) z[j] << 32) | (z[j] + Math.abs(z[j + 1]));
            }
        }
        Arrays.sort(blocks);
        final int[] all = new int[2 * n];
        int k = 0;
        for (long b : blocks) {
            final int start = (int) (b >>> 32);
            final int end = (int) b;
            if (k > 0 && start <= all[k - 1]) {
                all[k - 1] = Math.max(all[k - 1], end);
            } else {
                all[k++] = start;
                all[k++] = end;
            }
        }
        return Arrays.copyOf(all, k);
    }

    /** The number of known bases in every window of {@code s}. */
    static int[] known(String s, int window) {
        return count(s, new int[]{0, s.length()}, window);
    }

    /** The number of known bases in every window of {@code s} that are covered. */
    static int[] count(String s, int[] covered, int window) {
        final int l = s.length();
        final int[] n = new int[(int) (((long) l + window - 1) / window)];
        final IntStream t = IntStream.range(0, n.length);
        (l >= PARALLEL ? t.parallel() : t).forEach(i -> {
            final int from = i * window;                // the last one begins within the sequence, so there is no overflow
            final int to = (int) Math.min(l, (long) from + window);
            for (int j = firstEndingAfter(covered, from); j < covered.length && covered[j] < to; j += 2) {
                for (int p = Math.max(from, covered[j]), end = Math.min(to, covered[j + 1]); p < end; p++) {
                    n[i] += Microsatellites.code(s, p) < 4 ? 1 : 0;
                }
            }
        });
        return n;
    }

    /** Index of the first stretch that ends behind {@code p}. */
    private static int firstEndingAfter(int[] covered, int p) {
        int lo = 0, hi = covered.length / 2;
        while (lo < hi) {
            final int mid = (lo + hi) >>> 1;
            if (covered[2 * mid + 1] > p) {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        return 2 * lo;
    }

    // ── the files ───────────────────────────────────────────────────────────

    /** Ends the last files. */
    @Override
    public void close() throws IOException {
        finish();
    }

    private void finish() throws IOException {
        if (all != null) {
            all.close();
            System.out.println("Saving repeat density: " + input + SUFFIX);
            System.out.println("Repeat density: " + all.summary());
        }
        if (str != null) {
            str.close();
            System.out.println("Saving density of the STRs: " + input + STR_SUFFIX);
            System.out.println(str.share());
        }
        all = str = null;
        input = null;
        finishFamilies();
    }

    private void finishFamilies() throws IOException {
        if (!tracks.isEmpty()) {
            System.out.println("Saving density of the largest families: " + own + ".density.family_*.bedgraph");
            for (Track t : tracks) {
                t.close();
                System.out.println(t.share());
            }
        }
        tracks.clear();
        own = null;
    }

    /** One file, and what is printed about it. */
    private final class Track implements AutoCloseable {

        private final BufferedWriter out;
        private final String name;
        private final int[] values = new int[10_001];   // windows by their value, in steps of 0.01 %
        private long knownBp, coveredBp;
        private int highest;                            // in such steps, of the windows known at least by half
        private String highestAt;

        Track(String file, String name) throws IOException {
            this.name = name;
            this.out = Files.newBufferedWriter(Path.of(file), StandardCharsets.UTF_8);
        }

        void add(String chrom, String s, int[] known, int[] stretches) throws IOException {
            final int[] covered = count(s, stretches, window);
            final StringBuilder b = new StringBuilder();
            for (int i = 0; i < known.length; i++) {
                if (known[i] == 0) {
                    continue;
                }
                final long start = (long) i * window;
                final long end = Math.min(s.length(), start + window);
                final int value = (int) Math.round(10_000.0 * covered[i] / known[i]);
                b.append(chrom).append('\t').append(start).append('\t').append(end).append('\t').append(value / 100).append('.')
                        .append((char) ('0' + value / 10 % 10)).append((char) ('0' + value % 10)).append('\n');
                out.append(b);
                b.setLength(0);
                values[value]++;
                knownBp += known[i];
                coveredBp += covered[i];
                if (2L * known[i] >= window && (highestAt == null || value > highest)) {
                    highest = value;
                    highestAt = chrom + ":" + (start + 1) + "-" + end;
                }
            }
        }

        @Override
        public void close() throws IOException {
            out.close();
        }

        String summary() {
            final long windows = LongStream.range(0, values.length).map(v -> values[(int) v]).sum();
            long below = 0;
            int median = 0;
            while (median < values.length - 1 && 2 * (below + values[median]) < windows) {
                below += values[median++];
            }
            return String.format(Locale.ROOT, "%d windows of %d bp; mean %.2f%%, median %.2f%%", windows, window, mean(), median / 100.0) + peak();
        }

        /** In short: the median of a family is mostly 0. */
        String share() {
            return String.format(Locale.ROOT, "  %s: mean %.2f%%", name, mean()) + peak();
        }

        private double mean() {
            return 100.0 * coveredBp / Math.max(1, knownBp);
        }

        private String peak() {
            return (highest == 0) ? "" : String.format(Locale.ROOT, ", highest %.2f%% (%s)", highest / 100.0, highestAt);
        }
    }
}
