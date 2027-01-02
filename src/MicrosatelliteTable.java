import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.CompletableFuture;

/**
 * The table of {@code -microsat}: one row for every microsatellite of an input file, whatever the number of
 * its records, and the repeat block that it lies in or beside.
 *
 * <p>The records are handed over one by one as the run goes on. Other threads look through them, and the
 * rows are written in the order of the records.
 */
final class MicrosatelliteTable implements AutoCloseable {

    /** File suffix; also used to keep a folder run from taking the table for input. */
    static final String SUFFIX = ".microsat.tsv";

    static final String HEADER = "Seqid\tStart\tStop\tLength\tUnit\tMotif\tClass\tUnits\tPerfectUnits\tPurity\tClusterID\tRepeat";

    /** A repeat block so near to a locus is named as if it held it: a primer would hardly fit in between. */
    static final int NEAR = 100;

    private static final int UCRP = 2;

    private final Microsatellites search;
    private final ArrayDeque<CompletableFuture<Rows>> waiting = new ArrayDeque<>();
    private String file;                                // the one being written
    private BufferedWriter out;
    private final long[] loci = new long[Microsatellites.UNITS + 1];    // in this file, by the length of the unit
    private long locusBp, sequenceBp;

    /** The rows of one record. */
    private record Rows(String text, int[] loci, long locusBp, long sequenceBp) {
    }

    /** A repeat block, 0-based, {@code end} exclusive; {@code last} is the greatest end up to this block. */
    record Block(int start, int end, int id, int last) {
    }

    MicrosatelliteTable(Microsatellites search) {
        this.search = search;
    }

    /**
     * Adds a record. All records of a file must come one after the other.
     *
     * @param base     path of the table without its suffix
     * @param clusters the rows of the annotation table: start, length, start, length ... by ClusterID
     */
    void add(String base, String seqid, String s, List<int[]> clusters, int[] refclust, String[] refsname) throws IOException {
        if (!(base + SUFFIX).equals(file)) {
            finish();
            file = base + SUFFIX;
            out = Files.newBufferedWriter(Path.of(file), StandardCharsets.UTF_8);
            out.write(HEADER + "\n");
        }
        waiting.add(CompletableFuture.supplyAsync(() -> rows(seqid, s, clusters, refclust, refsname)));
        while (!waiting.isEmpty() && waiting.peek().isDone()) {
            write(waiting.poll());
        }
    }

    private void write(CompletableFuture<Rows> done) throws IOException {
        final Rows r = TotalRepeatsSearching.resultOf(done);
        out.write(r.text);
        for (int p = 1; p < loci.length; p++) {
            loci[p] += r.loci[p];
        }
        locusBp += r.locusBp;
        sequenceBp += r.sequenceBp;
    }

    /** Ends the table of the last file. */
    @Override
    public void close() throws IOException {
        finish();
    }

    private void finish() throws IOException {
        if (out == null) {
            return;
        }
        try {
            while (!waiting.isEmpty()) {
                write(waiting.poll());
            }
        } finally {
            waiting.clear();
            out.close();
            out = null;
        }
        System.out.println("Saving microsatellite table: " + file);
        System.out.println(summary());
        file = null;
        Arrays.fill(loci, 0);
        locusBp = sequenceBp = 0;
    }

    private String summary() {
        long all = 0;
        final StringBuilder units = new StringBuilder();
        for (int p = 1; p < loci.length; p++) {
            all += loci[p];
            units.append(p == 1 ? "" : " / ").append(loci[p]);
        }
        final double bp = Math.max(1, sequenceBp);
        return String.format(Locale.ROOT, "Microsatellites: %d, %.1f per Mb, %.2f%% of the sequence; units of 1-6 bp: %s",
                all, all * 1e6 / bp, 100.0 * locusBp / bp, units);
    }

    // ── the rows of one record ──────────────────────────────────────────────

    private Rows rows(String seqid, String s, List<int[]> clusters, int[] refclust, String[] refsname) {
        final List<Microsatellites.Locus> found = search.find(s);
        final List<Block> blocks = blocks(clusters);
        final String name = seqid.replace('\t', ' ');
        final StringBuilder b = new StringBuilder(100 * found.size());
        final int[] count = new int[loci.length];
        long bp = 0;
        int end = 0;                                    // of the loci so far: they may share a few bases
        for (Microsatellites.Locus l : found) {
            final int p = l.motif().length();
            count[p]++;
            bp += Math.max(0, l.end() - Math.max(end, l.start()));
            end = Math.max(end, l.end());
            b.append(name).append('\t').append(l.start() + 1).append('\t').append(l.end()).append('\t').append(l.length())
                    .append('\t').append(p).append('\t').append(l.motif()).append('\t').append(Microsatellites.classOf(l.motif()));
            decimal(b.append('\t'), (double) l.length() / p);
            b.append('\t').append(l.perfect() / p);
            decimal(b.append('\t'), l.purity());
            final int id = beside(blocks, l);
            b.append('\t');
            if (id > 0) {
                b.append(id);
            }
            b.append('\t').append(id == 0 ? "" : typeOf(id, refclust, refsname)).append('\n');
        }
        return new Rows(b.toString(), count, bp, Microsatellites.known(s));
    }

    /** One digit behind the point; quicker than a format. */
    static void decimal(StringBuilder b, double x) {
        final long tenths = Math.round(10 * x);
        b.append(tenths / 10).append('.').append(tenths % 10);
    }

    /** As in the annotation table. */
    static String typeOf(int id, int[] refclust, String[] refsname) {
        if (id == UCRP) {
            return "UCRP";
        }
        if (refclust != null && id < refclust.length && refclust[id] > 0) {
            return refclust[id] + ":" + refsname[refclust[id] - 1];
        }
        return "CRP";
    }

    /** All blocks but the STRs, by their start. */
    static List<Block> blocks(List<int[]> clusters) {
        final List<Block> all = new ArrayList<>();
        for (int c = 1; c < clusters.size(); c++) {
            final int[] z = clusters.get(c);
            for (int j = 0; j + 1 < z.length; j += 2) {
                all.add(new Block(z[j], z[j] + Math.abs(z[j + 1]), c + 1, 0));
            }
        }
        all.sort(Comparator.comparingInt(Block::start).thenComparingInt(Block::end).thenComparingInt(Block::id));
        int last = 0;
        for (int i = 0; i < all.size(); i++) {
            final Block b = all.get(i);
            last = Math.max(last, b.end);
            all.set(i, new Block(b.start, b.end, b.id, last));
        }
        return all;
    }

    /** ClusterID of the block that has most of the locus, or is the nearest one within {@link #NEAR} bases; 0 if there is none. */
    static int beside(List<Block> blocks, Microsatellites.Locus l) {
        int lo = 0, hi = blocks.size();                 // the first block that begins too far behind the locus
        while (lo < hi) {
            final int mid = (lo + hi) >>> 1;
            if (blocks.get(mid).start <= l.end() + NEAR) {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        int id = 0, most = -NEAR - 1;                   // bases in common, or the distance below 0
        for (int i = lo - 1; i >= 0 && blocks.get(i).last >= l.start() - NEAR; i--) {
            final Block b = blocks.get(i);
            final int shared = Math.min(l.end(), b.end) - Math.max(l.start(), b.start);
            if (shared >= most && shared >= -NEAR) {
                most = shared;
                id = b.id;
            }
        }
        return id;
    }
}
