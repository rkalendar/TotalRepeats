import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;

/**
 * The repeat blocks of one record in the formats of genome browsers: GFF3 ({@code -gff3}) and
 * BED ({@code -bed}). The same blocks as in the annotation table, whose {@code .gff} is a table
 * of its own and not GFF3, but in the order of their position, as browsers and indexers want them.
 *
 * <p>Every family is called {@code family_<ClusterID>}, as in the {@code -msa} output, or by
 * the identifier of its library entry. STR and UCRP blocks have no strand: the {@code +} of the annotation table
 * says nothing about them.
 */
final class BrowserTracks {

    static final String GFF3_SUFFIX = ".gff3";
    static final String BED_SUFFIX = ".bed";

    private static final int STR = 1;
    private static final int UCRP = 2;

    /** Colours of the figure: the STR track, forward and reverse copies; grey where the strand is unknown. */
    private static final String GREEN = "0,102,0";
    private static final String BLUE = "0,0,255";
    private static final String RED = "255,0,0";
    private static final String GREY = "102,102,102";

    private final String seqid;
    private final int length;
    private final int[] refclust;
    private final String[] refsname;
    private final List<Block> blocks = new ArrayList<>();

    /** A block, 0-based, {@code end} exclusive; {@code strand} is '.' where it is unknown. */
    private record Block(int start, int end, int id, char strand) {
    }

    /** @param clusters the rows of the annotation table: start, length, start, length ... by ClusterID */
    BrowserTracks(String seqid, int length, List<int[]> clusters, int[] refclust, String[] refsname) {
        this.seqid = seqid;
        this.length = length;
        this.refclust = refclust;
        this.refsname = refsname;
        for (int c = 0; c < clusters.size(); c++) {
            final int[] z = clusters.get(c);
            for (int j = 0; j + 1 < z.length; j += 2) {
                final char strand = (c + 1 <= UCRP) ? '.' : (z[j + 1] < 0) ? '-' : '+';
                blocks.add(new Block(z[j], z[j] + Math.abs(z[j + 1]), c + 1, strand));
            }
        }
        blocks.sort(Comparator.comparingInt(Block::start).thenComparingInt(Block::end).thenComparingInt(Block::id));
    }

    void writeGff3(String base) throws IOException {
        try (BufferedWriter w = open(base + GFF3_SUFFIX, "GFF3")) {
            w.write("##gff-version 3\n");
            w.write("#TotalRepeats " + TotalRepeats.VERSION + "\n");
            final String id = escape(seqid, ".:^*$@!+_?-|");
            if (length > 0) {
                w.write("##sequence-region " + id + " 1 " + length + "\n");
            }
            for (Block b : blocks) {
                w.write(id + "\tTotalRepeats\t" + (b.id() == STR ? "tandem_repeat" : "repeat_region")
                        + "\t" + (b.start() + 1) + "\t" + b.end() + "\t.\t" + b.strand() + "\t.\t" + attributes(b.id()) + "\n");
            }
        }
    }

    void writeBed(String base) throws IOException {
        try (BufferedWriter w = open(base + BED_SUFFIX, "BED")) {
            final String chrom = seqid.replaceAll("\\s", "_");
            for (Block b : blocks) {
                w.write(chrom + "\t" + b.start() + "\t" + b.end() + "\t" + nameOf(b.id())
                        + "\t0\t" + b.strand() + "\t" + b.start() + "\t" + b.end() + "\t" + colour(b) + "\n");
            }
        }
    }

    private static BufferedWriter open(String file, String format) throws IOException {
        System.out.println("Saving " + format + " file: " + file);
        return Files.newBufferedWriter(Path.of(file), StandardCharsets.UTF_8);
    }

    private String attributes(int id) {
        final String name = "Name=" + escape(nameOf(id), ".:^*$@!+_?-|/#()[]{}<>'\"~");
        if (id <= UCRP) {
            return name + ";class=" + nameOf(id);
        }
        return name + ";class=CRP;cluster=" + id;
    }

    private String nameOf(int id) {
        if (id == STR) {
            return "STR";
        }
        if (id == UCRP) {
            return "UCRP";
        }
        if (refclust != null && id < refclust.length && refclust[id] > 0) {
            final String name = refsname[refclust[id] - 1].strip().split("\\s+", 2)[0];
            if (!name.isEmpty()) {
                return name;
            }
        }
        return "family_" + id;
    }

    private static String colour(Block b) {
        return (b.id() == STR) ? GREEN : (b.strand() == '+') ? BLUE : (b.strand() == '-') ? RED : GREY;
    }

    /** Percent-encodes, byte by byte in UTF-8, what is neither a letter, a digit nor in {@code plain}. */
    private static String escape(String s, String plain) {
        final StringBuilder b = new StringBuilder(s.length());
        for (byte x : s.getBytes(StandardCharsets.UTF_8)) {
            final char c = (char) (x & 0xFF);
            if ((c >= '0' && c <= '9') || (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || plain.indexOf(c) >= 0) {
                b.append(c);
            } else {
                b.append(String.format(Locale.ROOT, "%%%02X", (int) c));
            }
        }
        return b.toString();
    }
}
