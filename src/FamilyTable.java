import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import java.util.concurrent.ConcurrentLinkedQueue;
import java.util.function.IntConsumer;
import java.util.stream.IntStream;

/**
 * The family table: one row per repeat family with its copies, length, share of the sequence
 * and, when the family stands in tandem, the length of the unit ({@link TandemUnit}).
 *
 * <p>Built from the rows of the annotation table and written next to it as
 * {@code <report>.families.tsv}. The first two rows are the {@code STR} and {@code UCRP}
 * blocks taken together; they are not families, so they have no unit.
 */
final class FamilyTable {

    /** File suffix; also used to keep a folder run from taking the table for input. */
    static final String SUFFIX = ".families.tsv";

    static final String HEADER = "ClusterID\tRepeat\tCopies\tTotalBp\tPercentOfSequence"
            + "\tMeanLength\tMedianLength\tLongestLength"
            + "\tTandemBp\tTandemPercent\tUnitLength\tUnitCopies\tHigherOrderLength";

    /** A family of which at least this share stands in tandem is counted as tandem in the summary. */
    private static final double TANDEM_FAMILY = 0.5;

    private static final int STR = 0;
    private static final int UCRP = 1;

    private final SeqStore store;
    private final int[] refclust;
    private final String[] refsname;
    private final long sequenceBp;
    private final boolean parallel;

    /** Working arrays of the threads, 1 MB each. */
    private final ConcurrentLinkedQueue<TandemUnit> finders = new ConcurrentLinkedQueue<>();

    /** @param gapBp bases of the sequence that are gaps; shares are of the rest, as in the annotation table */
    FamilyTable(SeqStore store, int[] refclust, String[] refsname, long gapBp, boolean parallel) {
        this.store = store;
        this.refclust = refclust;
        this.refsname = refsname;
        this.sequenceBp = store.length() - gapBp;
        this.parallel = parallel;
    }

    /** One row of the table; {@code tandem} is null where tandem arrays are not looked for. */
    record Row(int id, String type, int copies, long bp, long median, long longest, TandemUnit.Found tandem) {

        /** Whether most of the family stands in tandem. */
        boolean isTandem() {
            return tandem != null && tandem.unit() > 0 && tandem.bp() >= TANDEM_FAMILY * bp;
        }
    }

    /** Writes the table of {@code clusters}, the rows of the annotation table, and returns its rows. */
    List<Row> write(String base, List<long[]> clusters) throws IOException {
        final String file = base + SUFFIX;
        final List<Row> rows = rows(clusters);
        try (BufferedWriter w = Files.newBufferedWriter(Path.of(file), StandardCharsets.UTF_8)) {
            w.write(HEADER + "\n");
            for (Row r : rows) {
                w.write(line(r));
            }
        }
        System.out.println("Saving family table: " + file);
        System.out.println(summary(rows));
        return rows;
    }

    /** The rows in the order of the ClusterID; a cluster without blocks has none. */
    List<Row> rows(List<long[]> clusters) {
        final Row[] rows = new Row[clusters.size()];
        final IntConsumer step = c -> rows[c] = (clusters.get(c).length > 1) ? row(c, clusters.get(c)) : null;
        if (parallel) {
            SequencesClustering.forEachInTurn(rows.length, step);      // the large families are often next to each other
        } else {
            IntStream.range(0, rows.length).forEach(step);
        }
        return Arrays.stream(rows).filter(Objects::nonNull).toList();
    }

    private Row row(int c, long[] z) {
        final long[] length = new long[z.length / 2];
        long bp = 0;
        for (int i = 0; i < length.length; i++) {
            length[i] = Math.abs(z[2 * i + 1]);
            bp += length[i];
        }
        Arrays.sort(length);
        final int n = length.length;
        final long median = (length[(n - 1) / 2] + length[n / 2]) / 2;
        return new Row(c + 1, typeOf(c + 1), n, bp, median, length[n - 1],
                (c == STR) ? null : (c == UCRP) ? unclustered(z) : family(z));
    }

    private TandemUnit.Found family(long[] z) {
        final TandemUnit t = borrow();
        final TandemUnit.Found found = t.find(z);
        finders.add(t);
        return found;
    }

    /** Unclustered blocks have nothing in common: each is looked at alone, and there is no common unit. */
    private TandemUnit.Found unclustered(long[] z) {
        final IntStream blocks = IntStream.range(0, z.length / 2);
        final long[] bp = new long[z.length / 2];
        (parallel ? blocks.parallel() : blocks).forEach(i -> {
            final TandemUnit t = borrow();
            bp[i] = t.find(z, 2 * i, 2 * i + 2).bp();
            finders.add(t);
        });
        return new TandemUnit.Found(0, 0, (int) Arrays.stream(bp).filter(b -> b > 0).count(),
                Arrays.stream(bp).sum());
    }

    private TandemUnit borrow() {
        final TandemUnit t = finders.poll();
        return (t != null) ? t : new TandemUnit(store);
    }

    /** The name the annotation table gives the cluster. */
    private String typeOf(int id) {
        if (id == STR + 1) {
            return "STR";
        }
        if (id == UCRP + 1) {
            return "UCRP";
        }
        if (refclust != null && id < refclust.length && refclust[id] > 0) {
            return refclust[id] + ":" + refsname[refclust[id] - 1];
        }
        return "CRP";
    }

    private String line(Row r) {
        final StringBuilder s = new StringBuilder();
        s.append(r.id()).append('\t').append(r.type()).append('\t').append(r.copies()).append('\t').append(r.bp())
                .append('\t').append(decimal("%.4f", percent(r.bp(), sequenceBp)))
                .append('\t').append(decimal("%.1f", (double) r.bp() / r.copies()))
                .append('\t').append(r.median()).append('\t').append(r.longest());
        final TandemUnit.Found t = r.tandem();
        if (t == null) {
            return s.append("\t-\t-\t-\t-\t-\n").toString();
        }
        s.append('\t').append(t.bp()).append('\t').append(decimal("%.2f", percent(t.bp(), r.bp())));
        if (t.unit() == 0) {
            return s.append("\t-\t-\t-\n").toString();
        }
        return s.append('\t').append(t.unit()).append('\t').append(decimal("%.1f", (double) t.bp() / t.unit()))
                .append('\t').append(t.higherOrder() > 0 ? String.valueOf(t.higherOrder()) : "-").append('\n').toString();
    }

    /** The line for the console: how much of the sequence is tandem families, and the largest of them. */
    private String summary(List<Row> rows) {
        int families = 0;
        int tandem = 0;
        long bp = 0;
        Row largest = null;
        for (Row r : rows) {
            if (r.id() <= UCRP + 1) {
                continue;
            }
            families++;
            if (r.isTandem()) {
                tandem++;
                bp += r.bp();
                if (largest == null || r.bp() > largest.bp()) {
                    largest = r;
                }
            }
        }
        String s = "Repeat families: " + families + "; tandem: " + tandem;
        if (largest != null) {
            s += " (" + decimal("%.2f", percent(bp, sequenceBp)) + "% of the sequence), the largest is family "
                    + largest.id() + ": " + largest.bp() + " bp, unit " + largest.tandem().unit() + " bp";
        }
        return s;
    }

    private static double percent(double part, double whole) {
        return (whole > 0) ? 100 * part / whole : 0;
    }

    /** With a decimal point in every locale: the table is read by programs. */
    private static String decimal(String format, double v) {
        return String.format(Locale.ROOT, format, v);
    }
}
