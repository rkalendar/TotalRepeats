import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/**
 * The {@code -landscape} output: how far the copies of the families have diverged from their
 * consensus ({@link RepeatDivergence}), as a table of the families, a table of the bases of the
 * sequence by divergence, and a figure of the latter.
 *
 * <p>Families that stand in tandem are shown apart: their copies are made by another process,
 * and they are kept alike by it, so their divergence is not their age.
 */
final class RepeatLandscape {

    /** File suffixes; also used to keep a folder run from taking the tables for input. */
    static final String FAMILIES_SUFFIX = ".divergence.tsv";
    static final String LANDSCAPE_SUFFIX = ".landscape.tsv";

    static final String FAMILIES_HEADER = "ClusterID\tRepeat\tCopies\tAligned\tMeasured\tTotalBp\tMeasuredBp"
            + "\tMeanDivergence\tMedianDivergence\tTransitions\tTransversions\tTandem";
    static final String LANDSCAPE_HEADER = "DivergenceFrom\tDivergenceTo\tDispersedBp\tTandemBp"
            + "\tDispersedPercent\tTandemPercent";

    // the colours of the pangenome figure, distinguishable under the common forms of colour blindness
    private static final String DISPERSED = "#0072B2";
    private static final String TANDEM = "#E69F00";
    private static final String GRID = "#DDDDDD";

    private static final int W = 900, H = 520;
    private static final int LEFT = 80, RIGHT = 30, TOP = 100, BOTTOM = 70;
    private static final int BINS = RepeatDivergence.BINS;

    private final long sequenceBp;

    /** @param sequenceBp bases of the sequence without its gaps */
    RepeatLandscape(long sequenceBp) {
        this.sequenceBp = sequenceBp;
    }

    /**
     * Writes the three files.
     *
     * @param title    what the figure is about: the record or the number of them
     * @param table    the rows of the family table
     * @param families their divergences
     */
    void write(String base, String title, List<FamilyTable.Row> table, List<RepeatDivergence.Family> families)
            throws IOException {
        final Map<Integer, FamilyTable.Row> rows = new HashMap<>();
        table.forEach(r -> rows.put(r.id(), r));

        final double[] dispersed = new double[BINS];
        final double[] tandem = new double[BINS];
        double bp = 0;
        double measured = 0;
        double sum = 0;
        try (BufferedWriter w = open(base + FAMILIES_SUFFIX)) {
            w.write(FAMILIES_HEADER + "\n");
            for (RepeatDivergence.Family f : families) {
                final FamilyTable.Row r = rows.get(f.id());
                final double[] to = r.isTandem() ? tandem : dispersed;
                for (int b = 0; b < BINS; b++) {
                    to[b] += f.bins()[b];
                }
                bp += f.bp();
                measured += f.measuredBp();
                sum += f.mean() * f.measuredBp();
                w.write(line(f, r));
            }
        }
        System.out.println("Saving divergence table: " + base + FAMILIES_SUFFIX);

        try (BufferedWriter w = open(base + LANDSCAPE_SUFFIX)) {
            w.write(LANDSCAPE_HEADER + "\n");
            for (int b = 0; b < BINS; b++) {
                w.write(b + "\t" + (b + 1 < BINS ? String.valueOf(b + 1) : "-")
                        + "\t" + Math.round(dispersed[b]) + "\t" + Math.round(tandem[b])
                        + "\t" + decimal("%.4f", percent(dispersed[b])) + "\t" + decimal("%.4f", percent(tandem[b])) + "\n");
            }
        }
        System.out.println("Saving landscape table: " + base + LANDSCAPE_SUFFIX);

        try (BufferedWriter w = open(base + ".landscape.svg")) {
            w.write(figure(title, dispersed, tandem));
        }
        System.out.println("Saving landscape figure " + W + "x" + H + " : " + base + ".landscape.svg");
        System.out.println("Divergence measured for " + decimal("%.2f", bp > 0 ? 100 * measured / bp : 0)
                + "% of the bases of " + families.size() + " families, mean "
                + decimal("%.2f", measured > 0 ? 100 * sum / measured : 0) + "%");
    }

    private static BufferedWriter open(String file) throws IOException {
        return Files.newBufferedWriter(Path.of(file), StandardCharsets.UTF_8);
    }

    private static String line(RepeatDivergence.Family f, FamilyTable.Row r) {
        final String known = (f.measured() == 0) ? "-\t-\t-\t-"
                : decimal("%.2f", 100 * f.mean()) + "\t" + decimal("%.2f", 100 * f.median())
                + "\t" + decimal("%.2f", 100 * f.ts()) + "\t" + decimal("%.2f", 100 * f.tv());
        return f.id() + "\t" + r.type() + "\t" + f.copies() + "\t" + f.used() + "\t" + f.measured()
                + "\t" + f.bp() + "\t" + Math.round(f.measuredBp()) + "\t" + known + "\t" + (r.isTandem() ? "yes" : "no") + "\n";
    }

    // ── Figure ──────────────────────────────────────────────────────────────────

    /** Bars of 1 % divergence, the dispersed families below and the tandem ones on top of them. */
    String figure(String title, double[] dispersed, double[] tandem) {
        double top = 0;
        for (int b = 0; b < BINS; b++) {
            top = Math.max(top, percent(dispersed[b] + tandem[b]));
        }
        final double step = step(top);
        final double max = step * Math.max(1, Math.ceil(top / step - 1e-9));
        final double plotW = W - LEFT - RIGHT;
        final double plotH = H - TOP - BOTTOM;
        final double slot = plotW / BINS;
        final int y0 = H - BOTTOM;

        final StringBuilder s = new StringBuilder(1 << 14);
        s.append("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"").append(W)
                .append("\" height=\"").append(H).append("\" viewBox=\"0 0 ").append(W).append(' ').append(H).append("\">\n")
                .append("  <style>text { font-family: Arial, Helvetica, sans-serif; font-size:13px; fill:#222; }"
                        + " .title { font-size:18px; font-weight:bold; }</style>\n")
                .append("  <rect width=\"").append(W).append("\" height=\"").append(H).append("\" fill=\"#FFFFFF\"/>\n");
        text(s, LEFT, 32, "start", " class=\"title\"", "Repeat landscape: " + title);
        legend(s, LEFT, DISPERSED, "dispersed families, " + share(dispersed));
        legend(s, LEFT + 300, TANDEM, "families in tandem, " + share(tandem));

        final int digits = Math.max(0, (int) Math.ceil(-Math.log10(step) - 1e-9));
        for (int i = 0; i * step <= max + step / 2; i++) {
            final double y = y0 - plotH * i * step / max;
            s.append("  <line x1=\"").append(LEFT).append("\" y1=\"").append(num(y)).append("\" x2=\"").append(W - RIGHT)
                    .append("\" y2=\"").append(num(y)).append("\" stroke=\"").append(i == 0 ? "#222222" : GRID).append("\"/>\n");
            text(s, LEFT - 8, y + 4, "end", "", decimal("%." + digits + "f", i * step));
        }
        for (int b = 0; b < BINS; b++) {
            final double x = LEFT + b * slot + 1;
            final double low = plotH * percent(dispersed[b]) / max;
            final double high = plotH * percent(tandem[b]) / max;
            bar(s, x, y0 - low, slot - 2, low, DISPERSED, b, "dispersed", dispersed[b]);
            bar(s, x, y0 - low - high, slot - 2, high, TANDEM, b, "in tandem", tandem[b]);
            if (b % 5 == 0) {
                text(s, LEFT + b * slot, y0 + 18, "middle", "", b == BINS - 1 ? "\u2265" + b : String.valueOf(b));
            }
        }
        text(s, LEFT + plotW / 2, H - 22, "middle", "", "Divergence of the copies from the consensus of their family, % (Kimura)");
        text(s, 0, 0, "middle", " transform=\"translate(24 " + num(TOP + plotH / 2) + ") rotate(-90)\"", "% of the sequence");
        return s.append("</svg>\n").toString();
    }

    private void bar(StringBuilder s, double x, double y, double w, double h, String colour, int b, String what, double bp) {
        if (bp <= 0) {
            return;
        }
        s.append("  <rect x=\"").append(num(x)).append("\" y=\"").append(num(y)).append("\" width=\"").append(num(w))
                .append("\" height=\"").append(num(h)).append("\" fill=\"").append(colour).append("\"><title>")
                .append(b + 1 < BINS ? b + "\u2013" + (b + 1) + "%" : "\u2265" + b + "%").append(", ").append(what).append(": ")
                .append(String.format(Locale.ROOT, "%,d bp, %.3f%% of the sequence", Math.round(bp), percent(bp)))
                .append("</title></rect>\n");
    }

    private void legend(StringBuilder s, int x, String colour, String label) {
        s.append("  <rect x=\"").append(x).append("\" y=\"50\" width=\"12\" height=\"12\" fill=\"").append(colour).append("\"/>\n");
        text(s, x + 18, 61, "start", "", label);
    }

    private static void text(StringBuilder s, double x, double y, String anchor, String more, String value) {
        s.append("  <text x=\"").append(num(x)).append("\" y=\"").append(num(y)).append("\" text-anchor=\"").append(anchor)
                .append('"').append(more).append('>')
                .append(value.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")).append("</text>\n");
    }

    /** 1, 2 or 5 times a power of ten, so that three to seven lines reach {@code top}. */
    private static double step(double top) {
        if (top <= 0) {
            return 1;
        }
        final double unit = Math.pow(10, Math.floor(Math.log10(top)));
        for (double f : new double[]{0.2, 0.5, 1, 2}) {
            if (top / (f * unit) <= 6) {
                return f * unit;
            }
        }
        return 2 * unit;
    }

    private String share(double[] bins) {
        double bp = 0;
        for (double b : bins) {
            bp += b;
        }
        return decimal("%.2f", percent(bp)) + "% of the sequence";
    }

    private double percent(double bp) {
        return (sequenceBp > 0) ? 100 * bp / sequenceBp : 0;
    }

    private static String num(double v) {
        return String.format(Locale.ROOT, "%.2f", v);
    }

    private static String decimal(String format, double v) {
        return String.format(Locale.ROOT, format, v);
    }
}
