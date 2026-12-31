import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Locale;

/**
 * Writes the repeat annotation table for one run.
 *
 * <p>Extracted from {@code TotalRepeatsSearching}, where these writers read
 * nineteen mutable instance fields of the enclosing class. Those fields were in
 * effect undeclared parameters: they were reassigned as a run walked its input
 * files, so the output of a writer depended on when it happened to be called.
 * Here the same values arrive through the constructor, which makes the contract
 * explicit and the writers reusable.
 *
 * <p>The dependencies are grouped in two records to keep that contract readable:
 * {@link Inputs} carries the sequences, names and clusters being reported, and
 * {@link Stats} the run parameters and coverage figures that go into the header.
 * A writer is built per report, so it captures the statistics as they stood at
 * that moment — matching the previous behaviour exactly.
 *
 * <p>The drawing of coordinates is unchanged from the original writers, including
 * the deliberate int/long split: {@link #writeTable} addresses one sequence with
 * int coordinates, and {@link #writeTableLong} the whole virtual concatenation
 * with long ones, so a combined run above ~2.1 Gb is still reportable.
 */
final class AnnotationWriter {

    /** The data being reported. */
    record Inputs(String[] seq, String[] sname, String[] filesPath, String filePath,
            int nseq, ArrayList<int[]> bb, int[] refclust, String[] refsname) {
    }

    /** Run parameters and coverage statistics, as printed in the report header. */
    record Stats(int kmerln, int minlenseq, int flanks, int gap, boolean seqShow,
            double repeatslen, double ssrglobal, double gapslen, double gaps,
            long maskduration, long startTime) {
    }

    // Unpacked into fields whose names match the originals, so the writer bodies
    // below are the same code that used to live in TotalRepeatsSearching.
    private final String[] seq;
    private final String[] sname;
    private final String[] filesPath;
    private final String filePath;
    private final int nseq;
    private final ArrayList<int[]> bb;
    private final int[] refclust;
    private final String[] refsname;

    private final int kmerln;
    private final int minlenseq;
    private final int flanks;
    private final int gap;
    private final boolean SeqShow;
    private final double repeatslen;
    private final double ssrglobal;
    private final double gapslen;
    private final double gaps;
    private final long maskduration;
    private final long startTime;

    AnnotationWriter(Inputs in, Stats st) {
        this.seq = in.seq();
        this.sname = in.sname();
        this.filesPath = in.filesPath();
        this.filePath = in.filePath();
        this.nseq = in.nseq();
        this.bb = in.bb();
        this.refclust = in.refclust();
        this.refsname = in.refsname();

        this.kmerln = st.kmerln();
        this.minlenseq = st.minlenseq();
        this.flanks = st.flanks();
        this.gap = st.gap();
        this.SeqShow = st.seqShow();
        this.repeatslen = st.repeatslen();
        this.ssrglobal = st.ssrglobal();
        this.gapslen = st.gapslen();
        this.gaps = st.gaps();
        this.maskduration = st.maskduration();
        this.startTime = st.startTime();
    }

    /** Announces the table of record {@code n}; the result writes it. */
    FileQueue.Output table(String reportfile, int n, int l, int[] h) {
        final String file = !reportfile.isEmpty() ? reportfile + ".gff" : (h.length > 0) ? filePath + ".gff" : filePath + "_" + (n + 1) + ".gff";
        final long duration = (System.nanoTime() - startTime) / 1000000000;
        System.out.println("Saving report file: " + file);
        return () -> writeTable(file, n, l, h, duration);
    }

    private void writeTable(String reportfile, int n, int l, int[] h, long duration) throws IOException {
        String b = sname[n];

        try (FileWriter fileWriter = new FileWriter(reportfile); BufferedWriter bufferedWriter = new BufferedWriter(fileWriter)) {
            StringBuilder sr = new StringBuilder();
            sr.append("#TotalRepeats " + TotalRepeats.VERSION + " (2024-2026) by Ruslan Kalendar (ruslan.kalendar@helsinki.fi) https://github.com/rkalendar/TotalRepeats\n");
            sr.append("#kmer=").append(kmerln).append("\n").append("#Minimal repeat block size=").append(minlenseq).append("\n");
            sr.append("#Sequence length (bp)=").append(l).append("\n");
            sr.append("#Sequence coverage by repeats=").append(String.format(Locale.ROOT, "%.2f", repeatslen)).append("%\n");
            sr.append("#Short tandem repeat (STR) sequence coverage=").append(String.format(Locale.ROOT, "%.2f", ssrglobal)).append("%\n");
            sr.append("#Sequence gap (bp)=").append((int) gapslen).append(" (").append(String.format(Locale.ROOT, "%.4f", gaps)).append("%)\n");
            sr.append("#Masking time taken: ").append(maskduration).append(" seconds\n");
            sr.append("#Total duration: ").append(duration).append(" seconds\n");
            sr.append("#Repeats search for: ");

            if (h.length > 0) {
                for (String filesPath1 : filesPath) {
                    sr.append(filesPath1).append("\n");
                }
            } else {
                sr.append(b).append("\n");
            }

            if (SeqShow) {
                sr.append("\nSeqid\tRepeat\tClusterID\tStart\tStop\tLength\tStrand\tPhase\tSequence\n");
            } else {
                sr.append("\nSeqid\tRepeat\tClusterID\tStart\tStop\tLength\tStrand\tPhase\n");
            }

            bufferedWriter.write(sr.toString());
            int k = 0;
            for (int i = 0; i < bb.size(); i++) {
                int[] z7 = bb.get(i);
                k++;

                String gf = "CRP";
                if (k > 1) {
                    if (refclust != null && k < refclust.length) {
                        if (refclust[k] > 0) {
                            gf = refclust[k] + ":" + refsname[refclust[k] - 1];
                        }
                    }
                }

                for (int j = 0; j < z7.length - 1; j += 2) {

                    // Bounds of the record that holds this block, so that the
                    // flanks never run into a neighbouring record.
                    int recStart = 0;
                    int recEnd = Math.min(l, seq[n].length());
                    for (int w = 0; w < h.length; w++) {
                        if (h[w] > z7[j]) {
                            b = sname[w];
                            recStart = (w > 0) ? h[w - 1] : 0;
                            recEnd = Math.min(h[w], recEnd);
                            break;
                        }
                    }

                    String s0 = "";
                    int x = z7[j] + Math.abs(z7[j + 1]) - 1;   // last base of the block (0-based)
                    if (SeqShow) {
                        // [z7[j], stop) is the whole block: Length bases, Start..Stop inclusive
                        int stop = Math.min(x + 1, recEnd);
                        if (stop > z7[j]) {
                            s0 = seq[n].substring(z7[j], stop);
                        }
                        if (flanks > 0) {
                            int fs = Math.max(recStart, z7[j] - flanks);
                            int fe = Math.min(recEnd, stop + flanks);
                            String s1 = (fs < z7[j]) ? seq[n].substring(fs, z7[j]).toUpperCase(Locale.ROOT) : "";
                            String s2 = (fe > stop) ? seq[n].substring(stop, fe).toUpperCase(Locale.ROOT) : "";
                            s0 = s1 + s0 + s2;
                        }
                        if (z7[j + 1] < 0) {
                            s0 = Dna.ComplementDNA2(s0);
                        }
                    }
                    sr = new StringBuilder();
                    String type = (k == 1) ? "STR" : (k == 2) ? "UCRP" : gf;
                    String strand = (z7[j + 1] > 0 || k <= 2) ? "+" : "-";
                    int end = (strand.equals("+")) ? z7[j + 1] : -z7[j + 1];
                    sr.append(b)
                            .append("\t").append(type)
                            .append("\t").append(k)
                            .append("\t").append(z7[j] + 1)
                            .append("\t").append(x + 1)
                            .append("\t").append(end)
                            .append("\t").append(strand)
                            .append("\t")                         // Phase: kept for the GFF-like layout, always empty
                            .append(SeqShow ? "\t" + s0 : "")     // Sequence: column 9, written only with -seqshow
                            .append("\n");
                    bufferedWriter.write(sr.toString());
                }
            }
        }
    }
    //  Long-coordinate combined writers (used only by RunCombine).
    //  These mirror the int versions above but address the whole virtual
    //  concatenation with long global coordinates and read sequence through
    //  the SeqStore, so no >2.1 Gb String is ever built. The per-file
    //  reports continue to use the unchanged int writers on local slices.
    // ===================================================================
    void writeTableLong(String reportfile, long l, long[] h, ArrayList<long[]> bbL, SeqStore store) throws IOException {
        String b = (sname != null && sname.length > 0) ? sname[0] : "";
        long duration = (System.nanoTime() - startTime) / 1000000000;

        if (reportfile.length() == 0) {
            reportfile = filePath + "_1.gff";
            if (h.length > 0) {
                reportfile = filePath + ".gff";
            }
        } else {
            reportfile = reportfile + ".gff";
        }

        try (FileWriter fileWriter = new FileWriter(reportfile); BufferedWriter bufferedWriter = new BufferedWriter(fileWriter)) {
            System.out.println("Saving report file: " + reportfile);
            StringBuilder sr = new StringBuilder();
            sr.append("#TotalRepeats " + TotalRepeats.VERSION + " (2024-2026) by Ruslan Kalendar (ruslan.kalendar@helsinki.fi) https://github.com/rkalendar/TotalRepeats\n");
            sr.append("#kmer=").append(kmerln).append("\n").append("#Minimal repeat block size=").append(minlenseq).append("\n");
            sr.append("#Sequence length (bp)=").append(l).append("\n");
            sr.append("#Sequence coverage by repeats=").append(String.format(Locale.ROOT, "%.2f", repeatslen)).append("%\n");
            sr.append("#Short tandem repeat (STR) sequence coverage=").append(String.format(Locale.ROOT, "%.2f", ssrglobal)).append("%\n");
            sr.append("#Sequence gap (bp)=").append((long) gapslen).append(" (").append(String.format(Locale.ROOT, "%.4f", gaps)).append("%)\n");
            sr.append("#Masking time taken: ").append(maskduration).append(" seconds\n");
            sr.append("#Total duration: ").append(duration).append(" seconds\n");
            sr.append("#Repeats search for: ");

            if (h.length > 0) {
                for (String filesPath1 : filesPath) {
                    sr.append(filesPath1).append("\n");
                }
            } else {
                sr.append(b).append("\n");
            }

            if (SeqShow) {
                sr.append("\nSeqid\tRepeat\tClusterID\tStart\tStop\tLength\tStrand\tPhase\tSequence\n");
            } else {
                sr.append("\nSeqid\tRepeat\tClusterID\tStart\tStop\tLength\tStrand\tPhase\n");
            }

            bufferedWriter.write(sr.toString());
            int k = 0;
            for (int i = 0; i < bbL.size(); i++) {
                long[] z7 = bbL.get(i);
                k++;

                String gf = "CRP";
                if (k > 1) {
                    if (refclust != null && k < refclust.length) {
                        if (refclust[k] > 0) {
                            gf = refclust[k] + ":" + refsname[refclust[k] - 1];
                        }
                    }
                }

                for (int j = 0; j < z7.length - 1; j += 2) {

                    // Bounds of the input sequence that holds this block (h holds the
                    // cumulative global ends), so that the flanks never run into the
                    // neighbouring sequence of the virtual concatenation.
                    long recStart = 0;
                    long recEnd = l;
                    for (int w = 0; w < h.length; w++) {
                        if (h[w] > z7[j]) {
                            b = sname[w];
                            recStart = (w > 0) ? h[w - 1] : 0;
                            recEnd = Math.min(h[w], l);
                            break;
                        }
                    }

                    String s0 = "";
                    long x = z7[j] + Math.abs(z7[j + 1]) - 1;   // last base of the block (0-based)
                    if (SeqShow) {
                        // [z7[j], stop) is the whole block: Length bases, Start..Stop inclusive
                        long stop = Math.min(x + 1, recEnd);
                        if (stop > z7[j]) {
                            s0 = store.substring(z7[j], stop);
                        }
                        if (flanks > 0) {
                            long fs = Math.max(recStart, z7[j] - flanks);
                            long fe = Math.min(recEnd, stop + flanks);
                            String s1 = (fs < z7[j]) ? store.substring(fs, z7[j]).toUpperCase(Locale.ROOT) : "";
                            String s2 = (fe > stop) ? store.substring(stop, fe).toUpperCase(Locale.ROOT) : "";
                            s0 = s1 + s0 + s2;
                        }
                        if (z7[j + 1] < 0) {
                            s0 = Dna.ComplementDNA2(s0);
                        }
                    }
                    sr = new StringBuilder();
                    String type = (k == 1) ? "STR" : (k == 2) ? "UCRP" : gf;
                    String strand = (z7[j + 1] > 0 || k <= 2) ? "+" : "-";
                    long end = (strand.equals("+")) ? z7[j + 1] : -z7[j + 1];
                    sr.append(b)
                            .append("\t").append(type)
                            .append("\t").append(k)
                            .append("\t").append(z7[j] + 1)
                            .append("\t").append(x + 1)
                            .append("\t").append(end)
                            .append("\t").append(strand)
                            .append("\t")                         // Phase: kept for the GFF-like layout, always empty
                            .append(SeqShow ? "\t" + s0 : "")     // Sequence: column 9, written only with -seqshow
                            .append("\n");
                    bufferedWriter.write(sr.toString());
                }
            }
        }
    }
}
