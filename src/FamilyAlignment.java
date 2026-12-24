import java.io.BufferedWriter;
import java.io.File;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.stream.IntStream;

/**
 * The {@code -msa} output: a multiple alignment and a consensus for every repeat family.
 *
 * <p>It is an optional step AFTER clustering and changes nothing before it. Each copy is
 * aligned locally to the family seed ({@link FamilyAligner}), and the pairwise
 * alignments are stacked on the seed's coordinates (a star alignment). A base a copy has
 * in excess of the seed opens a column, so no aligned base is lost; excess bases of
 * different copies at the same place are left-justified, not aligned to each other.
 *
 * <p>Files, for a report base {@code B}:
 * <ul>
 * <li>{@code B_msa/family_<ClusterID>.fasta} — the aligned copies, the seed first;</li>
 * <li>{@code B.consensus.fasta} — one consensus record per family.</li>
 * </ul>
 */
final class FamilyAlignment {

    /** Copies aligned per family unless {@code -msa=N} says otherwise: the longest ones. */
    static final int DEFAULT_COPIES = 500;

    /** Consensus file suffix; also used to keep a folder run from reading it back as input. */
    static final String CONSENSUS_SUFFIX = ".consensus.fasta";

    /** Bound on seed length x copies, i.e. on the size of one alignment file. */
    private static final long MAX_MATRIX = 500_000_000L;
    private static final long LARGE_MATRIX = 20_000_000L;
    private static final int LINE = 60;
    private static final int FIRST_FAMILY = 2;     // rows 0 and 1 are STR and UCRP, not families
    private static final char[] BASES = {'A', 'C', 'G', 'T', 'N'};

    private final SeqStore store;
    private final String[] sname;
    private final int[] refclust;
    private final String[] refsname;
    private final int maxCopies;
    private final boolean parallel;

    /** @param maxCopies copies aligned per family; 0 = all */
    FamilyAlignment(SeqStore store, String[] sname, int[] refclust, String[] refsname,
            int maxCopies, boolean parallel) {
        this.store = store;
        this.sname = sname;
        this.refclust = refclust;
        this.refsname = refsname;
        this.maxCopies = maxCopies;
        this.parallel = parallel;
    }

    /**
     * An aligned copy: where the aligned part lies in its record (1-based, inclusive) and
     * how it maps to the seed. {@code flipped}: it aligns on the strand opposite to the
     * one in the annotation table.
     */
    record Row(String name, long start, long stop, char strand, boolean flipped, byte[] codes, FamilyAligner.Alignment aln) {
    }

    /** The aligned rows as text plus the consensus. */
    record Msa(byte[][] rows, String consensus) {
    }

    /** Aligns every family of {@code clusters} (the rows of the annotation table) and writes the files. */
    void write(String base, List<long[]> clusters) throws IOException {
        long t0 = System.nanoTime();
        System.out.println("Aligning repeat families...");
        Path dir = Path.of(base + "_msa");
        Files.createDirectories(dir);
        removeOldAlignments(dir);

        // Families are independent, so they are spread over the cores; the few very large
        // ones go one at a time (their copies in parallel) to keep the memory bounded.
        Family[] done = new Family[clusters.size()];
        IntStream small = IntStream.range(FIRST_FAMILY, done.length).filter(c -> !isLarge(clusters.get(c)));
        IntStream large = IntStream.range(FIRST_FAMILY, done.length).filter(c -> isLarge(clusters.get(c)));
        try {
            (parallel ? small.parallel() : small).forEach(c -> done[c] = writeFamily(dir, c + 1, clusters.get(c)));
            large.forEach(c -> done[c] = writeFamily(dir, c + 1, clusters.get(c)));
        } catch (UncheckedIOException e) {
            throw e.getCause();
        }

        int families = 0;
        long copies = 0;
        long used = 0;
        long aligned = 0;
        String consensusFile = base + CONSENSUS_SUFFIX;
        try (BufferedWriter cons = Files.newBufferedWriter(Path.of(consensusFile), StandardCharsets.UTF_8)) {
            for (Family f : done) {
                if (f == null) {
                    continue;
                }
                cons.write(f.header());
                writeWrapped(cons, f.consensus().getBytes(StandardCharsets.US_ASCII));
                families++;
                copies += f.copies();
                used += f.used();
                aligned += f.aligned();
            }
        }
        System.out.println("Saving family alignments: " + dir + File.separator + "family_*.fasta");
        System.out.println("Saving consensus file: " + consensusFile);
        System.out.println("Families aligned: " + families + "; copies: " + copies + ", used: " + used
                + ", with a significant alignment to the seed: " + aligned);
        System.out.println("Alignment time taken: " + (System.nanoTime() - t0) / 1_000_000_000 + " seconds\n");
    }

    /** What the consensus file needs of a finished family. */
    private record Family(String header, String consensus, int copies, int used, int aligned) {
    }

    private boolean isLarge(long[] z) {
        return z.length >= 4 && Math.abs(z[1]) * copiesToAlign(z.length / 2, Math.abs(z[1])) > LARGE_MATRIX;
    }

    /** Aligns one family and writes its file; null for a row that holds no family. */
    private Family writeFamily(Path dir, int id, long[] z) {
        int n = z.length / 2;
        if (n < 2) {
            return null;
        }
        int take = copiesToAlign(n, Math.abs(z[1]));
        Row[] rows = alignFamily(z, take);
        Msa msa = stack(rows);
        try (BufferedWriter w = Files.newBufferedWriter(dir.resolve("family_" + id + ".fasta"),
                StandardCharsets.UTF_8)) {
            for (int r = 0; r < rows.length; r++) {
                w.write(header(rows[r], r == 0));
                writeWrapped(w, msa.rows()[r]);
            }
        } catch (IOException e) {
            throw new UncheckedIOException(e);
        }
        Row s = rows[0];
        String h = ">family_" + id + " type=" + typeOf(id) + " copies=" + n + " used=" + take
                + " aligned=" + rows.length + " length=" + msa.consensus().length()
                + " seed=" + s.name() + ":" + s.start() + "-" + s.stop() + "(" + s.strand() + ")\n";
        return new Family(h, msa.consensus(), n, take, rows.length);
    }

    private int copiesToAlign(int n, long seedLen) {
        long take = (maxCopies > 0) ? Math.min(n, maxCopies) : n;
        return (int) Math.max(2, Math.min(take, MAX_MATRIX / Math.max(1, seedLen)));
    }

    /** A rerun that finds fewer families must not leave alignments of the previous one behind. */
    private static void removeOldAlignments(Path dir) throws IOException {
        try (var old = Files.newDirectoryStream(dir, "family_*.fasta")) {
            for (Path p : old) {
                if (p.getFileName().toString().matches("family_\\d+\\.fasta")) {
                    Files.delete(p);
                }
            }
        }
    }

    /** The family name as printed in the Repeat column of the annotation table. */
    private String typeOf(int id) {
        if (refclust != null && id < refclust.length && refclust[id] > 0) {
            return (refclust[id] + ":" + refsname[refclust[id] - 1]).replaceAll("\\s+", "_");
        }
        return "CRP";
    }

    /**
     * Aligns the first {@code take} blocks of a cluster row to its first one, the seed
     * (rows are ordered by length, so these are the longest). A block
     * without a significant alignment on either strand is left out.
     */
    Row[] alignFamily(long[] z, int take) {
        byte[] seed = codes(z[0], Math.abs(z[1]));
        FamilyAligner aligner = new FamilyAligner(seed);
        Row[] rows = new Row[take];
        byte[] self = new byte[seed.length];
        Arrays.fill(self, FamilyAligner.PAIR);
        rows[0] = row(z[0], Math.abs(z[1]), false, false, seed,
                new FamilyAligner.Alignment(0, 0, self, 0));

        IntStream idx = IntStream.range(1, take);
        (parallel ? idx.parallel() : idx).forEach(i -> {
            long start = z[2 * i];
            long len = Math.abs(z[2 * i + 1]);
            boolean minus = z[2 * i + 1] < 0;
            byte[] q = codes(start, len);
            if (minus) {
                q = FamilyAligner.reverseComplement(q);
            }
            FamilyAligner.Alignment a = aligner.align(q);
            boolean flipped = a == null;
            if (flipped) {
                // Clustering infers the strand from composition and is occasionally wrong.
                q = FamilyAligner.reverseComplement(q);
                a = aligner.align(q);
            }
            if (a != null) {
                rows[i] = row(start, len, minus != flipped, flipped, q, a);
            }
        });
        return Arrays.stream(rows).filter(r -> r != null).toArray(Row[]::new);
    }

    private byte[] codes(long start, long len) {
        return FamilyAligner.encode(store.substring(start, Math.min(start + len, store.length())));
    }

    private Row row(long start, long len, boolean minus, boolean flipped, byte[] codes, FamilyAligner.Alignment a) {
        int seg = store.segmentOf(start);
        long local = start - store.segmentStart(seg);
        int n = a.copyLength();
        long from = minus ? local + len - a.copyStart() - n : local + a.copyStart();
        return new Row(sname[seg], from + 1, from + n, minus ? '-' : '+', flipped, codes, a);
    }

    private static String header(Row r, boolean seed) {
        String h = ">" + r.name() + ":" + r.start() + "-" + r.stop() + "(" + r.strand() + ")";
        return seed ? h + " seed\n" : h + " score=" + r.aln().score() + (r.flipped() ? " opposite_strand_in_table" : "") + "\n";
    }

    /** Puts the pairwise alignments on common columns; {@code rows[0]} is the seed. */
    static Msa stack(Row[] rows) {
        byte[] seed = rows[0].codes();
        int m = seed.length;

        // ins[p]: columns opened before seed base p
        int[] ins = new int[m + 1];
        for (Row r : rows) {
            int p = r.aln().seedStart();
            int run = 0;
            for (byte op : r.aln().ops()) {
                if (op == FamilyAligner.INSERT) {
                    run++;
                    ins[p] = Math.max(ins[p], run);
                } else {
                    p++;
                    run = 0;
                }
            }
        }
        int[] col = new int[m + 1];    // column of seed base p
        int width = 0;
        for (int p = 0; p <= m; p++) {
            width = Math.addExact(width, ins[p]);
            col[p] = width;
            if (p < m) {
                width = Math.addExact(width, 1);
            }
        }

        byte[][] text = new byte[rows.length][];
        int[][] count = new int[5][width];   // A C G T, other
        int[] cover = new int[width + 1];    // copies spanning a column (difference array)
        for (int i = 0; i < rows.length; i++) {
            Row r = rows[i];
            byte[] t = new byte[width];
            Arrays.fill(t, (byte) '-');
            int p = r.aln().seedStart();
            int c = r.aln().copyStart();
            int run = 0;
            int last = col[p];
            cover[last]++;
            for (byte op : r.aln().ops()) {
                if (op == FamilyAligner.DELETE) {
                    last = col[p++];
                    run = 0;
                    continue;
                }
                int x;
                if (op == FamilyAligner.PAIR) {
                    x = col[p++];
                    run = 0;
                } else {
                    x = col[p] - ins[p] + run++;
                }
                byte b = r.codes()[c++];
                t[x] = (byte) BASES[b];
                count[b][x]++;
                last = x;
            }
            cover[last + 1]--;
            text[i] = t;
        }
        return new Msa(text, consensus(count, cover, text[0]));
    }

    /**
     * Majority consensus. A column is dropped when more than half of the copies spanning
     * it have a gap there. Upper case marks a base carried by more than half of the
     * spanning copies, at least two; lower case marks anything weaker, including parts
     * of the seed no other copy covers. A tie goes to the seed's base.
     */
    private static String consensus(int[][] count, int[] cover, byte[] seedRow) {
        StringBuilder sb = new StringBuilder();
        int span = 0;
        for (int x = 0; x < seedRow.length; x++) {
            span += cover[x];
            int bases = count[4][x];
            int best = 4;
            int top = 0;
            for (int b = 0; b < 4; b++) {
                int k = count[b][x];
                bases += k;
                if (k > top || (k == top && k > 0 && seedRow[x] == BASES[b])) {
                    best = b;
                    top = k;
                }
            }
            if (2 * (span - bases) > span) {
                continue;
            }
            char ch = BASES[best];
            sb.append(top >= 2 && 2 * top > span ? ch : Character.toLowerCase(ch));
        }
        return sb.toString();
    }

    private static void writeWrapped(BufferedWriter w, byte[] s) throws IOException {
        for (int i = 0; i < s.length; i += LINE) {
            w.write(new String(s, i, Math.min(LINE, s.length - i), StandardCharsets.US_ASCII));
            w.write('\n');
        }
    }
}
