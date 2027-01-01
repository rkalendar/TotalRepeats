import java.io.BufferedOutputStream;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.util.Locale;
import java.util.stream.IntStream;

/**
 * Writes the soft-masked FASTA files, in which repeat and short-tandem-repeat
 * positions are lowercased and everything else is left upper case.
 *
 * <p>Extracted from {@code TotalRepeatsSearching}. Only the writers that are
 * free of side effects on the analysis state live here; the one that also
 * updates the owner ({@code lowercaseAndSaveMsk}, which repoints the current file
 * path) stays with it, so that state remains owned in one place.
 *
 * <p>A writer is built per file, capturing the path and sequence set in use at
 * that moment, exactly as the previous field reads did.
 */
final class MaskWriter {

    /** Bases that one task changes; a shorter sequence is not worth the threads. */
    private static final int PART = 1 << 20;

    private final String filePath;
    private final String[] seq;
    private final String[] sname;
    private final int nseq;
    /** Repeat coverage of the current sequence, quoted in the FASTA header. */
    private final double repeatslen;

    MaskWriter(String filePath, String[] seq, String[] sname, int nseq, double repeatslen) {
        this.filePath = filePath;
        this.seq = seq;
        this.sname = sname;
        this.nseq = nseq;
        this.repeatslen = repeatslen;
    }

    /** Announces the mask of record {@code n}; the result writes it. */
    FileQueue.Output mask(int n, int[] m, int[] ssr) {
        final String file = (nseq == 1) ? filePath + ".msk" : filePath + "_" + (n + 1) + ".msk";
        System.out.println("Saving masked file: " + file);
        return () -> writeMask(file, n, m, ssr);
    }

    private void writeMask(String maskedfile, int n, int[] m, int[] ssr) throws IOException {
        writeMask(maskedfile, n, m, ssr, "Sequence coverage by repeats");
    }

    private void writeMask(String maskedfile, int n, int[] m, int[] ssr, String covered) throws IOException {
        final byte[] c = masked(seq[n], m, ssr);
        write(maskedfile, sname[n] + " TotalRepeats: " + covered + " = " + String.format(Locale.ROOT, "%.2f", repeatslen) + "%", c, 0, c.length);
    }

    void writeMaskTo(String maskedfile, int n, int[] m, int[] ssr) throws IOException {
        writeMaskTo(maskedfile, n, m, ssr, "Sequence coverage by repeats");
    }

    /** @param covered what the percentage in the FASTA header is the share of */
    void writeMaskTo(String maskedfile, int n, int[] m, int[] ssr, String covered) throws IOException {
        final String file = (maskedfile.isEmpty() ? filePath : maskedfile) + ".msk";
        System.out.println("Saving masked file: " + file);
        writeMask(file, n, m, ssr, covered);
    }

    // Used by the combined runs, whose file path already names the record
    // (input file, plus "_i_" for a multi-record one), so the record number
    // is not appended a second time.
    /** Announces the mask {@code c} of record {@code n}; the result writes it. */
    FileQueue.Output bytes(int n, byte[] c, int x1, int x2) {
        final String file = filePath + ".msk";
        System.out.println("Saving masked file: " + file);
        return () -> write(file, sname[n] + " TotalRepeats mask", c, x1, x2);
    }

    private static void write(String file, String header, byte[] c, int x1, int x2) throws IOException {
        try (OutputStream os = new BufferedOutputStream(new FileOutputStream(file), 1 << 16)) {   // a line is 71 bytes
            os.write(('>' + header + '\n').getBytes(StandardCharsets.UTF_8));
            final int width = 70;
            int i = x1;
            while (i < x2) {
                int end = Math.min(i + width, x2);
                os.write(c, i, end - i);
                os.write('\n');
                i = end;
            }
        }
    }

    /** The bases of {@code s}: lower case in the repeats {@code m} and the STRs {@code ssr}, upper case elsewhere. */
    static byte[] masked(String s, int[] m, int[] ssr) {
        final byte[] c = s.getBytes(StandardCharsets.ISO_8859_1);
        final IntStream parts = IntStream.range(0, (int) ((c.length + PART - 1L) / PART));
        (c.length > PART ? parts.parallel() : parts).forEach(t -> {
            for (int i = t * PART, end = (int) Math.min(c.length, (t + 1L) * PART); i < end; i++) {
                if (c[i] >= 'a' && c[i] <= 'z') {
                    c[i] -= 32;
                }
            }
        });
        softMask(c, m, c.length);
        softMask(c, ssr, c.length);
        return c;
    }

    /** Makes the first {@code l} bases lower case where a block is. Blocks that overlap do no harm. */
    static void softMask(byte[] ci, int[] blocks, int l) {
        final IntStream all = IntStream.range(0, blocks.length / 2);
        (l > PART ? all.parallel() : all).forEach(b -> {
            final int from = Math.max(0, blocks[2 * b]);
            final int to = Math.min(l, blocks[2 * b] + Math.abs(blocks[2 * b + 1]));
            for (int p = from; p < to; p++) {
                final byte bch = ci[p];
                if (bch >= 'A' && bch < 'Z') {
                    ci[p] = (byte) (bch + 32);
                }
            }
        });
    }
}
