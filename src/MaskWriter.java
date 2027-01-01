import java.io.FileOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.util.Locale;
import java.util.stream.IntStream;

/**
 * Writes the soft-masked FASTA files, in which repeat and short-tandem-repeat
 * positions are lowercased and everything else is left upper case. A file is made and
 * written piece by piece by one thread, which needs no memory to speak of, so a mask can
 * be written while the search goes on.
 *
 * <p>Extracted from {@code TotalRepeatsSearching}. Only the writers that are
 * free of side effects on the analysis state live here.
 *
 * <p>A writer is built per file, capturing the path and sequence set in use at
 * that moment, exactly as the previous field reads did.
 */
final class MaskWriter {

    /** Bases in a line. */
    private static final int LINE = 70;
    /** Bases made and written at once: whole lines, and few enough to stay in the cache of the processor. */
    private static final int PIECE = LINE << 10;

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
        return () -> write(file, headerOf(n, "Sequence coverage by repeats"), seq[n], m, ssr);
    }

    // The next two are used by the combined runs, whose file path already names the
    // record (input file, plus "_i_" for a multi-record one), so the record number
    // is not appended a second time.

    /**
     * The same for a record with a file path of its own.
     *
     * @param covered what the percentage in the FASTA header is the share of
     */
    FileQueue.Output ownMask(int n, int[] m, int[] ssr, String covered) {
        return ownMaskOf(n, m, ssr, headerOf(n, covered));
    }

    /** The same without the percentage. */
    FileQueue.Output ownMask(int n, int[] m, int[] ssr) {
        return ownMaskOf(n, m, ssr, sname[n] + " TotalRepeats mask");
    }

    private FileQueue.Output ownMaskOf(int n, int[] m, int[] ssr, String header) {
        final String file = filePath + ".msk";
        System.out.println("Saving masked file: " + file);
        return () -> write(file, header, seq[n], m, ssr);
    }

    private String headerOf(int n, String covered) {
        return sname[n] + " TotalRepeats: " + covered + " = " + String.format(Locale.ROOT, "%.2f", repeatslen) + "%";
    }

    /** Writes the bases of {@code s}: lower case in the repeats {@code m} and the STRs {@code ssr}, upper case elsewhere. */
    private static void write(String file, String header, String s, int[] m, int[] ssr) throws IOException {
        final Blocks repeats = new Blocks(m), strs = new Blocks(ssr);
        final byte[] c = new byte[PIECE];
        final byte[] lines = new byte[PIECE + PIECE / LINE];
        try (OutputStream os = new FileOutputStream(file)) {
            os.write(('>' + header + '\n').getBytes(StandardCharsets.UTF_8));
            for (int at = 0, n; at < s.length(); at += n) {
                n = Math.min(PIECE, s.length() - at);
                upperCase(s, at, n, c);
                repeats.lowerCase(c, at, n);
                strs.lowerCase(c, at, n);
                os.write(lines, 0, lines(c, n, lines));
            }
        }
    }

    /** The {@code n} bases from {@code at} on, which are letters, in upper case. */
    @SuppressWarnings("deprecation")          // it takes the low byte of each character, and a base has no other
    private static void upperCase(String s, int at, int n, byte[] c) {
        s.getBytes(at, at + n, c, 0);
        for (int i = 0; i < n; i++) {
            c[i] &= ~0x20;
        }
    }

    /** Copies {@code n} bases in lines; the bytes that makes. */
    private static int lines(byte[] c, int n, byte[] to) {
        int o = 0;
        for (int i = 0; i < n; i += LINE) {
            final int l = Math.min(LINE, n - i);
            System.arraycopy(c, i, to, o, l);
            o += l;
            to[o++] = '\n';
        }
        return o;
    }

    /** The blocks of a sequence, gone through once from its beginning to its end. They may overlap. */
    private static final class Blocks {

        private final int[] blocks;           // by their starts
        private int next;                     // the first one that does not end before the piece

        Blocks(int[] b) {
            boolean sorted = true;
            for (int j = 2; j < b.length; j += 2) {
                sorted &= b[j - 2] <= b[j];
            }
            blocks = sorted ? b : IntStream.range(0, b.length / 2).boxed().sorted((x, y) -> Integer.compare(b[2 * x], b[2 * y]))
                    .flatMapToInt(x -> IntStream.of(b[2 * x], b[2 * x + 1])).toArray();
        }

        /** Makes the bases of the blocks lower case in {@code c}, which holds the {@code n} bases from {@code at} on. */
        void lowerCase(byte[] c, int at, int n) {
            for (; next + 1 < blocks.length && blocks[next] < at + n; next += 2) {
                final int start = Math.max(blocks[next] - at, 0);
                final int end = blocks[next] - at + Math.abs(blocks[next + 1]);
                for (int i = start, stop = Math.min(end, n); i < stop; i++) {
                    c[i] |= 0x20;
                }
                if (end > n) {
                    return;                   // it goes on in the next piece, and covers the rest of this one
                }
            }
        }
    }
}
