import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

/**
 * Reads sequences from FASTA-formatted input (files, byte arrays, or strings).
 * <p>
 * By default, nucleotide characters are normalized to lowercase and certain
 * IUPAC equivalences are applied (e.g. U→t, I→c). Use {@link #withoutNormalization()}
 * to preserve the original casing (soft-masking awareness).
 * </p>
 *
 * <pre>
 *   FastaReader reader = FastaReader.fromPath(path);
 *   List&lt;String&gt; names     = reader.getNames();
 *   List&lt;String&gt; sequences = reader.getSequences();
 * </pre>
 */
public final class FastaReader {

    // ── Static nucleotide lookup table (shared, immutable) ──────────────

    /** What a byte of a sequence line that is no residue means; the residues are positive. */
    private static final byte SKIP = 0, LINE_END = -1, FOREIGN = -2;

    /** Maps a byte to its normalized lowercase nucleotide, or to one of the above. */
    private static final byte[] NORMALIZED = residues(true);

    /** Maps a byte of a nucleotide to itself, and any other to one of the above. */
    private static final byte[] AS_IT_IS = residues(false);

    private static byte[] residues(boolean normalize) {
        final byte[] table = new byte[256];
        Arrays.fill(table, 128, 256, FOREIGN);
        for (char c : "abcdghikmnrstuvwy".toCharArray()) {
            final char n = (c == 'i') ? 'c' : (c == 'u') ? 't' : c;      // inosine and uracil
            final char upper = Character.toUpperCase(c);
            table[c] = (byte) (normalize ? n : c);
            table[upper] = (byte) (normalize ? n : upper);
        }
        table['\n'] = LINE_END;
        table['\r'] = LINE_END;
        return table;
    }

    /** Bytes read from the file at once. */
    private static final int BUFFER = 1 << 18;

    /** Residues of a record that there is room for at first. */
    private static final int ROOM = 1 << 20;

    /** The most residues of a record: the longest array there can be. */
    private static final int MOST = Integer.MAX_VALUE - 8;

    // ── Instance state ──────────────────────────────────────────────────

    private final List<String> names;
    private final List<String> sequences;
    private final int totalResidues;

    private FastaReader(List<String> names, List<String> sequences, int totalResidues) {
        this.names = names;
        this.sequences = sequences;
        this.totalResidues = totalResidues;
    }

    // ── Public factory methods ──────────────────────────────────────────

    /**
     * Name of the single record read from input with no header line at all;
     * a file read by path is named after the file instead.
     */
    public static final String PLAIN_NAME = "sequence";

    /**
     * Share of the letters of header-less input that must be nucleotide codes
     * for it to be read as a plain sequence. Prose falls well short — about a
     * third of English letters (e, o, l, p, f, ...) are no IUPAC code — so a
     * stray text file in an input folder is not analysed as DNA.
     */
    private static final double PLAIN_MIN_SHARE = 0.9;

    /** Parse a FASTA file with nucleotide normalization. */
    public static FastaReader fromPath(Path fastaPath) throws IOException {
        return parse(InputFile.open(fastaPath), true, fastaPath.getFileName().toString());
    }

    /** Parse a FASTA file, preserving original casing (e.g. for soft-masking). */
    public static FastaReader fromPathRaw(Path fastaPath) throws IOException {
        return parse(InputFile.open(fastaPath), false, fastaPath.getFileName().toString());
    }

    /** Parse FASTA content from a byte array with normalization. */
    public static FastaReader fromBytes(byte[] data) {
        return parse(data, true);
    }

    /** Parse FASTA content from a byte array without normalization. */
    public static FastaReader fromBytesRaw(byte[] data) {
        return parse(data, false);
    }

    /** Parse FASTA content from a String with normalization. */
    public static FastaReader fromString(String fasta) {
        return parse(fasta.getBytes(StandardCharsets.UTF_8), true);
    }

    private static FastaReader parse(byte[] data, boolean normalize) {
        try {
            return parse(new ByteArrayInputStream(data), normalize, PLAIN_NAME);
        } catch (IOException e) {
            throw new UncheckedIOException(e);
        }
    }

    // ── Accessors ───────────────────────────────────────────────────────

    /** Returns an unmodifiable list of sequence names (header lines without '>'). */
    public List<String> getNames() {
        return Collections.unmodifiableList(names);
    }

    /** Returns an unmodifiable list of sequences. */
    public List<String> getSequences() {
        return Collections.unmodifiableList(sequences);
    }

    /** Number of sequences read. */
    public int getSequenceCount() {
        return sequences.size();
    }

    /** Total number of valid residues across all sequences. */
    public int getTotalResidues() {
        return totalResidues;
    }

    /** True if no sequences were found. */
    public boolean isEmpty() {
        return sequences.isEmpty();
    }

    // ── Core parser ─────────────────────────────────────────────────────

    /**
     * Parses FASTA records from the given stream, and closes it.
     *
     * <p>Text before the first header belongs to no record and is ignored; it
     * used to be prepended to the first record, shifting all its coordinates.
     * Input with no header at all is read as one plain sequence named
     * {@code plainName}, provided it looks like one (see {@link #PLAIN_MIN_SHARE}).
     *
     * <p>Names may be in any language; anywhere else a character that is not ASCII makes the
     * file unreadable, as pictures and other files that are no text have to be told by it.
     *
     * @param normalize if true, residues are in lower case, and U and I are read as T and C;
     *                  if false, they are kept as they are (but still filtered to valid nucleotides)
     * @param plainName name of the record read from header-less input
     */
    static FastaReader parse(InputStream file, boolean normalize, String plainName) throws IOException {
        try (InputStream in = InputFile.sequences(file)) {
            final Records r = new Records(normalize ? NORMALIZED : AS_IT_IS);
            final byte[] buffer = new byte[BUFFER];
            for (int n; (n = in.read(buffer)) >= 0;) {
                r.add(buffer, n);
            }
            return r.end(plainName);
        }
    }

    /**
     * The records of a file whose bytes come in pieces, cut anywhere. A genome is hundreds of
     * millions of bytes, so its lines are not made into strings; a line ends with LF, CR or both.
     */
    private static final class Records {

        private final byte[] table;
        private final List<String> names = new ArrayList<>();
        private final List<String> seqs = new ArrayList<>();
        private final ByteArrayOutputStream header = new ByteArrayOutputStream();
        private byte[] residues = new byte[ROOM];   // of the current record
        private int length;
        private int total;
        private long plainLetters;                  // letters before the first header, nucleotide codes or not
        private long line = 1;
        private boolean lineStart = true;
        private boolean inHeader;
        private boolean afterCr;                    // an LF that comes now belongs to the same end of line

        Records(byte[] table) {
            this.table = table;
        }

        /** Takes the next {@code n} bytes of the file. */
        void add(byte[] b, int n) throws IOException {
            for (int i = 0; i < n;) {
                final byte c = b[i];
                if (c == '\n' || c == '\r') {
                    if (inHeader) {
                        endHeader();
                    }
                    line += (c == '\n' && afterCr) ? 0 : 1;
                    afterCr = c == '\r';
                    lineStart = true;
                    i++;
                    continue;
                }
                if (lineStart && c == '>') {
                    endRecord();
                    inHeader = true;
                }
                lineStart = false;
                afterCr = false;
                i = inHeader ? addHeader(b, i, n) : addResidues(b, i, n);
            }
        }

        /** Both return where they stopped: at the end of the line, at {@code n}, or where there was no more room. */
        private int addHeader(byte[] b, int from, int n) {
            int i = from;
            while (i < n && b[i] != '\n' && b[i] != '\r') {
                i++;
            }
            header.write(b, from, i - from);
            return i;
        }

        private int addResidues(byte[] b, int from, int n) throws IOException {
            if (length == residues.length) {
                if (length == MOST) {
                    throw new OutOfMemoryError("a sequence has more than " + MOST + " bases");
                }
                residues = Arrays.copyOf(residues, (int) Math.min(MOST, 2L * length));
            }
            final byte[] t = table;
            final byte[] r = residues;
            final int end = Math.min(n, from + Math.min(n, r.length - length));
            int k = length;
            int i = from;
            for (; i < end; i++) {
                final byte v = t[b[i] & 0xFF];
                if (v > 0) {
                    r[k++] = v;
                } else if (v != SKIP) {
                    break;
                }
            }
            if (i < end && t[b[i] & 0xFF] == FOREIGN) {
                throw InputFile.foreign(line);
            }
            if (names.isEmpty()) {
                for (int j = from; j < i; j++) {
                    plainLetters += Character.isLetter(b[j]) ? 1 : 0;
                }
            }
            total += k - length;
            length = k;
            return i;
        }

        private void endHeader() {
            names.add(InputFile.text(header.toString(StandardCharsets.ISO_8859_1)).substring(1).trim());
            header.reset();
            inHeader = false;
        }

        /** What was read since the last header is its record; text before the first header is none. */
        private void endRecord() {
            if (names.isEmpty()) {
                total -= length;
            } else {
                seqs.add(sequence());
            }
            length = 0;
        }

        private String sequence() {
            return new String(residues, 0, length, StandardCharsets.ISO_8859_1);
        }

        FastaReader end(String plainName) {
            if (inHeader) {
                endHeader();
            }
            if (names.isEmpty() && length > 0 && length >= PLAIN_MIN_SHARE * plainLetters) {
                names.add(plainName);
            }
            endRecord();
            return new FastaReader(names, seqs, total);
        }
    }
}
