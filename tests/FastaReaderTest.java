import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.util.List;
import static java.nio.charset.StandardCharsets.US_ASCII;

/** FASTA parsing, IUPAC normalisation, and the soft-mask-preserving raw mode. */
final class FastaReaderTest {

    private FastaReaderTest() {
    }

    static void run() {
        TestRunner.suite("FastaReader");

        // ── single record, normalised ──
        FastaReader r = FastaReader.fromString(">seq1\nACGTacgt\n");
        TestRunner.eq("one record", 1, r.getSequenceCount());
        TestRunner.eq("name without '>'", "seq1", r.getNames().get(0));
        TestRunner.eq("normalised to lowercase", "acgtacgt", r.getSequences().get(0));
        TestRunner.eq("residue count", 8, r.getTotalResidues());
        TestRunner.ok("not empty", !r.isEmpty());

        // ── IUPAC equivalences applied by the normalising path ──
        FastaReader iupac = FastaReader.fromString(">s\nUuIi\n");
        TestRunner.eq("U/u -> t and I/i -> c", "ttcc", iupac.getSequences().get(0));

        FastaReader amb = FastaReader.fromString(">s\nNRYKMSWBVDH\n");
        TestRunner.eq("ambiguity codes kept, lowercased", "nrykmswbvdh",
                amb.getSequences().get(0));

        // ── characters outside the alphabet are dropped, sequence lines joined ──
        FastaReader dirty = FastaReader.fromString(">s\nac 12 gt\n\nac-gt\n");
        TestRunner.eq("invalid characters filtered out", "acgtacgt",
                dirty.getSequences().get(0));

        // ── multiple records ──
        FastaReader multi = FastaReader.fromString(">a desc here\nAC\nGT\n>b\nTTTT\n");
        TestRunner.eq("two records", 2, multi.getSequenceCount());
        TestRunner.eq("header keeps description", "a desc here", multi.getNames().get(0));
        TestRunner.eq("multi-line sequence joined", "acgt", multi.getSequences().get(0));
        TestRunner.eq("second record", "tttt", multi.getSequences().get(1));

        // ── raw mode preserves case, which is what carries soft-masking ──
        FastaReader raw = FastaReader.fromBytesRaw(">s\nACGTacgt\n".getBytes(US_ASCII));
        TestRunner.eq("raw mode preserves case", "ACGTacgt", raw.getSequences().get(0));

        FastaReader norm = FastaReader.fromBytes(">s\nACGTacgt\n".getBytes(US_ASCII));
        TestRunner.eq("byte mode normalises", "acgtacgt", norm.getSequences().get(0));

        // ── empty / headerless input ──
        // names in any encoding; elsewhere only ASCII
        byte[] old = ">chr1 \u00e9\u00f1\nACGT\n>b\nTT\n".getBytes(java.nio.charset.StandardCharsets.ISO_8859_1);
        FastaReader latin = FastaReader.fromBytes(old);
        TestRunner.ok("a name that is not UTF-8 is read in another encoding", latin.getSequenceCount() == 2
                && latin.getNames().get(0).startsWith("chr1 ") && latin.getNames().get(0).length() == 7);
        TestRunner.ok("a letter of another alphabet in a sequence is an error with its line",
                failure(">a\nACGT\nAC\u0421GT\n".getBytes(java.nio.charset.StandardCharsets.UTF_8)).contains("line 3 "));
        TestRunner.ok("so is a file that is no text", failure(new byte[]{(byte) 0x89, 'P', 'N', 'G', '\r', '\n', 0x1A, '\n', '>', 'a', '\n', 'A'}).contains("line 1 "));
        TestRunner.ok("a file in UTF-16 is named as such", failure("\ufeff>a\nACGT\n".getBytes(java.nio.charset.StandardCharsets.UTF_16LE)).contains("UTF-16"));

        FastaReader empty = FastaReader.fromString("");
        TestRunner.ok("empty input is empty", empty.isEmpty());
        TestRunner.eq("empty input has no records", 0, empty.getSequenceCount());

        FastaReader headerOnly = FastaReader.fromString(">lonely\n");
        TestRunner.eq("header with no sequence still yields a record", 1,
                headerOnly.getSequenceCount());
        TestRunner.eq("that record is empty", "", headerOnly.getSequences().get(0));

        // Regression: text before the first header used to be prepended to the
        // first record (here the "rtdrmt" among its letters).
        FastaReader preamble = FastaReader.fromString("Exported from tool, 2026\n>a\nACGT\n>b\nTT\n");
        TestRunner.eq("text before the first header is no record", 2, preamble.getSequenceCount());
        TestRunner.eq("nor part of the first one", "acgt", preamble.getSequences().get(0));
        TestRunner.eq("nor counted as residues", 6, preamble.getTotalResidues());

        // a plain sequence with no header at all is one record
        FastaReader plain = FastaReader.fromString("ACGTN\nacgt 60\n");
        TestRunner.eq("a header-less sequence is one record", 1, plain.getSequenceCount());
        TestRunner.eq("named by default", FastaReader.PLAIN_NAME, plain.getNames().get(0));
        TestRunner.eq("its residues", "acgtnacgt", plain.getSequences().get(0));

        // ... but prose is not, although many of its letters are IUPAC codes
        FastaReader prose = FastaReader.fromString("Run these commands on the cluster tonight\n");
        TestRunner.ok("prose is not read as a sequence", prose.isEmpty());
        TestRunner.eq("and has no residues", 0, prose.getTotalResidues());

        // long lines are taken in pieces of 8192 residues
        StringBuilder text = new StringBuilder(">long\n"), residues = new StringBuilder();
        for (int len : new int[]{8191, 8192, 8193, 20_000}) {
            for (int i = 0; i < len; i++) {
                text.append("ACGTN".charAt((i * 7 + i / 5) % 5)).append(i % 1000 == 0 ? " " : "");
                residues.append("acgtn".charAt((i * 7 + i / 5) % 5));
            }
            text.append("\n");
        }
        FastaReader lines = FastaReader.fromString(text.toString());
        TestRunner.eq("long lines are read in full", residues.toString(), lines.getSequences().get(0));
        TestRunner.eq("and counted", residues.length(), lines.getTotalResidues());

        pieces();

        // ── accessors are unmodifiable, so callers cannot corrupt the reader ──
        List<String> seqs = r.getSequences();
        TestRunner.throwsEx("getSequences() is unmodifiable",
                UnsupportedOperationException.class, () -> seqs.add("x"));
        List<String> names = r.getNames();
        TestRunner.throwsEx("getNames() is unmodifiable",
                UnsupportedOperationException.class, () -> names.add("x"));
    }

    /** The file comes in pieces that may end anywhere, also within a name or between CR and LF. */
    private static void pieces() {
        for (String end : new String[]{"\n", "\r\n", "\r"}) {
            byte[] file = String.join(end, "no record", ">one \u0434 1", "ACGu", "", "N-n", ">", ">three", "tt>t", "  a", "").getBytes(java.nio.charset.StandardCharsets.UTF_8);
            byte[] wrong = String.join(end, ">a", "", "AC", "A\u0421").getBytes(java.nio.charset.StandardCharsets.UTF_8);
            StringBuilder bad = new StringBuilder();
            for (int size = 1; size <= file.length; size++) {
                if (!read(file, size, true).equals("[one \u0434 1, , three] [acgtnn, , ttta] 10")
                        || !read(file, size, false).equals("[one \u0434 1, , three] [ACGuNn, , ttta] 10")
                        || !read(wrong, size, true).startsWith("line 4 ")) {
                    bad.append(size).append(' ');
                }
            }
            TestRunner.eq("sizes of the pieces with which a file is read wrong, lines end with " + end.length() + " of " + (int) end.charAt(0), "", bad.toString());
        }
        TestRunner.eq("a name that ends with the file", "[a] [] 0", read(">a".getBytes(US_ASCII), 1, true));
        String s = "acgtn".repeat(500_000);                     // more than there is room for at first
        TestRunner.ok("a record of millions of bases", read((">a\n" + s + "\n>b\ncc").getBytes(US_ASCII), 100_000, true).equals("[a, b] [" + s + ", cc] 2500002"));
    }

    private static String read(byte[] file, int size, boolean normalize) {
        try {
            FastaReader r = FastaReader.parse(new ByteArrayInputStream(file) {
                @Override
                public synchronized int read(byte[] b, int off, int len) {
                    return super.read(b, off, Math.min(len, size));
                }
            }, normalize, "plain");
            return r.getNames() + " " + r.getSequences() + " " + r.getTotalResidues();
        } catch (IOException e) {
            return e.getMessage();
        }
    }

    private static String failure(byte[] file) {
        try {
            FastaReader.fromBytes(file);
            return "none";
        } catch (java.io.UncheckedIOException e) {
            return e.getCause().getMessage();
        }
    }
}
