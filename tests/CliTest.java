import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.Random;
import java.util.Set;
import java.util.TreeSet;
import static java.nio.charset.StandardCharsets.UTF_8;

/**
 * Command-line handling: the lenient integer parser, the token-based option
 * parser, and the filter that stops a directory run from re-reading its own
 * output.
 *
 * <p>The end-to-end checks drive {@code TotalRepeats.main} directly and inspect
 * what it prints, because the parser and the directory filter are private. They
 * use {@code -maskonly} so that only masking runs — enough to exercise argument
 * handling without paying for clustering and image output.
 */
final class CliTest {

    /** Exit status of the last {@link #runMain}. */
    private static int lastStatus;

    private CliTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("CLI");
        strToInt();
        Path tmp = Files.createTempDirectory("totalrepeats-tests");
        try {
            tokenParser(tmp);
            outputFilter(tmp);
            multiFasta(tmp);
            extract(tmp);
            foreignNames(tmp);
            familyAlignment(tmp);
            familyTable(tmp);
            browserTracks(tmp);
            density(tmp);
            microsatellites(tmp);
            alleles(tmp);
            compressed(tmp);
            languages(tmp);
            landscape(tmp);
            sensitive(tmp);
            splitting(tmp);
            libraryElements(tmp);
            homology(tmp);
            between(tmp);
            insertions(tmp);
            jointFile(tmp);
            combinedNames(tmp);
            maskingTimes(tmp);
            combinedCoverage(tmp);
            readBack(tmp);
            library(tmp);
            pairwise(tmp);
            exitStatus(tmp);
        } finally {
            deleteTree(tmp);
        }
    }

    // ── StrToInt: lenient by design, and must never throw ───────────────────

    private static void strToInt() {
        TestRunner.eq("StrToInt plain", 19, TotalRepeats.StrToInt("19"));
        TestRunner.eq("StrToInt empty is 0", 0, TotalRepeats.StrToInt(""));
        TestRunner.eq("StrToInt trailing junk", 19, TotalRepeats.StrToInt("19abc"));
        TestRunner.eq("StrToInt leading junk", 19, TotalRepeats.StrToInt("abc19"));
        TestRunner.eq("StrToInt stops at a decimal point", 18, TotalRepeats.StrToInt("18.5"));
        TestRunner.eq("StrToInt stops at a comma", 18, TotalRepeats.StrToInt("18,5"));
        TestRunner.eq("StrToInt drops the sign", 5, TotalRepeats.StrToInt("-5"));
        TestRunner.eq("StrToInt joins separated digits", 19, TotalRepeats.StrToInt("1a9"));
        TestRunner.eq("StrToInt of letters only is 0", 0, TotalRepeats.StrToInt("abc"));

        // Regression: 11+ digits used to overflow Integer.parseInt and throw an
        // uncaught NumberFormatException. The value must now saturate instead.
        TestRunner.eq("StrToInt saturates instead of overflowing",
                Integer.MAX_VALUE, TotalRepeats.StrToInt("999999999999"));
        TestRunner.noThrow("StrToInt does not throw on a very long number",
                () -> TotalRepeats.StrToInt("123456789012345678901234567890"));
    }

    // ── Token parser: args[0] is a path, never a mode ───────────────────────

    private static void tokenParser(Path tmp) throws Exception {
        // A folder whose NAME contains a mode keyword. Under the old substring
        // parser this switched on the pangenome mode; it must not now.
        Path dir = Files.createDirectories(tmp.resolve("joint_extract_data"));
        Files.writeString(dir.resolve("a.fasta"), ">a\n" + "acgtacgtac".repeat(20) + "\n", UTF_8);
        Path out = Files.createDirectories(tmp.resolve("out1"));

        String log = runMain(dir.toString(), "-maskonly", "-out=" + out);
        TestRunner.ok("a path containing 'joint' does not start a combined run",
                !log.contains("Combined report path"));
        TestRunner.ok("a path containing 'extract' does not start extraction",
                !log.contains("File(s) processed successfully"));
        TestRunner.ok("the run actually happened", log.contains("- running..."));
        TestRunner.ok("every run is stamped with the release", log.contains("TotalRepeats " + TotalRepeats.VERSION + " - running"));

        // -version prints the release identifier and nothing else is run
        String logv = runMain("-version");
        TestRunner.ok("-version prints the release", logv.trim().equals("TotalRepeats " + TotalRepeats.VERSION));

        // key=value options are read, and an out-of-range k is reported as the
        // value that will really be used.
        String log2 = runMain(dir.toString(), "-maskonly", "-kmer=15", "-out=" + out);
        TestRunner.ok("kmer= is parsed", log2.contains("kmer=15"));

        // -pangroup= is a known option: neither value draws the unknown-option warning
        String logp = runMain(dir.toString(), "-maskonly", "-pangroup=record", "-out=" + out);
        TestRunner.ok("-pangroup=record is accepted", !logp.contains("unrecognized option"));
        String logq = runMain(dir.toString(), "-maskonly", "-pangroup=bogus", "-out=" + out);
        TestRunner.ok("an unknown -pangroup value is reported", logq.contains("-pangroup=bogus not recognised"));

        String log3 = runMain(dir.toString(), "-maskonly", "-kmer=99", "-out=" + out);
        TestRunner.ok("kmer above the supported range is clamped and reported",
                log3.contains("kmer=21"));

        // an unrecognised option is reported rather than silently ignored
        String log4 = runMain(dir.toString(), "-maskonly", "-notanoption", "-out=" + out);
        TestRunner.ok("unknown option warns",
                log4.contains("unrecognized option ignored: -notanoption"));

        // a value that itself contains a mode keyword must stay a value
        String log5 = runMain(dir.toString(), "-maskonly", "-out=" + out);
        TestRunner.ok("an -out= value is never scanned for modes",
                !log5.contains("Combined report path"));
    }

    // ── Directory mode must not consume its own previous output ─────────────

    private static void outputFilter(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("rerun"));
        Files.writeString(dir.resolve("g.fasta"), ">g\n" + "acgtacgtac".repeat(20) + "\n", UTF_8);
        // files of the kind a previous run would have left behind
        Files.writeString(dir.resolve("g.fasta.gff"), "Seqid\tRepeat\n", UTF_8);
        Files.writeString(dir.resolve("g.fasta.msk"), ">g\nacgt\n", UTF_8);
        Files.writeString(dir.resolve("g.fasta.png"), "not really a png", UTF_8);
        Files.writeString(dir.resolve("g.fasta.svg"), "<svg/>", UTF_8);
        Files.writeString(dir.resolve("report_pangenome.txt"), "core\n", UTF_8);
        Files.writeString(dir.resolve("g.fasta_1.families.tsv"), "ClusterID\tRepeat\n", UTF_8);
        Files.writeString(dir.resolve("g.fasta_1.gff3"), "##gff-version 3\n", UTF_8);
        Files.writeString(dir.resolve("g.fasta_1.bed"), "g\t0\t9\n", UTF_8);
        Files.writeString(dir.resolve("g.fasta.microsat.tsv"), "Seqid\tStart\n", UTF_8);
        Files.writeString(dir.resolve("g.fasta.density.bedgraph"), "g\t0\t9\t1.00\n", UTF_8);
        Files.writeString(dir.resolve("g.fasta_1.density.family_3.bedgraph"), "g\t0\t9\t1.00\n", UTF_8);
        Files.writeString(dir.resolve("report_alleles.tsv"), "ID\tGenome\n", UTF_8);
        // -extunique writes FASTA-shaped records under .report, so an unfiltered
        // rerun would read them straight back in.
        Files.writeString(dir.resolve("g.fasta.report"), ">1-4\nacgt\n", UTF_8);
        Path out = Files.createDirectories(tmp.resolve("out2"));

        String log = runMain(dir.toString(), "-maskonly", "-out=" + out);
        TestRunner.ok("previous output is skipped in a normal run",
                log.contains("Skipped 13 previously generated output file(s)"));
        TestRunner.ok("the .report of -extunique is not read back as input",
                log.contains("Skipped 13"));

        // -readmask consumes .msk, so that one must NOT be skipped
        String log2 = runMain(dir.toString(), "-readmask", "-out=" + out);
        TestRunner.ok("readmask keeps .msk as input",
                log2.contains("Skipped 12 previously generated output file(s)"));

        // -readgff consumes .gff
        String log3 = runMain(dir.toString(), "-readgff", "-out=" + out);
        TestRunner.ok("readgff keeps .gff as input",
                log3.contains("Skipped 12 previously generated output file(s)"));

        // a folder holding nothing but old output is reported, not analysed
        Path onlyOut = Files.createDirectories(tmp.resolve("onlyout"));
        Files.writeString(onlyOut.resolve("x.png"), "x", UTF_8);
        Files.writeString(onlyOut.resolve("x.svg"), "x", UTF_8);
        String log4 = runMain(onlyOut.toString(), "-maskonly", "-out=" + out);
        TestRunner.ok("a folder of pure output gives a clear message",
                log4.contains("No input sequence files"));
    }

    // ── Multi-FASTA: every record gets its own outputs ──────────────────────

    private static void multiFasta(Path tmp) throws Exception {
        // Regression: the table of every record used to be written to
        // <input>_1.gff under the first record's name, so each record overwrote
        // the one before and -seqshow cut its sequences out of record 1.
        Path dir = Files.createDirectories(tmp.resolve("multi"));
        String r1 = withRepeats(1, 4);
        String r3 = withRepeats(3, 5);
        Files.writeString(dir.resolve("m.fasta"),
                ">r1\n" + r1 + "\n>tiny\nacgtacgtac\n>r3\n" + r3 + "\n", UTF_8);

        String log = runMain(dir.resolve("m.fasta").toString(), "-seqshow", "-out=" + dir);
        TestRunner.ok("record 1's table holds record 1", tableMatches(dir.resolve("m.fasta_1.gff"), "r1", r1));
        TestRunner.ok("record 3's table holds record 3", tableMatches(dir.resolve("m.fasta_3.gff"), "r3", r3));
        TestRunner.ok("each record's mask is written under its own number",
                Files.exists(dir.resolve("m.fasta_1.msk")) && Files.exists(dir.resolve("m.fasta_3.msk")));
        TestRunner.ok("a record too short to analyse is reported, not silently dropped",
                log.contains("Skipped tiny") && !Files.exists(dir.resolve("m.fasta_2.gff")));

        // In a combined run the per-record base already carries the record
        // number, so a mask must not get the run-wide index appended again
        // (formerly m.fasta_1__1.msk, and o.fasta_4.msk for a one-record file).
        // A header with no sequence (record 4) used to crash -homology with a
        // division by zero and gave NaN coverage in -collate and -joint.
        Files.writeString(dir.resolve("o.fasta"), ">o\n" + r3 + "\n", UTF_8);
        Files.writeString(dir.resolve("m.fasta"), ">void\n", UTF_8, StandardOpenOption.APPEND);
        for (String mode : new String[]{"-collate", "-joint", "-homology"}) {
            Path out = Files.createDirectories(tmp.resolve("multi" + mode));
            String logm = runMain(dir.toString(), mode, "-out=" + out);
            TestRunner.ok(mode + " names each mask after its record",
                    Files.exists(out.resolve("m.fasta_1_.msk")) && Files.exists(out.resolve("m.fasta_3_.msk"))
                    && Files.exists(out.resolve("o.fasta.msk")));
            TestRunner.ok(mode + " reports an empty record as 0, not NaN",
                    Files.exists(out.resolve("m.fasta_4_.msk")) && !logm.contains("NaN"));
        }
    }

    // ── -extract: one valid, distinct file per record ───────────────────────

    private static void extract(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("extract"));
        Path in = dir.resolve("x.fasta");
        Files.writeString(in, ">gi|1|ref|NC_1.1| chr\nacgt\n>dup a\nacgt\n>dup b\ntttt\n>x\ngggg\n", UTF_8);
        runMain(in.toString(), "-extract");
        TestRunner.ok("an NCBI identifier becomes a valid file name",
                Files.exists(dir.resolve("gi_1_ref_NC_1.1_.fasta")));
        TestRunner.ok("records sharing a name do not overwrite each other",
                Files.exists(dir.resolve("dup.fasta")) && Files.exists(dir.resolve("dup_2.fasta"))
                && Files.readString(dir.resolve("dup.fasta"), UTF_8).contains(">dup a"));
        TestRunner.ok("a record named after its own file leaves the input intact",
                Files.exists(dir.resolve("x_2.fasta")) && Files.readString(in, UTF_8).contains(">dup b"));
    }

    // ── names in any language, in all modes ─────────────────────────────────

    /** Regression: a file with a name that is not ASCII could not be read, and -joint went on without it. */
    private static void foreignNames(Path tmp) throws Exception {
        final String[] names = {"\u0445\u0440\u043e\u043c\u043e\u0441\u043e\u043c\u0430", "caf\u00e9", "\u67d3\u8272\u4f53\ud83e\uddec"};
        final Path in = Files.createDirectories(tmp.resolve("\u0438\u043c\u0435\u043d\u0430"));
        final java.util.Random rnd = new java.util.Random(12);
        final StringBuilder unit = new StringBuilder();
        for (int i = 0; i < 600; i++) {
            unit.append("acgt".charAt(rnd.nextInt(4)));
        }
        final StringBuilder fasta = new StringBuilder("\ufeff");             // with the mark some editors write
        for (String name : names) {
            fasta.append('>').append(name).append(" 1\n").append(unit).append("n".repeat(40)).append(unit).append('\n');
        }
        Files.writeString(in.resolve("a.fasta"), fasta, UTF_8);
        Files.writeString(in.resolve("b.fasta"), ">b\n" + unit + "\n", UTF_8);

        final Path out = tmp.resolve("foreign");
        runMain(in.toString(), "-out=" + out, "-gff3", "-msa");
        TestRunner.eq("a file with foreign names is read", 0, lastStatus);
        boolean all = true;
        for (int i = 0; i < names.length; i++) {
            for (String suffix : new String[]{".gff", ".msk", ".svg", ".consensus.fasta"}) {
                final Path file = out.resolve("a.fasta_" + (i + 1) + suffix);
                all &= suffix.startsWith(".cons") || Files.readString(file, UTF_8).contains(names[i]);
            }
        }
        TestRunner.ok("each table, mask and figure has the name of its record", all);

        final Path joint = tmp.resolve("foreign_joint");
        runMain(in.toString(), "-out=" + joint, "-joint");
        final String table = Files.readString(joint.resolve("report.gff"), UTF_8);
        TestRunner.ok("-joint: every record is there", lastStatus == 0 && java.util.Arrays.stream(names).allMatch(table::contains));
        TestRunner.ok("-joint: the masks have the names", Files.readString(joint.resolve("a.fasta_1_.msk"), UTF_8).startsWith(">" + names[0]));

        final Path mask = out.resolve("a.fasta_1.msk");
        final Path back = tmp.resolve("foreign_back");
        runMain(mask.toString(), "-readmask", "-out=" + back);
        TestRunner.ok("-readmask reads the mask back", lastStatus == 0
                && Files.readString(back.resolve("a.fasta_1.msk_1.gff"), UTF_8).contains(names[0]));
        runMain(out.resolve("a.fasta_1.gff").toString(), "-readgff", "-out=" + back);
        TestRunner.ok("-readgff the table", lastStatus == 0
                && Files.readString(back.resolve("a.fasta_1.gff.svg"), UTF_8).contains(names[0]));
        runMain(in.resolve("a.fasta").toString(), "-extunique", "-out=" + back);
        TestRunner.ok("-extunique", lastStatus == 0 && Files.readString(back.resolve("a.fasta_2.report"), UTF_8).contains(names[1]));
        final String compared = new FileMasksComparator().AnalysisFiles(mask.toString(), mask.toString()).toString();
        TestRunner.ok("the comparison of masks", compared.contains(names[0]) && !compared.contains("ERROR"));
        runMain(in.resolve("a.fasta").toString(), "-extract", "-out=" + back);
        TestRunner.ok("-extract, without the mark", Files.readString(back.resolve("caf\u00e9.fasta"), UTF_8).startsWith(">" + names[1])
                && Files.readString(back.resolve("report.txt"), UTF_8).startsWith(">" + names[0]));
    }

    // ── -msa: one alignment per family plus the consensus file ──────────────

    private static void familyAlignment(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("msa_in"));
        Path in = dir.resolve("m.fasta");
        Files.writeString(in, ">rec1\n" + withRepeats(7, 6) + "\n", UTF_8);

        Path off = Files.createDirectories(tmp.resolve("msa_off"));
        runMain(in.toString(), "-out=" + off);
        TestRunner.ok("without -msa no alignment is written",
                !Files.exists(off.resolve("m.fasta_1_msa"))
                && !Files.exists(off.resolve("m.fasta_1.consensus.fasta")));

        Path out = Files.createDirectories(tmp.resolve("msa_out"));
        Path stale = Files.createDirectories(out.resolve("m.fasta_1_msa")).resolve("family_99.fasta");
        Files.writeString(stale, ">old\nA\n", UTF_8);
        Path foreign = stale.resolveSibling("family_notes.fasta");
        Files.writeString(foreign, ">mine\nA\n", UTF_8);
        String log = runMain(in.toString(), "-msa", "-out=" + out);
        TestRunner.ok("-msa is a known option", !log.contains("unrecognized option"));
        TestRunner.ok("-msa writes the family alignment",
                Files.exists(out.resolve("m.fasta_1_msa").resolve("family_3.fasta")));
        TestRunner.ok("-msa writes the consensus",
                Files.readString(out.resolve("m.fasta_1.consensus.fasta"), UTF_8).startsWith(">family_3 type=CRP copies=6 "));
        TestRunner.ok("a rerun removes stale alignments", !Files.exists(stale));
        TestRunner.ok("other files in the folder are kept", Files.exists(foreign));
        TestRunner.ok("-msa leaves the annotation table unchanged",
                rowsOf(off.resolve("m.fasta_1.gff")).equals(rowsOf(out.resolve("m.fasta_1.gff"))));

        String two = runMain(in.toString(), "-msa=2", "-out=" + out);
        TestRunner.ok("-msa=N limits the copies aligned", two.contains("copies: 6, used: 2"));

        // combined run: one joint alignment, copies named by the record they come from
        Files.writeString(dir.resolve("n.fasta"), ">rec2\n" + sharing(7, 8, 4) + "\n", UTF_8);
        Path joint = Files.createDirectories(tmp.resolve("msa_joint"));
        runMain(dir.toString(), "-joint", "-msa", "-out=" + joint);
        boolean both = false;
        try (var walk = Files.walk(joint)) {
            for (Path p : walk.filter(f -> f.getFileName().toString().matches("family_\\d+\\.fasta")).toList()) {
                String t = Files.readString(p, UTF_8);
                both |= t.contains(">rec1:") && t.contains(">rec2:");
            }
        }
        TestRunner.ok("-joint aligns copies of different files together", both);

        // a folder run must not read the consensus back as input
        Files.copy(out.resolve("m.fasta_1.consensus.fasta"), dir.resolve("m.fasta_1.consensus.fasta"));
        String again = runMain(dir.toString(), "-maskonly", "-out=" + out);
        TestRunner.ok("consensus files are not taken as input", again.contains("Skipped 1 previously generated"));

        String mo = runMain(in.toString(), "-maskonly", "-msa", "-out=" + out);
        TestRunner.ok("-msa warns in a mode without clustering", mo.contains("-msa has no effect"));
    }

    // ── Combined runs: a file without sequences must not shift the names ────

    /** The family table agrees with the annotation table, in a single and in a comparative run. */
    private static void familyTable(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("families_in"));
        Path in = dir.resolve("m.fasta");
        String unit = withRepeats(21, 1).substring(0, 170);
        Files.writeString(in, ">rec1\n" + withRepeats(7, 6) + unit.repeat(12) + "\n", UTF_8);
        Path out = Files.createDirectories(tmp.resolve("families_out"));
        String log = runMain(in.toString(), "-out=" + out);
        java.util.List<String> table = Files.readAllLines(out.resolve("m.fasta_1.families.tsv"), UTF_8);
        TestRunner.eq("the family table is the annotation table summed up",
                sums(rowsOf(out.resolve("m.fasta_1.gff"))), sumsOf(table));
        TestRunner.ok("an array that is a single block is found among the unclustered", table.stream().map(l -> l.split("\t"))
                .anyMatch(c -> c[1].equals("UCRP") && Long.parseLong(c[8]) >= 2000));
        TestRunner.ok("the families are summed up on the console", log.contains("Repeat families: "));

        Files.writeString(dir.resolve("n.fasta"), ">rec2\n" + sharing(7, 8, 4) + "\n", UTF_8);
        for (String mode : new String[]{"-joint", "-collate"}) {
            Path joint = Files.createDirectories(tmp.resolve("families" + mode));
            runMain(dir.toString(), mode, "-out=" + joint);
            java.util.List<Path> tables;
            try (var walk = Files.walk(joint)) {
                tables = walk.filter(f -> f.toString().endsWith(".families.tsv")).toList();
            }
            TestRunner.eq(mode + " writes one table for all files", 1, tables.size());
            String report = tables.get(0).toString().replace(".families.tsv", ".gff");
            TestRunner.eq(mode + ": the table is the combined annotation table summed up",
                    sums(rowsOf(Path.of(report))), sumsOf(Files.readAllLines(tables.get(0), UTF_8)));
        }
        Path mask = Files.createDirectories(tmp.resolve("families_mask"));
        runMain(in.toString(), "-maskonly", "-out=" + mask);
        TestRunner.ok("-maskonly writes no family table", !Files.exists(mask.resolve("m.fasta_1.families.tsv")));
    }

    /** -gff3 and -bed hold the blocks of each annotation table, in every mode that writes one. */
    private static void browserTracks(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("tracks_in"));
        Files.writeString(dir.resolve("m.fasta"), ">rec1 first\n" + withRepeats(7, 6) + "ca".repeat(100) + randomDna(new Random(2), 90)
                + "\n>rec2 second\n" + diverged(8) + "\n", UTF_8);
        Files.writeString(dir.resolve("n.fasta"), ">rec3\n" + sharing(7, 8, 4) + "\n", UTF_8);
        for (String mode : new String[]{"", "-joint", "-collate", "-combinemask", "-readmask"}) {
            Path in = dir;
            if (mode.equals("-combinemask") || mode.equals("-readmask")) {
                in = Files.createDirectories(tmp.resolve("tracks_masks"));
                for (String f : new String[]{"m.fasta_1", "m.fasta_2", "n.fasta"}) {
                    Files.copy(tmp.resolve("tracks_out").resolve(f + ".msk"), in.resolve(f + ".msk"),
                            java.nio.file.StandardCopyOption.REPLACE_EXISTING);
                }
            }
            Path out = Files.createDirectories(tmp.resolve("tracks_out" + mode));
            String log = mode.isEmpty() ? runMain(in.toString(), "-gff3", "-bed", "-out=" + out)
                    : runMain(in.toString(), mode, "-gff3", "-bed", "-out=" + out);
            int tables = 0;
            int same = 0;
            java.util.List<Path> all;
            try (var walk = Files.walk(out)) {
                all = walk.filter(f -> f.toString().endsWith(".gff")).toList();
            }
            for (Path table : all) {
                String base = table.toString().replaceAll("\\.gff$", "");
                if (!Files.exists(Path.of(base + ".gff3"))) {
                    TestRunner.ok(mode + ": only the combined table has no tracks", base.contains("report"));
                    continue;
                }
                tables++;
                java.util.List<String> blocks = rowsOf(table).stream().map(r -> r.split("\t"))
                        .filter(c -> c.length > 6 && !c[0].equals("Seqid"))
                        .map(c -> c[0] + " " + c[3] + " " + c[4] + " " + (c[1].equals("CRP") ? "family_" + c[2] + c[6] : c[1] + "."))
                        .sorted().toList();
                java.util.List<String> gff3 = rowsOf(Path.of(base + ".gff3")).stream().map(r -> r.split("\t"))
                        .map(c -> c[0] + " " + c[3] + " " + c[4] + " " + c[8].replaceAll("Name=([^;]*).*", "$1") + c[6]).sorted().toList();
                java.util.List<String> bed = Files.readAllLines(Path.of(base + ".bed"), UTF_8).stream().map(r -> r.split("\t"))
                        .map(c -> c[0] + " " + (Long.parseLong(c[1]) + 1) + " " + c[2] + " " + c[3] + c[5]).sorted().toList();
                if (!blocks.isEmpty() && blocks.equals(gff3) && blocks.equals(bed)) {
                    same++;
                }
            }
            TestRunner.eq("tracks of three records " + mode, 3, tables);
            TestRunner.eq("they hold the blocks of the tables " + mode, 3, same);
            TestRunner.ok("the options are known " + mode, !log.contains("unrecognized option") && !log.contains("no effect"));
        }
        Path plain = Files.createDirectories(tmp.resolve("tracks_plain"));
        runMain(dir.resolve("n.fasta").toString(), "-out=" + plain);
        try (var walk = Files.walk(plain)) {
            TestRunner.ok("no tracks without the options",
                    walk.noneMatch(f -> f.toString().endsWith(".gff3") || f.toString().endsWith(".bed")));
        }
    }

    /** -density gives one file per input file: the share of each window that the blocks of the annotation tables cover. */
    private static void density(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("den_in"));
        java.util.Map<String, String> records = new java.util.LinkedHashMap<>();
        records.put("rec1", withRepeats(7, 6) + "ca".repeat(100) + randomDna(new Random(2), 90) + "n".repeat(333) + withRepeats(7, 2));
        records.put("rec2", diverged(8));
        records.put("rec3", randomDna(new Random(3), 450));
        records.put("rec4", sharing(7, 8, 4));
        Files.writeString(dir.resolve("m.fasta"), ">rec1 of m\n" + records.get("rec1") + "\n>rec2\n" + records.get("rec2") + "\n>rec3\n" + records.get("rec3") + "\n", UTF_8);
        Files.writeString(dir.resolve("n.fasta"), ">rec4\n" + records.get("rec4") + "\n", UTF_8);
        for (String mode : new String[]{"", "-joint", "-collate", "-combinemask", "-readmask", "-sensitive", "-nossr", "-split"}) {
            boolean masks = mode.equals("-combinemask") || mode.equals("-readmask");
            Path in = masks ? Files.createDirectories(tmp.resolve("den_masks")) : dir;
            if (masks) {
                StringBuilder all = new StringBuilder();
                for (int i = 1; i <= 3; i++) {
                    all.append(Files.readString(tmp.resolve("den_out").resolve("m.fasta_" + i + ".msk"), UTF_8).strip()).append('\n');
                }
                Files.writeString(in.resolve("m.msk"), all, UTF_8);
                Files.copy(tmp.resolve("den_out").resolve("n.fasta.msk"), in.resolve("n.msk"), java.nio.file.StandardCopyOption.REPLACE_EXISTING);
            }
            Path out = Files.createDirectories(tmp.resolve("den_out" + mode));
            String log = mode.isEmpty() ? runMain(in.toString(), "-density=100/3", "-out=" + out) : runMain(in.toString(), mode, "-density=100/3", "-out=" + out);
            String type = masks ? ".msk" : ".fasta";
            java.util.List<Path> files;
            try (var walk = Files.walk(out)) {
                files = walk.filter(f -> f.toString().endsWith(".density.bedgraph")).sorted().toList();
            }
            TestRunner.eq("one file per input file " + mode, "m" + type + ".density.bedgraph n" + type + ".density.bedgraph",
                    String.join(" ", files.stream().map(f -> f.getFileName().toString()).toList()));
            TestRunner.eq("the windows of three records " + mode, windowsOf(out, records, 0, "rec1", "rec2", "rec3"), Files.readString(out.resolve("m" + type + ".density.bedgraph"), UTF_8));
            TestRunner.eq("and those of the other file " + mode, windowsOf(out, records, 0, "rec4"), Files.readString(out.resolve("n" + type + ".density.bedgraph"), UTF_8));
            TestRunner.ok("the option is known " + mode, !log.contains("unrecognized option") && !log.contains("no effect") && log.contains("windows of 100 bp; mean "));
            familyWindows(out, records, type, mode);
        }

        String file = dir.resolve("m.fasta").toString();
        Path one = Files.createDirectories(tmp.resolve("den_one"));
        TestRunner.ok("no advice to join what is joined", !runMain(file, "-joint", "-density=100/3", "-gff3", "-out=" + one).contains("numbered anew"));
        for (Path f : familyFiles(one)) {
            String id = f.toString().replaceAll(".*family_(\\d+).*", "$1");
            TestRunner.eq("-joint with one file, family " + id, windowsOf(one, records, Integer.parseInt(id), "rec1", "rec2", "rec3"), Files.readString(f, UTF_8));
        }
        TestRunner.eq("three families in one file each", 3, familyFiles(one).size());
        TestRunner.eq("-joint with one file", windowsOf(one, records, 0, "rec1", "rec2", "rec3"), Files.readString(one.resolve("m.fasta.density.bedgraph"), UTF_8));
        Path usual = Files.createDirectories(tmp.resolve("den_usual"));
        runMain(file, "-density", "-out=" + usual);
        TestRunner.ok("no families unless they are asked for", familyFiles(usual).isEmpty() && !Files.exists(usual.resolve("m.fasta.density.STR.bedgraph")));
        TestRunner.ok("many sequences are better joined", runMain(file, "-density=/2", "-out=" + Files.createDirectories(tmp.resolve("den_apart"))).contains("numbered anew"));
        String lines = Files.readString(usual.resolve("m.fasta.density.bedgraph"), UTF_8);
        TestRunner.ok("a record shorter than the window has one line", lines.matches("rec1\t0\t" + records.get("rec1").length() + "\t[0-9.]+\nrec2\t0\t"
                + records.get("rec2").length() + "\t[0-9.]+\nrec3\t0\t450\t[0-9.]+\n"));
        Path bad = Files.createDirectories(tmp.resolve("den_bad"));
        TestRunner.ok("a window that is none is reported", runMain(file, "-density=10", "-out=" + bad).contains("Warning: -density=10 not recognised"));
        TestRunner.eq("and the usual one is taken", lines, Files.readString(bad.resolve("m.fasta.density.bedgraph"), UTF_8));
        Path plain = Files.createDirectories(tmp.resolve("den_plain"));
        runMain(file, "-out=" + plain);
        TestRunner.ok("no file without the option", !Files.exists(plain.resolve("m.fasta.density.bedgraph")));
        java.util.Map<String, String> with = outputs(usual, dir);
        with.keySet().removeIf(f -> f.endsWith(".bedgraph"));
        TestRunner.ok("no other file changes", with.size() > 5 && with.equals(outputs(plain, dir)));
        for (String mode : new String[]{"-maskonly", "-homology", "-extract", "-extunique"}) {
            Path none = Files.createDirectories(tmp.resolve("den_none" + mode));
            TestRunner.ok("no annotation, no windows " + mode, runMain(dir.toString(), mode, "-density", "-out=" + none).contains("-density has no effect here"));
            try (var walk = Files.walk(none)) {
                TestRunner.ok("no file is written " + mode, walk.noneMatch(f -> f.toString().endsWith(".bedgraph")));
            }
        }
    }

    private static java.util.List<Path> familyFiles(Path out) throws Exception {
        try (var walk = Files.walk(out)) {
            return walk.filter(f -> f.getFileName().toString().matches(".*\\.density\\.family_\\d+\\.bedgraph")).sorted().toList();
        }
    }

    /** The files of -density=100/3 for the STRs and the largest families of m and n, which have rec1 to rec3 and rec4. */
    private static void familyWindows(Path out, java.util.Map<String, String> records, String type, String mode) throws Exception {
        boolean strs = !mode.equals("-nossr");
        TestRunner.eq("the files of the STRs " + mode, strs ? 2 : 0, java.util.stream.Stream.of("m", "n").filter(f -> Files.exists(out.resolve(f + type + ".density.STR.bedgraph"))).count());
        if (strs) {
            TestRunner.eq("their windows " + mode, windowsOf(out, records, 1, "rec1", "rec2", "rec3"), Files.readString(out.resolve("m" + type + ".density.STR.bedgraph"), UTF_8));
        }
        boolean combined = mode.equals("-joint") || mode.equals("-collate") || mode.equals("-combinemask");
        java.util.Map<String, java.util.Map<Integer, Long>> sizes = new java.util.TreeMap<>();        // by record, or of all together
        java.util.List<Path> tables;
        try (var walk = Files.walk(out)) {
            tables = walk.filter(f -> f.toString().endsWith(".gff") && !f.getFileName().toString().contains("report")).toList();
        }
        for (Path t : tables) {
            for (String row : rowsOf(t)) {
                String[] c = row.split("\t");
                if (c.length > 6 && c[1].equals("CRP")) {
                    sizes.computeIfAbsent(combined ? "all" : c[0], x -> new java.util.TreeMap<>()).merge(Integer.parseInt(c[2]), Long.parseLong(c[4]) - Long.parseLong(c[3]) + 1, Long::sum);
                }
            }
        }
        java.util.List<String> want = new java.util.ArrayList<>();
        java.util.List<String> wrong = new java.util.ArrayList<>();
        for (var e : sizes.entrySet()) {
            java.util.List<Integer> ids = new java.util.ArrayList<>(e.getValue().keySet());
            ids.sort(java.util.Comparator.comparingLong((Integer id) -> -e.getValue().get(id)).thenComparingInt(id -> id));
            for (int id : ids.subList(0, Math.min(3, ids.size()))) {
                for (String file : combined ? new String[]{"m", "n"} : new String[]{e.getKey()}) {
                    String[] names = file.equals("m") ? new String[]{"rec1", "rec2", "rec3"} : file.equals("n") ? new String[]{"rec4"} : new String[]{file};
                    String base = combined ? file + type : file.equals("rec4") ? "n" + type + "_1" : "m" + type + "_" + file.substring(3);
                    String name = base + ".density.family_" + id + ".bedgraph";
                    want.add(name);
                    if (Files.exists(out.resolve(name)) && !Files.readString(out.resolve(name), UTF_8).equals(windowsOf(out, records, id, names))) {
                        wrong.add(name);
                    }
                }
            }
        }
        want.sort(null);
        TestRunner.eq("the files of the three largest families " + mode, String.join(" ", want), String.join(" ", familyFiles(out).stream().map(f -> f.getFileName().toString()).toList()));
        TestRunner.ok("enough of them " + mode + ": " + want.size(), want.size() >= 5);
        TestRunner.eq("their windows are those of the annotation tables " + mode, "", String.join(" ", wrong));
    }

    /** What -density=100 should write for these records, letter by letter from the annotation tables in {@code out}; of one cluster if {@code id > 0}. */
    private static String windowsOf(Path out, java.util.Map<String, String> records, int id, String... names) throws Exception {
        java.util.List<Path> tables;
        try (var walk = Files.walk(out)) {
            tables = walk.filter(f -> f.toString().endsWith(".gff") && !f.getFileName().toString().contains("report")).toList();
        }
        StringBuilder b = new StringBuilder();
        for (String name : names) {
            String s = records.get(name);
            boolean[] in = new boolean[s.length()];
            for (Path t : tables) {
                for (String row : rowsOf(t)) {
                    String[] c = row.split("\t");
                    if (c.length > 6 && c[0].equals(name) && (id == 0 || (id == 1 ? c[1].equals("STR") : c[1].equals("CRP") && c[2].equals("" + id)))) {
                        java.util.Arrays.fill(in, Integer.parseInt(c[3]) - 1, Integer.parseInt(c[4]), true);
                    }
                }
            }
            for (int from = 0; from < s.length(); from += 100) {
                int known = 0;
                int covered = 0;
                int to = Math.min(s.length(), from + 100);
                for (int p = from; p < to; p++) {
                    if ("acgt".indexOf(s.charAt(p)) >= 0) {
                        known++;
                        covered += in[p] ? 1 : 0;
                    }
                }
                if (known > 0) {
                    long value = Math.round(10000.0 * covered / known);
                    b.append(name).append('\t').append(from).append('\t').append(to).append('\t')
                            .append(value / 100).append('.').append(value / 10 % 10).append(value % 10).append('\n');
                }
            }
        }
        return b.toString();
    }

    /** -microsat gives one table per input file with the same microsatellites in every mode that annotates. */
    private static void microsatellites(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("ms_in"));
        Random r = new Random(12);
        StringBuilder m = new StringBuilder();
        for (int i = 1; i <= 5; i++) {
            m.append(">rec").append(i).append(" of m\n").append(randomDna(r, 150)).append("tc".repeat(9)).append(randomDna(r, 150)).append("gata".repeat(5 + i)).append(diverged(8))
                    .append("ca".repeat(40)).append(withRepeats(7, 6)).append("aag".repeat(7)).append(randomDna(r, 200)).append('\n');
        }
        Files.writeString(dir.resolve("m.fasta"), m, UTF_8);
        Files.writeString(dir.resolve("n.fasta"), ">rec6\n" + sharing(7, 8, 4) + "ttaggc".repeat(8) + "\n", UTF_8);
        java.util.Map<String, java.util.List<String>> want = new java.util.TreeMap<>();
        for (String mode : new String[]{"", "-joint", "-collate", "-combinemask", "-readmask", "-sensitive", "-nossr", "-normal"}) {
            boolean masks = mode.equals("-combinemask") || mode.equals("-readmask");
            Path in = masks ? Files.createDirectories(tmp.resolve("ms_masks")) : dir;
            if (masks) {
                StringBuilder all = new StringBuilder();
                for (int i = 1; i <= 5; i++) {
                    all.append(Files.readString(tmp.resolve("ms_out").resolve("m.fasta_" + i + ".msk"), UTF_8).strip()).append('\n');
                }
                Files.writeString(in.resolve("m.msk"), all, UTF_8);
                Files.copy(tmp.resolve("ms_out").resolve("n.fasta.msk"), in.resolve("n.msk"), java.nio.file.StandardCopyOption.REPLACE_EXISTING);
            }
            Path out = Files.createDirectories(tmp.resolve("ms_out" + mode));
            String log = mode.isEmpty() ? runMain(in.toString(), "-microsat", "-out=" + out) : runMain(in.toString(), mode, "-microsat", "-out=" + out);
            java.util.List<Path> tables;
            try (var walk = Files.walk(out)) {
                tables = walk.filter(f -> f.toString().endsWith(".microsat.tsv")).sorted().toList();
            }
            TestRunner.eq("one table per input file " + mode, masks ? "m.msk.microsat.tsv n.msk.microsat.tsv" : "m.fasta.microsat.tsv n.fasta.microsat.tsv",
                    String.join(" ", tables.stream().map(f -> f.getFileName().toString()).toList()));
            int rows = 0;
            int named = 0;
            int wrong = 0;
            for (Path t : tables) {
                java.util.List<String> places = new java.util.ArrayList<>();
                for (String row : Files.readAllLines(t, UTF_8).subList(1, (int) Files.lines(t).count())) {
                    String[] c = row.split("\t", -1);
                    places.add(String.join(" ", java.util.Arrays.copyOf(c, 10)));
                    rows++;
                    named += c[10].isEmpty() ? 0 : 1;
                    wrong += near(out, c).equals(c[10].isEmpty() ? "" : c[10] + " " + c[11]) ? 0 : 1;
                }
                String file = t.getFileName().toString().substring(0, 1);
                TestRunner.eq("the same microsatellites in " + file + " " + mode, String.join("\n", want.computeIfAbsent(file, f -> places)), String.join("\n", places));
            }
            TestRunner.ok("some lie beside a repeat, some do not " + mode + ": " + named + " of " + rows, named > 5 && rows - named > 3);
            TestRunner.eq("the blocks are those of the annotation tables " + mode, 0, wrong);
            TestRunner.ok("the option is known " + mode, !log.contains("unrecognized option") && !log.contains("no effect")
                    && log.contains("Microsatellites: " + want.get("m").size() + ", "));
        }
        TestRunner.ok("they are found", want.get("m").stream().filter(x -> x.contains(" GATA ") || x.contains(" TAGA ") || x.contains(" AGAT ") || x.contains(" ATAG ")).count() == 5
                && want.get("n").stream().anyMatch(x -> x.contains(" 6 ")));

        String file = dir.resolve("m.fasta").toString();
        Path one = Files.createDirectories(tmp.resolve("ms_one"));
        runMain(file, "-joint", "-microsat", "-out=" + one);
        TestRunner.eq("-joint with one file", String.join("\n", want.get("m")), String.join("\n", firstColumns(one.resolve("m.fasta.microsat.tsv"))));
        Path few = Files.createDirectories(tmp.resolve("ms_few"));
        runMain(file, "-microsat=0/0/0/9/0/0", "-out=" + few);
        TestRunner.eq("other limits", want.get("m").stream().filter(x -> x.split(" ")[4].equals("4") && Integer.parseInt(x.split(" ")[8]) >= 9).count(),
                firstColumns(few.resolve("m.fasta.microsat.tsv")).size());
        Path bad = Files.createDirectories(tmp.resolve("ms_bad"));
        String log = runMain(file, "-microsat=10/6", "-out=" + bad);
        TestRunner.ok("limits that are none are reported", log.contains("Warning: -microsat=10/6 not recognised"));
        TestRunner.eq("and the usual ones are taken", String.join("\n", want.get("m")), String.join("\n", firstColumns(bad.resolve("m.fasta.microsat.tsv"))));
        Path beside = Files.createDirectories(tmp.resolve("ms_beside"));
        Files.copy(dir.resolve("n.fasta"), beside.resolve("n.fasta"));
        runMain(beside.toString(), "-collate", "-microsat");
        TestRunner.ok("without -out the table is beside its input", Files.exists(beside.resolve("n.fasta.microsat.tsv")));
        Path plain = Files.createDirectories(tmp.resolve("ms_plain"));
        runMain(file, "-out=" + plain);
        TestRunner.ok("no table without the option", !Files.exists(plain.resolve("m.fasta.microsat.tsv")));
        for (String mode : new String[]{"-maskonly", "-homology", "-extract", "-extunique"}) {
            Path none = Files.createDirectories(tmp.resolve("ms_none" + mode));
            TestRunner.ok("no annotation, no table " + mode, runMain(dir.toString(), mode, "-microsat", "-out=" + none).contains("-microsat has no effect here"));
            try (var walk = Files.walk(none)) {
                TestRunner.ok("none is written " + mode, walk.noneMatch(f -> f.toString().endsWith(".microsat.tsv")));
            }
        }
    }

    private static java.util.List<String> firstColumns(Path table) throws Exception {
        return Files.readAllLines(table, UTF_8).stream().skip(1).map(x -> String.join(" ", java.util.Arrays.copyOf(x.split("\t", -1), 10))).toList();
    }

    /** ClusterID and type of the block in the annotation tables of the records that lies over or beside a microsatellite, or nothing. */
    private static String near(Path out, String[] c) throws Exception {
        String best = "";
        int most = -101;
        java.util.List<Path> tables;
        try (var walk = Files.walk(out)) {
            tables = walk.filter(f -> f.toString().endsWith(".gff") && !f.toString().endsWith("report.gff")).toList();
        }
        for (Path t : tables) {
            for (String row : rowsOf(t)) {
                String[] b = row.split("\t");
                if (b.length > 6 && b[0].equals(c[0]) && !b[1].equals("STR")) {
                    int shared = Math.min(Integer.parseInt(c[2]), Integer.parseInt(b[4])) - Math.max(Integer.parseInt(c[1]), Integer.parseInt(b[3])) + 1;
                    if (shared > most) {
                        most = shared;
                        best = b[2] + " " + b[1];
                    }
                }
            }
        }
        return best;
    }

    /** Every mode gives the same from a compressed file as from the file itself. */
    private static void compressed(Path tmp) throws Exception {
        Path plain = Files.createDirectories(tmp.resolve("gz_plain"));
        Path packed = Files.createDirectories(tmp.resolve("gz_packed"));
        String shared = diverged(8);
        Files.writeString(plain.resolve("a.fasta"), ">r1 first\n" + shared + "\n>r2\n" + withRepeats(7, 6) + "\n", UTF_8);
        Files.writeString(plain.resolve("b.fasta"), ">r3\n" + randomDna(new Random(3), 500) + shared + "\n", UTF_8);
        pack(plain, packed);
        Path lib = Files.createDirectories(tmp.resolve("gz_lib"));
        Files.writeString(lib.resolve("l.fa"), ">entry\n" + shared.substring(0, 400) + "\n", UTF_8);
        pack(lib, lib);
        for (String mode : new String[]{"-gff3", "-joint", "-collate", "-homology", "-extract"}) {
            same(tmp, mode, plain, packed, mode, "-lib=" + lib.resolve("l.fa"));
        }

        // what a run wrote, as the input of the modes that read it
        Path masks = Files.createDirectories(tmp.resolve("gz_masks"));
        Path tables = Files.createDirectories(tmp.resolve("gz_tables"));
        runMain(plain.toString(), "-out=" + masks);
        try (var files = Files.list(masks)) {
            for (Path f : files.toList()) {
                if (f.toString().endsWith(".gff")) {
                    Files.move(f, tables.resolve(f.getFileName()));
                } else if (!f.toString().endsWith(".msk")) {
                    Files.delete(f);
                }
            }
        }
        for (String mode : new String[]{"-readmask", "-combinemask", "-extunique"}) {
            same(tmp, mode, masks, pack(masks, tmp.resolve("gz_masks_packed")), mode);
        }
        same(tmp, "-readgff", tables, pack(tables, tmp.resolve("gz_tables_packed")), "-readgff");

        Path pairs = Files.createDirectories(tmp.resolve("gz_pairs"));
        Files.writeString(pairs.resolve("m1"), ">m\nACgtacGTAC\n", UTF_8);
        Files.writeString(pairs.resolve("m2"), ">m\nACGtacgTAC\n", UTF_8);
        Files.writeString(pairs.resolve("list.txt"), "m1 m2\n", UTF_8);
        Path pairsPacked = pack(pairs, tmp.resolve("gz_pairs_packed"));
        Files.writeString(pairsPacked.resolve("list.txt"), "m1.gz m2.gz\n", UTF_8);
        for (Path p : new Path[]{pairs, pairsPacked}) {
            runMain(p.resolve("list.txt").toString(), "-maskscomp");
        }
        TestRunner.eq("-maskscomp of compressed masks", Files.readAllLines(pairs.resolve("result.txt")).getLast(),
                Files.readAllLines(pairsPacked.resolve("result.txt")).getLast());

        // compressed and indexed outputs are outputs all the same
        Path mixed = pack(plain, tmp.resolve("gz_mixed"));
        for (String f : new String[]{"a.fasta.msk.gz", "a.fasta_1.gff.gz", "a.fasta_1.gff3.gz", "a.fasta_1.gff3.gz.tbi", "a.fasta_1.bed.gz"}) {
            Files.write(mixed.resolve(f), InputFileTest.gzip(new byte[]{'x'}, 0, 1));
        }
        TestRunner.ok("compressed outputs are skipped", runMain(mixed.toString(), "-maskonly",
                "-out=" + Files.createDirectories(tmp.resolve("gz_mixed_out"))).contains("Skipped 5 previously"));

        Path half = mixed.resolve("half.fa.gz");
        byte[] whole = Files.readAllBytes(packed.resolve("a.fasta.gz"));
        Files.write(half, java.util.Arrays.copyOf(whole, whole.length / 2));
        TestRunner.eq("half of a compressed file exits with 1", 1, status(half.toString(), "-out=" + mixed));
        TestRunner.ok("and gives no results", !Files.exists(mixed.resolve("half.fa.gz_1.gff")));
    }

    /** The output files do not depend on the language of the system, nor do the options. */
    private static void languages(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("lang"));
        Files.writeString(dir.resolve("a.fasta"), ">r1\n" + diverged(8) + "n".repeat(30) + diverged(9) + "\n", UTF_8);
        Files.writeString(dir.resolve("b.fasta"), ">r2\n" + diverged(9) + "\n", UTF_8);
        java.util.Locale before = java.util.Locale.getDefault();
        try {
            for (String mode : new String[]{"-GFF3", "-COLLATE", "-JOINT"}) {
                java.util.Map<String, String> want = null;
                for (String tag : new String[]{"en", "ru", "tr", "ar-EG-u-nu-arab"}) {
                    java.util.Locale.setDefault(java.util.Locale.forLanguageTag(tag));
                    Path out = Files.createDirectories(tmp.resolve("lang" + mode + tag));
                    String log = runMain(dir.toString(), mode, "-IMGX=5", "-LANDSCAPE", "-out=" + out);
                    java.util.Map<String, String> files = outputs(out, dir);
                    if (want == null) {
                        want = files;
                        TestRunner.ok("percentages with a point " + mode, files.entrySet().stream().anyMatch(
                                f -> f.getKey().endsWith(".gff") && f.getValue().matches("(?s).*coverage by repeats=\\d+\\.\\d\\d%.*")));
                    } else {
                        TestRunner.eq("the same files in every language " + mode + " " + tag, "", difference(want, files));
                        TestRunner.ok("the options are known " + mode + " " + tag, !log.contains("unrecognized option"));
                        TestRunner.ok("no comma in a percentage " + mode + " " + tag, !log.matches("(?s).*\\D,\\d+%.*|.*\\d,\\d+%.*"));
                    }
                }
            }
        } finally {
            java.util.Locale.setDefault(before);
        }
    }

    /** -landscape: its tables agree with the family table and with each other, and nothing else changes. */
    private static void landscape(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("land_in"));
        Files.writeString(dir.resolve("a.fasta"), ">r1\n" + diverged(8) + "\n", UTF_8);
        Files.writeString(dir.resolve("b.fasta"), ">r2\n" + randomDna(new Random(3), 500) + diverged(8) + "\n", UTF_8);
        for (String mode : new String[]{"-vector", "-joint", "-collate"}) {
            Path plain = Files.createDirectories(tmp.resolve("land_plain" + mode));
            Path out = Files.createDirectories(tmp.resolve("land_out" + mode));
            runMain(dir.toString(), mode, "-out=" + plain);
            String log = runMain(dir.toString(), mode, "-landscape", "-out=" + out);
            java.util.Map<String, String> with = outputs(out, dir);
            java.util.Map<String, String> without = outputs(plain, dir);
            int figures = 0;
            boolean agree = true;
            for (String name : with.keySet()) {
                if (!name.endsWith(".landscape.svg")) {
                    continue;
                }
                figures++;
                String base = name.replace(".landscape.svg", "");
                java.util.List<String> families = with.get(base + ".families.tsv").lines().skip(1).map(l -> l.split("\t"))
                        .filter(c -> Integer.parseInt(c[0]) > 2).map(c -> c[0] + " " + c[1] + " " + c[2] + " " + c[3]).toList();
                java.util.List<String> divergence = with.get(base + ".divergence.tsv").lines().skip(1).map(l -> l.split("\t"))
                        .map(c -> c[0] + " " + c[1] + " " + c[2] + " " + c[5]).toList();
                long measured = with.get(base + ".divergence.tsv").lines().skip(1).mapToLong(l -> Long.parseLong(l.split("\t")[6])).sum();
                long bins = with.get(base + ".landscape.tsv").lines().skip(1).map(l -> l.split("\t"))
                        .mapToLong(c -> Long.parseLong(c[2]) + Long.parseLong(c[3])).sum();
                agree &= divergence.size() > 2 && families.equals(divergence) && measured > 0 && Math.abs(measured - bins) <= 41;
            }
            TestRunner.eq("landscapes " + mode, mode.equals("-vector") ? 2 : 1, figures);
            TestRunner.ok("the tables agree " + mode, agree);
            with.keySet().removeIf(n -> n.contains(".landscape.") || n.contains(".divergence."));
            TestRunner.eq("no other file changes " + mode, "", difference(without, with));
            TestRunner.ok("the option is known " + mode, !log.contains("unrecognized option") && !log.contains("no effect"));
            if (mode.equals("-vector")) {
                double mean = Double.parseDouble(log.replaceAll("(?s).*?families, mean ([0-9.]+)%.*", "$1"));
                // 5 % of the bases were drawn anew, a quarter of them the same as before: 3.75 %
                TestRunner.ok("the mean of the console " + mean, mean > 2.5 && mean < 4.5);
                Files.copy(out.resolve("a.fasta_1.divergence.tsv"), plain.resolve("x.divergence.tsv"));
                Files.copy(out.resolve("a.fasta_1.landscape.tsv"), plain.resolve("x.landscape.tsv"));
                TestRunner.ok("the tables are not read back as input",
                        !runMain(plain.toString(), "-readmask", "-out=" + tmp.resolve("land_again")).contains("Target file: " + plain.resolve("x")));
            }
        }
        TestRunner.ok("-landscape without families warns", runMain(dir.resolve("a.fasta").toString(), "-maskonly", "-landscape=5",
                "-out=" + Files.createDirectories(tmp.resolve("land_none"))).contains("-landscape has no effect"));
    }

    /** -sensitive: more of old copies in every mode, and the mask, the coverage and the tables agree. */
    private static void sensitive(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("sens_in"));
        Random rnd = new Random(21);
        String[] element = {randomDna(rnd, 900), randomDna(rnd, 700)};
        for (String f : new String[]{"a", "b"}) {
            StringBuilder sb = new StringBuilder();
            for (int c = 0; c < 30; c++) {
                sb.append(randomDna(rnd, 400)).append(c % 5 == 0 ? "ca".repeat(40) : "").append(mutate(rnd, element[c % 2], 0.16));
            }
            Files.writeString(dir.resolve(f + ".fa"), ">" + f + "\n" + sb + "n".repeat(50) + randomDna(rnd, 400) + "\n", UTF_8);
        }
        Path masks = Files.createDirectories(tmp.resolve("sens_masks"));
        for (String mode : new String[]{"-vector", "-joint", "-collate", "-readmask", "-combinemask"}) {
            boolean read = mode.endsWith("mask");
            Path in = read ? masks : dir;
            Path plain = Files.createDirectories(tmp.resolve("sens_plain" + mode));
            Path out = Files.createDirectories(tmp.resolve("sens_out" + mode));
            runMain(in.toString(), mode, "-out=" + plain);
            String log = runMain(in.toString(), mode, "-sensitive", "-out=" + out);
            boolean agree = true;
            boolean more = true;
            for (String f : new String[]{"a.fa", "b.fa"}) {
                String table = f + (read ? ".msk" : "") + (mode.equals("-vector") || mode.equals("-readmask") ? "_1.gff" : ".gff");
                String sequence = Files.readString(dir.resolve(f), UTF_8).split("\n")[1];
                boolean[] before = covered(plain.resolve(table), sequence.length());
                boolean[] after = covered(out.resolve(table), sequence.length());
                int old = 0;
                int now = 0;
                for (int p = 0; p < sequence.length(); p++) {
                    old += before[p] ? 1 : 0;
                    now += after[p] ? 1 : 0;
                    agree &= after[p] || !before[p];                  // nothing is lost
                }
                more &= now > 3 * old;
                agree &= Math.abs(coverage(out.resolve(table))[1] - 100.0 * now / (sequence.length() - 50)) < 0.0051;
                if (!read) {
                    String mask = String.join("", Files.readAllLines(out.resolve(f + ".msk"), UTF_8).stream().filter(l -> !l.startsWith(">")).toList());
                    boolean[] ssr = strs(out.resolve(table), sequence.length());
                    for (int p = 0; p < sequence.length(); p++) {
                        agree &= Character.isLowerCase(mask.charAt(p)) == (after[p] || ssr[p]);
                    }
                    if (mode.equals("-vector")) {
                        Files.copy(plain.resolve(f + ".msk"), masks.resolve(f + ".msk"));
                    }
                }
            }
            TestRunner.ok("more of the old copies " + mode, more);
            TestRunner.ok("nothing is lost, and mask, coverage and table agree " + mode, agree);
            TestRunner.ok("the option is known " + mode, !log.contains("unrecognized option") && !log.contains("no effect"));
        }
        TestRunner.ok("-sensitive without families warns", runMain(dir.resolve("a.fa").toString(), "-maskonly", "-sensitive",
                "-out=" + Files.createDirectories(tmp.resolve("sens_none"))).contains("-sensitive has no effect"));
    }

    /** -sensitive with -lib: the elements of the library are found and named, and a tab in a name does no harm. */
    private static void libraryElements(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("lib_in"));
        Random rnd = new Random(47);
        String[] element = {randomDna(rnd, 700), randomDna(rnd, 500), randomDna(rnd, 600)};
        for (String f : new String[]{"a", "b"}) {
            StringBuilder sb = new StringBuilder();
            for (int c = 0; c < 12; c++) {               // the first is a repeat in any case, the second is too old, the third absent
                sb.append(randomDna(rnd, 500)).append(mutate(rnd, element[c % 2], c % 2 == 0 ? 0.02 : 0.24));
            }
            Files.writeString(dir.resolve(f + ".fa"), ">" + f + "\n" + sb + randomDna(rnd, 500) + "\n", UTF_8);
        }
        Path lib = tmp.resolve("library.ref");
        Files.writeString(lib, ">none\tDNA\n" + element[2] + "\n>old\tLINE\tany\n" + element[1] + "\n>young\n" + element[0] + "\n", UTF_8);
        Path masks = Files.createDirectories(tmp.resolve("lib_masks"));
        for (String mode : new String[]{"-vector", "-joint", "-collate", "-readmask", "-combinemask", "-split"}) {
            boolean read = mode.endsWith("mask");
            boolean single = mode.equals("-vector") || mode.equals("-readmask") || mode.equals("-split");
            Path in = read ? masks : dir;
            Path plain = Files.createDirectories(tmp.resolve("lib_plain" + mode));
            Path out = Files.createDirectories(tmp.resolve("lib_out" + mode));
            runMain(in.toString(), mode, "-lib=" + lib, "-out=" + plain);
            runMain(in.toString(), mode, "-sensitive", "-gff3", "-msa", "-landscape", "-lib=" + lib, "-out=" + out);
            boolean columns = true;
            boolean before = false;
            int old = 0;
            int young = 0;
            for (String f : new String[]{"a.fa", "b.fa"}) {
                String table = f + (read ? ".msk" : "") + (single ? "_1.gff" : ".gff");
                for (String r : rowsOf(plain.resolve(table))) {
                    before |= r.contains("old");
                }
                for (String r : rowsOf(out.resolve(table))) {
                    if (r.isEmpty() || r.startsWith("Seqid")) {
                        continue;
                    }
                    String[] c = r.split("\t", -1);
                    columns &= c.length == 8;
                    old += c[1].equals("2:old LINE any") && Integer.parseInt(c[5]) > 350 ? 1 : 0;
                    young += c[1].equals("3:young") && Integer.parseInt(c[5]) > 600 ? 1 : 0;
                    columns &= !c[1].startsWith("1:");
                }
                columns &= Math.abs(coverage(out.resolve(table))[1] - 100.0 * count(covered(out.resolve(table), 13_700)) / 13_700) < 0.0051;
                if (mode.equals("-vector")) {
                    Files.copy(plain.resolve(f + ".msk"), masks.resolve(f + ".msk"));
                }
            }
            TestRunner.ok("the names do not shift the columns, and the coverage agrees " + mode, columns);
            TestRunner.ok("old copies are found by the library alone " + mode + ": " + old, !before && old >= 11);
            TestRunner.eq("the others stay in their family " + mode, 12, young);
        }

        // one copy in a sequence without repeats
        Path one = tmp.resolve("lib_one.fa");
        Files.writeString(one, ">one\n" + randomDna(rnd, 3000) + element[2] + randomDna(rnd, 3000) + "\n", UTF_8);
        Path out = Files.createDirectories(tmp.resolve("lib_one"));
        runMain(one.toString(), "-sensitive", "-landscape", "-msa", "-lib=" + lib, "-out=" + out);
        List<String> rows = rowsOf(out.resolve("lib_one.fa_1.gff")).stream().filter(r -> r.contains("1:none DNA")).toList();
        TestRunner.eq("a single copy in a sequence without repeats", 1, rows.size());
        TestRunner.eq("the elements leave a mask", 600, String.join("", Files.readAllLines(out.resolve("lib_one.fa.msk"), UTF_8).stream()
                .filter(l -> !l.startsWith(">")).toList()).chars().filter(Character::isLowerCase).count() / 10 * 10);
    }

    private static int count(boolean[] in) {
        int n = 0;
        for (boolean b : in) {
            n += b ? 1 : 0;
        }
        return n;
    }

    /** -split: two elements side by side come into different families, and the mask and the coverage stay as they are. */
    private static void splitting(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("split_in"));
        Random rnd = new Random(43);
        String frequent = randomDna(rnd, 400);
        String rare = randomDna(rnd, 700);
        for (String f : new String[]{"a", "b"}) {
            StringBuilder sb = new StringBuilder();
            for (int c = 0; c < 40; c++) {
                sb.append(randomDna(rnd, 200)).append(c % 20 == 0 ? rare : "").append(c == 20 ? randomDna(rnd, 200) : "").append(frequent);
            }
            Files.writeString(dir.resolve(f + ".fa"), ">" + f + "\n" + sb + randomDna(rnd, 200) + "\n", UTF_8);
        }
        Path masks = Files.createDirectories(tmp.resolve("split_masks"));
        for (String mode : new String[]{"-vector", "-joint", "-collate", "-readmask", "-combinemask", "-normal"}) {
            boolean read = mode.endsWith("mask");
            boolean single = mode.equals("-vector") || mode.equals("-readmask") || mode.equals("-normal");
            Path in = read ? masks : dir;
            Path plain = Files.createDirectories(tmp.resolve("split_plain" + mode));
            Path out = Files.createDirectories(tmp.resolve("split_out" + mode));
            runMain(in.toString(), mode, "-out=" + plain);
            String log = runMain(in.toString(), mode, "-split", "-msa", "-landscape", "-out=" + out);
            boolean mixed = false;
            boolean apart = true;
            boolean same = true;
            for (String f : new String[]{"a.fa", "b.fa"}) {
                String table = f + (read ? ".msk" : "") + (single ? "_1.gff" : ".gff");
                String sequence = Files.readString(dir.resolve(f), UTF_8).split("\n")[1];
                mixed |= families(plain.resolve(table), sequence, rare).equals(families(plain.resolve(table), sequence, frequent));
                apart &= families(out.resolve(table), sequence, rare).size() == 1 && families(out.resolve(table), sequence, frequent).size() == 1
                        && !families(out.resolve(table), sequence, rare).equals(families(out.resolve(table), sequence, frequent));
                same &= Arrays.equals(covered(plain.resolve(table), sequence.length()), covered(out.resolve(table), sequence.length()));
                same &= coverage(plain.resolve(table))[1] == coverage(out.resolve(table))[1];
                if (!read) {
                    same &= Files.mismatch(plain.resolve(f + ".msk"), out.resolve(f + ".msk")) == -1;
                    if (mode.equals("-vector")) {
                        Files.copy(plain.resolve(f + ".msk"), masks.resolve(f + ".msk"));
                    }
                }
            }
            TestRunner.ok("one family for both elements without the option " + mode, mixed);
            TestRunner.ok("each element in its own family " + mode, apart);
            TestRunner.ok("the mask, the repeats and the coverage stay " + mode, same);
            TestRunner.ok("the option is known " + mode, log.contains("Blocks of different elements split") && !log.contains("unrecognized option"));
        }
        TestRunner.ok("-split without families warns", runMain(dir.resolve("a.fa").toString(), "-maskonly", "-split",
                "-out=" + Files.createDirectories(tmp.resolve("split_none"))).contains("-split has no effect"));
    }

    /** The ClusterIDs that hold the middles of the copies of an element. */
    private static Set<String> families(Path table, String sequence, String element) throws Exception {
        Set<String> ids = new TreeSet<>();
        for (int at = sequence.indexOf(element); at >= 0; at = sequence.indexOf(element, at + 1)) {
            int middle = at + element.length() / 2 + 1;
            for (String r : rowsOf(table)) {
                String[] c = r.split("\t");
                if (c.length > 6 && !c[0].equals("Seqid") && !c[1].equals("STR") && Integer.parseInt(c[3]) <= middle && middle <= Integer.parseInt(c[4])) {
                    ids.add(c[2]);
                }
            }
        }
        return ids;
    }

    /** The bases in the repeat blocks of an annotation table; a base in two blocks fails the test. */
    private static boolean[] covered(Path table, int length) throws Exception {
        return marked(table, length, false);
    }

    private static boolean[] strs(Path table, int length) throws Exception {
        return marked(table, length, true);
    }

    private static boolean[] marked(Path table, int length, boolean str) throws Exception {
        boolean[] in = new boolean[length];
        for (String r : rowsOf(table)) {
            String[] c = r.split("\t");
            if (c.length > 6 && !c[0].equals("Seqid") && c[1].equals("STR") == str) {
                for (int p = Integer.parseInt(c[3]) - 1; p < Integer.parseInt(c[4]); p++) {
                    if (in[p]) {
                        TestRunner.ok("blocks do not overlap in " + table.getFileName(), false);
                    }
                    in[p] = true;
                }
            }
        }
        return in;
    }

    /** -homology: exact percentages, what is masked and what -extunique makes of it, and the warnings. */
    private static void homology(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("hom_in"));
        Random rnd = new Random(31);
        String shared = randomDna(rnd, 1000);
        String own = randomDna(rnd, 700);
        String str = "ca".repeat(50);
        // 1000 shared + 1900 unique + 100 STR = 3000 known bases, with 500 N and 200 other codes
        Files.writeString(dir.resolve("a.fa"), ">a\n" + randomDna(rnd, 900) + shared + own + "n".repeat(500) + randomDna(rnd, 200)
                + str + randomDna(rnd, 100) + "ry".repeat(100) + "\n", UTF_8);
        Files.writeString(dir.resolve("b.fa"), ">b\n" + randomDna(rnd, 1300) + Dna.ComplementDNA(shared) + randomDna(rnd, 700) + "\n", UTF_8);
        Path out = Files.createDirectories(tmp.resolve("hom_out"));
        String log = runMain(dir.toString(), "-homology", "-out=" + out);
        long masked = lowerCase(out.resolve("a.fa.msk"));
        TestRunner.ok("-homology masks the shared part and the STR only: " + masked, masked >= 1100 && masked < 1200);
        TestRunner.eq("and the shared part on the other strand", 1000L, near(lowerCase(out.resolve("b.fa.msk")), 1000));
        TestRunner.ok("-homology writes no figure or table", !Files.exists(out.resolve("a.fa.gff")) && !Files.exists(out.resolve("a.fa.png")));

        // the percentages were cut to whole ones, and codes such as r and y were no gaps
        Path joint = Files.createDirectories(tmp.resolve("hom_joint"));
        String same = runMain(dir.toString(), "-joint", "-maskonly", "-out=" + joint);
        for (String f : new String[]{"a.fa.msk", "b.fa.msk"}) {
            TestRunner.eq("the masks are those of -joint: " + f, String.join("", Files.readAllLines(joint.resolve(f), UTF_8).stream().skip(1).toList()),
                    String.join("", Files.readAllLines(out.resolve(f), UTF_8).stream().skip(1).toList()));
        }
        TestRunner.eq("the coverages are those of -joint", numbers(same, "Sequence coverage by repeats="), numbers(log, "Sequence coverage by total repeats="));
        TestRunner.eq("so are those of the STRs", numbers(same, "Short tandem repeat (STR) sequence coverage="),
                numbers(log, "Short tandem repeat (STR) sequence coverage="));
        TestRunner.eq("and the gaps", numbers(same, "Sequence gap (bp)="), numbers(log, "Sequence gap (bp)="));
        TestRunner.ok("gaps are N and the ambiguity codes", log.contains("Sequence gap (bp)=700 (18.9189%)"));
        double coverage = Double.parseDouble(numbers(log, "Sequence coverage by total repeats=").replaceAll("^\\[|%.*", ""));
        TestRunner.ok("the coverage is a share of the known bases, with decimals: " + coverage, Math.abs(coverage - 100.0 / 3) < 0.4);
        TestRunner.ok("the header of the mask has the same number", Files.readString(out.resolve("a.fa.msk"), UTF_8)
                .startsWith(">a TotalRepeats: Sequence coverage by repeats = " + String.format(Locale.ROOT, "%.2f", coverage) + "%"));

        // the unique sequence written from that mask
        runMain(out.toString(), "-extunique", "-out=" + out);
        List<String> report = Files.readAllLines(out.resolve("a.fa.msk.report"), UTF_8);
        String unique = String.join("", report.stream().skip(1).filter(l -> !l.startsWith(">")).toList());
        TestRunner.eq("-extunique writes no N", 0L, unique.chars().filter(c -> c == 'N').count());
        TestRunner.ok("a stretch ends before the N", unique.contains(own.substring(100).toUpperCase(Locale.ROOT)));
        String sequence = String.join("", Files.readAllLines(out.resolve("a.fa.msk"), UTF_8).stream().skip(1).toList());
        boolean agree = report.size() > 6;
        for (int i = 1; i + 1 < report.size(); i += 2) {
            String[] c = report.get(i).substring(1).split("-");
            agree &= sequence.substring(Integer.parseInt(c[0]) - 1, Integer.parseInt(c[1])).equals(report.get(i + 1));
        }
        TestRunner.ok("the coordinates in the headers are those of the sequences", agree);

        // options without effect are reported, no longer ignored in silence
        Path lib = tmp.resolve("hom_lib.fa");
        Files.writeString(lib, ">x\n" + own + "\n", UTF_8);
        TestRunner.ok("-homology -lib warns", runMain(dir.toString(), "-homology", "-lib=" + lib, "-out=" + out).contains("-lib has no effect"));
        TestRunner.ok("-joint -lib does not", !runMain(dir.toString(), "-joint", "-lib=" + lib, "-out=" + joint).contains("Warning"));
        for (String mode : new String[]{"-homology", "-joint", "-collate", "-combinemask"}) {
            Path one = Files.createDirectories(tmp.resolve("hom_one" + mode));
            String l = runMain(dir.resolve("a.fa").toString(), mode, "-gff3", "-out=" + one);
            TestRunner.ok(mode + " with one file warns, and only of that",
                    l.contains(mode + " has no effect here") && l.split("Warning").length == 2);
            TestRunner.ok(mode + " with one file is an ordinary run", Files.exists(one.resolve("a.fa_1.gff3")));
        }
    }

    /** -homology=between: what other genomes have is masked, the repeats and STRs of one alone are not. */
    private static void between(Path tmp) throws Exception {
        TestRunner.eq("an STR is masked beside a shared block, or beside another such STR, on either side",
                new int[]{60, 20, 90, 20, 330, 30, 380, 10}, TotalRepeatsSearching.besideBlocks(
                        new int[]{0, 15, 60, 20, 90, 20, 330, 30, 380, 10, 420, 20}, new int[]{120, 200}, 25));
        TestRunner.eq("one within a block too", new int[]{150, 20}, TotalRepeatsSearching.besideBlocks(new int[]{150, 20}, new int[]{100, 200}, 0));
        TestRunner.eq("without blocks none is", new int[0], TotalRepeatsSearching.besideBlocks(new int[]{0, 20, 30, 20}, new int[0], 38));

        Path dir = Files.createDirectories(tmp.resolve("btw_in"));
        Random rnd = new Random(41);
        String left = randomDna(rnd, 600);
        String right = randomDna(rnd, 600);
        String own = randomDna(rnd, 500);
        String recordOwn = randomDna(rnd, 400);
        String str = "ca".repeat(60);
        String shared = left + str + right;
        // a: its own repeat (twice in one record, and once more in the next), a lone STR, and the shared part
        String[] a = {randomDna(rnd, 300) + own + randomDna(rnd, 300) + Dna.ComplementDNA(own) + randomDna(rnd, 300) + str + randomDna(rnd, 300) + shared
                + randomDna(rnd, 300), randomDna(rnd, 200) + own + randomDna(rnd, 300) + recordOwn + randomDna(rnd, 200) + recordOwn + randomDna(rnd, 100)};
        Files.writeString(dir.resolve("a.fa"), ">a1\n" + a[0] + "\n>a2\n" + a[1] + "\n", UTF_8);
        Files.writeString(dir.resolve("b.fa"), ">b\n" + randomDna(rnd, 700) + Dna.ComplementDNA(shared) + randomDna(rnd, 400) + "\n", UTF_8);
        for (String how : new String[]{"", "-amask"}) {
            Path out = Files.createDirectories(tmp.resolve("btw_out" + how));
            String log = runMain(dir.toString(), "-homology=between", how, "-out=" + out);
            long first = lowerCase(out.resolve("a.fa_1_.msk"));
            TestRunner.eq("the shared part and the STR in it are masked " + how, 1320L, near(first, 1320));
            TestRunner.eq("in the other file too " + how, 1320L, near(lowerCase(out.resolve("b.fa.msk")), 1320));
            TestRunner.eq("repeats between the records of one file are not " + how, 0L, lowerCase(out.resolve("a.fa_2_.msk")));
            TestRunner.ok("the console names what is counted " + how, log.contains("in at least two of the 2 files") && !log.contains("Warning")
                    && log.contains("Sequence shared with other genomes=0.00%"));
            TestRunner.ok("so does the header of the mask " + how,
                    Files.readString(out.resolve("a.fa_2_.msk"), UTF_8).startsWith(">a2 TotalRepeats: Sequence shared with other genomes = 0.00%"));

            // with every record a genome of its own, the repeat of both records is shared
            log = runMain(dir.toString(), "-homology=between", "-pangroup=record", how, "-out=" + out);
            TestRunner.eq("-pangroup=record compares the records " + how, 500L, near(lowerCase(out.resolve("a.fa_2_.msk")), 500));
            TestRunner.ok("and says so " + how, log.contains("in at least two of the 3 records"));
        }
        Path single = Files.createDirectories(tmp.resolve("btw_one"));
        Files.copy(dir.resolve("a.fa"), single.resolve("a.fa"));
        TestRunner.ok("the records are compared when there is one file",
                runMain(single.toString(), "-homology=between", "-out=" + single).contains("in at least two of the 2 records"));
        TestRunner.eq("and what both have is masked", 500L, near(lowerCase(single.resolve("a.fa_2_.msk")), 500));

        Files.copy(dir.resolve("b.fa"), single.resolve("a.fa"), java.nio.file.StandardCopyOption.REPLACE_EXISTING);
        TestRunner.ok("a single sequence has nothing to be compared with",
                runMain(single.toString(), "-homology=between", "-out=" + single).contains("has nothing to compare"));

        Path plain = Files.createDirectories(tmp.resolve("btw_plain"));
        Path all = Files.createDirectories(tmp.resolve("btw_all"));
        runMain(dir.toString(), "-homology", "-out=" + plain);
        runMain(dir.toString(), "-homology=all", "-out=" + all);
        TestRunner.ok("-homology=all is -homology", Files.mismatch(plain.resolve("a.fa_1_.msk"), all.resolve("a.fa_1_.msk")) == -1
                && lowerCase(all.resolve("a.fa_1_.msk")) > 2300);
        TestRunner.ok("an unknown value is reported", runMain(dir.toString(), "-homology=some", "-out=" + all).contains("-homology=some not recognised"));
        TestRunner.ok("with one file as the input it warns", runMain(dir.resolve("b.fa").toString(), "-homology=between", "-maskonly", "-out=" + all)
                .contains("-homology has no effect here"));
    }

    /** -microsat in a run of several genomes: the units of every microsatellite in each of them. */
    private static void alleles(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("al_in"));
        Random rnd = new Random(53);
        String[] u = new String[4];
        for (int i = 0; i < u.length; i++) {
            u[i] = "g" + randomDna(rnd, 900) + "g";
        }
        String e = randomDna(rnd, 400);
        Files.writeString(dir.resolve("a.fa"), ">a1 x\n" + u[0] + "ac".repeat(9) + u[1] + e + "\n>a2\n" + u[2] + "aaat".repeat(6) + u[3] + e + "\n", UTF_8);
        Files.writeString(dir.resolve("b.fa"), ">b1\n" + Dna.ComplementDNA(u[2] + "aaat".repeat(8) + u[3] + e) + "\n>b2\n" + u[0] + "ac".repeat(4) + u[1] + e + "\n", UTF_8);
        Files.writeString(dir.resolve("c.fa"), ">c1\n" + e + randomDna(rnd, 500) + e + u[0] + "ac".repeat(9) + u[1] + "\n", UTF_8);
        String ac = "a1 903 920 AC 9.0 ", aaat = "a2 903 926 AAAT 6.0 ";
        for (String mode : new String[]{"-joint", "-collate", "-combinemask"}) {
            Path in = dir;
            if (mode.equals("-combinemask")) {
                in = Files.createDirectories(tmp.resolve("al_masks"));
                for (String n : new String[]{"a", "b", "c"}) {
                    StringBuilder all = new StringBuilder();
                    for (int i : n.equals("c") ? new int[]{0} : new int[]{1, 2}) {
                        all.append(Files.readString(tmp.resolve("al_out-collate").resolve(n + ".fa" + (i == 0 ? "" : "_" + i + "_") + ".msk"), UTF_8).strip()).append('\n');
                    }
                    Files.writeString(in.resolve(n + ".msk"), all, UTF_8);
                }
            }
            for (String group : new String[]{"", "-pangroup=record"}) {
                Path out = Files.createDirectories(tmp.resolve("al_out" + mode + group));
                String log = runMain(in.toString(), mode, group, "-microsat", "-out=" + out);
                String what = mode + " " + group;
                java.util.List<String> rows = new java.util.ArrayList<>();
                java.util.List<String> lines = Files.readAllLines(out.resolve("report_alleles.tsv"), UTF_8);
                for (String line : lines.subList(1, lines.size())) {
                    String[] c = line.split("\t", -1);
                    rows.add(String.join(" ", c[2], c[3], c[4], c[7], c[9], c[13], c[14], c[15], c[16]) + " | " + String.join(" ", java.util.Arrays.copyOfRange(c, 17, c.length)));
                }
                String place = u[3].length() + e.length() + 1 + "-" + (u[3].length() + e.length() + 32);
                TestRunner.eq("the units in each genome " + what, group.isEmpty()
                        ? ac + "3 2 4.0 9.0 | 9.0 4.0 9.0 a1:903-920 b2:903-910 c1:2203-2220\n" + aaat + "2 2 6.0 8.0 | 6.0 8.0 ? a2:903-926 b1:" + place + " -"
                        : ac + "3 2 4.0 9.0 | 9.0 ? ? 4.0 9.0 a1:903-920 - - b2:903-910 c1:2203-2220\n" + aaat + "2 2 6.0 8.0 | ? 6.0 8.0 ? ? - a2:903-926 b1:" + place + " - -",
                        String.join("\n", rows));
                TestRunner.ok("the genomes are those of the pangenome report " + what, lines.getFirst().contains(!group.isEmpty() ? "\ta1\ta2\tb1\tb2\tc1\t"
                        : in == dir ? "\ta.fa\tb.fa\tc.fa\t" : "\ta.msk\tb.msk\tc.msk\t"));
                TestRunner.ok("the console counts them " + what, log.contains("a place in two genomes or more: 2, in all " + (group.isEmpty() ? "3: 1" : "5: 0") + "; the length differs in 2 (100.0%)"));
                TestRunner.ok("the table of every file is there, too " + what, Files.exists(out.resolve(in == dir ? "b.fa.microsat.tsv" : "b.msk.microsat.tsv")));
            }
        }
        Path plain = Files.createDirectories(tmp.resolve("al_plain"));
        runMain(dir.toString(), "-joint", "-out=" + plain);
        TestRunner.ok("no table without the option", Files.exists(plain.resolve("report.gff")) && !Files.exists(plain.resolve("report_alleles.tsv")));
        Path apart = Files.createDirectories(tmp.resolve("al_apart"));
        runMain(dir.toString(), "-microsat", "-out=" + apart);
        TestRunner.ok("none if every record is searched on its own", Files.exists(apart.resolve("a.fa.microsat.tsv")) && !Files.exists(apart.resolve("report_alleles.tsv")));

        Path two = Files.createDirectories(tmp.resolve("al_file"));
        Files.writeString(two.resolve("ab.fa"), Files.readString(dir.resolve("a.fa"), UTF_8) + Files.readString(dir.resolve("b.fa"), UTF_8), UTF_8);
        String file = two.resolve("ab.fa").toString();
        TestRunner.ok("a file is one genome", !runMain(file, "-joint", "-microsat").contains("Comparing the microsatellites") && !Files.exists(two.resolve("ab.fa_report_alleles.tsv")));
        runMain(file, "-joint", "-pangroup=record", "-microsat");
        TestRunner.eq("or its records are the genomes", 3, Files.readAllLines(two.resolve("ab.fa_report_alleles.tsv"), UTF_8).size());
        Path alone = Files.createDirectories(tmp.resolve("al_one"));
        Files.copy(dir.resolve("c.fa"), alone.resolve("c.fa"));
        TestRunner.ok("one sequence has nothing to be compared with", !runMain(alone.toString(), "-joint", "-microsat").contains("Comparing the microsatellites"));
    }

    /** -insertions: an element that one of two genomes has at a place, from the files to the table. */
    private static void insertions(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("ins_in"));
        Random rnd = new Random(43);
        String[] u = {randomDna(rnd, 1500) + "c", "c" + randomDna(rnd, 1500) + "c", "c" + randomDna(rnd, 1500)};
        String e = "a" + randomDna(rnd, 500) + "a";
        // both genomes have one copy of e, a has another one after gattc
        Files.writeString(dir.resolve("a.fa"), ">a1 x\n" + u[0] + "gattc" + e + "gattc" + u[1] + e + u[2] + "\n", UTF_8);
        Files.writeString(dir.resolve("b.fa"), ">b1\n" + randomDna(rnd, 700) + "\n>b2\n" + Dna.ComplementDNA(u[0] + "gattc" + u[1] + e + u[2]) + "\n", UTF_8);
        int first = u[0].length() + 5, place = u[1].length() + e.length() + u[2].length();
        for (String mode : new String[]{"-joint", "-collate"}) {
            for (String group : new String[]{"", "-pangroup=record"}) {
                Path out = Files.createDirectories(tmp.resolve("ins_out" + mode + group));
                String log = runMain(dir.toString(), mode, group, "-insertions", "-out=" + out);
                java.util.List<String> lines = Files.readAllLines(out.resolve("report_insertions.tsv"), UTF_8);
                String what = mode + " " + group;
                TestRunner.eq("one insertion " + what, 2, lines.size());
                String[] c = lines.get(1).split("\t", -1);
                TestRunner.eq("where it is " + what, "a1 " + (first + 1) + " " + (first + 507) + " 507", String.join(" ", c[2], c[3], c[4], c[5]));
                TestRunner.eq("its duplicated target " + what, "exact 5 GATTC", String.join(" ", c[11], c[12], c[13]));
                TestRunner.ok("the genomes are those of the pangenome report " + what, lines.getFirst().contains(group.isEmpty() ? "\ta.fa\tb.fa\t" : "\ta1\tb1\tb2\t"));
                TestRunner.eq("its place in the other genome " + what, "b2:" + place, c[c.length - 1]);
                TestRunner.ok("the console counts it " + what, log.contains("Repeats that at least one genome lacks: 1 (507 bp, 1 families)") && !log.contains("Warning"));
            }
            Path plain = Files.createDirectories(tmp.resolve("ins_plain" + mode));
            runMain(dir.toString(), mode, "-out=" + plain);
            TestRunner.ok("no table without the option " + mode, Files.exists(plain.resolve("report.gff")) && !Files.exists(plain.resolve("report_insertions.tsv")));
        }
        Files.copy(tmp.resolve("ins_out-joint").resolve("report_insertions.tsv"), dir.resolve("report_insertions.tsv"));
        TestRunner.ok("the table is not read as a sequence", runMain(dir.toString(), "-homology", "-insertions", "-out=" + tmp.resolve("ins_out-joint"))
                .contains("Skipped 1 previously generated"));
        Path single = Files.createDirectories(tmp.resolve("ins_one"));
        Files.copy(dir.resolve("a.fa"), single.resolve("a.fa"));
        TestRunner.ok("one sequence has nothing to be compared with", runMain(single.toString(), "-joint", "-insertions", "-out=" + single)
                .contains("-insertions has nothing to compare") && !Files.exists(single.resolve("report_insertions.tsv")));
        for (String mode : new String[]{"-homology", "-joint -maskonly", "-vector", "-extract"}) {
            java.util.List<String> args = new java.util.ArrayList<>(java.util.List.of(dir.toString(), "-insertions", "-out=" + Files.createDirectories(tmp.resolve("ins_none"))));
            args.addAll(java.util.List.of(mode.split(" ")));
            TestRunner.ok("-insertions warns with " + mode, runMain(args.toArray(String[]::new)).contains("-insertions has no effect here"));
        }
    }

    /** -joint on one file: its records are searched together, and written as in the run of a folder that holds the file. */
    private static void jointFile(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("jf_in"));
        Random rnd = new Random(47);
        String e = randomDna(rnd, 800), f = randomDna(rnd, 600);
        // e has one copy in each of two records, f two copies in the third; two records are too short for a repeat
        Files.writeString(dir.resolve("a.fa"), ">r1 first\n" + randomDna(rnd, 1200) + e + randomDna(rnd, 900) + "\n>tiny\nacgt\n>r2\n"
                + randomDna(rnd, 700) + Dna.ComplementDNA(e) + randomDna(rnd, 1100) + "\n>none\n\n>r3\n"
                + randomDna(rnd, 500) + f + randomDna(rnd, 400) + f + randomDna(rnd, 300) + "\n", UTF_8);
        String file = dir.resolve("a.fa").toString();
        Path each = Files.createDirectories(tmp.resolve("jf_each")), joint = Files.createDirectories(tmp.resolve("jf_joint"));
        TestRunner.ok("without -joint every record is searched on its own", !runMain(file, "-out=" + each).contains("Warning")
                && lowerCase(each.resolve("a.fa_1.msk")) == 0 && !Files.exists(each.resolve("a.fa_report.gff")));
        String log = runMain(file, "-joint", "-out=" + joint);
        TestRunner.ok("-joint takes one file", lastStatus == 0 && !log.contains("Warning"));
        TestRunner.eq("the copy in the first record is found", 800L, near(lowerCase(joint.resolve("a.fa_1_.msk")), 800));
        TestRunner.eq("and that in another", 800L, near(lowerCase(joint.resolve("a.fa_3_.msk")), 800));
        TestRunner.eq("and both copies in one record", 1200L, near(lowerCase(joint.resolve("a.fa_5_.msk")), 1200));
        java.util.List<String[]> rows = Files.readAllLines(joint.resolve("a.fa_report.gff"), UTF_8).stream()
                .map(l -> l.split("\t")).filter(c -> c.length > 6 && c[1].startsWith("CRP")).toList();
        TestRunner.eq("four copies in the table of all records", "r1 r2 r3 r3", String.join(" ", rows.stream().map(c -> c[0]).sorted().toList()));
        String[] one = rows.stream().filter(c -> c[0].equals("r1")).findFirst().orElseThrow(), two = rows.stream().filter(c -> c[0].equals("r2")).findFirst().orElseThrow();
        TestRunner.ok("the copies of both records are one family, on different strands", one[2].equals(two[2]) && !one[6].equals(two[6]));

        for (String more : new String[]{"", "-maskonly", "-insertions", "-pangroup=record", "-sensitive", "-gff3", "-normal"}) {
            Path a = Files.createDirectories(tmp.resolve("jf_a" + more.replace('=', '_'))), b = Files.createDirectories(tmp.resolve("jf_b" + more.replace('=', '_')));
            String said = runMain(file, "-joint", more, "-out=" + a);
            runMain(dir.toString(), "-joint", more, "-out=" + b);
            java.util.Map<String, String> folder = new java.util.TreeMap<>();
            outputs(b, dir).forEach((n, s) -> folder.put(n.startsWith("report") ? "a.fa_" + n : n, s.replace("report_pangenome", "a.fa_report_pangenome")));
            java.util.Map<String, String> own = outputs(a, dir);
            boolean records = more.equals("-pangroup=record");
            TestRunner.eq("-joint " + more + ": a pangenome report only of records", records ? 6 : 0, own.keySet().stream().filter(n -> n.contains("_pangenome")).count());
            TestRunner.ok("-joint " + more + " tells how to get it", (records || more.equals("-maskonly")) != said.contains("-pangroup=record compares its records"));
            folder.keySet().removeIf(n -> !records && n.contains("_pangenome"));
            TestRunner.ok("-joint " + more + " writes files and does not warn", own.containsKey("a.fa_5_.msk") && !said.contains("Warning"));
            TestRunner.eq("-joint " + more + " of a file and of its folder", "", difference(own, folder));
            TestRunner.ok("-joint " + more + ": the table of insertions only with its option", more.equals("-insertions") == own.containsKey("a.fa_report_insertions.tsv"));
        }

        // several files may have one output folder
        Files.copy(dir.resolve("a.fa"), tmp.resolve("jf_b.fa"));
        runMain(tmp.resolve("jf_b.fa").toString(), "-joint", "-out=" + joint);
        TestRunner.ok("the reports are named after the file", Files.exists(joint.resolve("a.fa_report.gff")) && Files.exists(joint.resolve("jf_b.fa_report.gff"))
                && !Files.exists(joint.resolve("report.gff")));
        runMain(file, "-joint");
        TestRunner.ok("without -out= they are beside it", Files.exists(dir.resolve("a.fa_report.gff")) && Files.exists(dir.resolve("a.fa_1_.gff")));
        TestRunner.ok("and are not read as sequences", runMain(dir.toString(), "-homology", "-out=" + tmp.resolve("jf_each")).contains("Target file: " + file)
                && lastStatus == 0 && !Files.exists(each.resolve("a.fa_1_.msk.msk")));

        // where there is nothing to join, the run is an ordinary one
        Path single = tmp.resolve("jf_one.fa"), ones = Files.createDirectories(tmp.resolve("jf_ones"));
        Files.writeString(single, ">x\n" + e + randomDna(rnd, 300) + e + "\n", UTF_8);
        String said = runMain(single.toString(), "-joint", "-insertions", "-out=" + ones);
        TestRunner.ok("a file of one sequence", said.contains("-joint and -insertions have no effect here: the file holds one sequence")
                && said.split("Warning").length == 2 && Files.exists(ones.resolve("jf_one.fa_1.gff")) && !Files.exists(ones.resolve("jf_one.fa_report.gff")));
        for (String mode : new String[]{"-readmask", "-extunique", "-extract"}) {
            String l = runMain(joint.resolve("a.fa_1_.msk").toString(), "-joint", mode, "-out=" + ones);
            TestRunner.ok("-joint " + mode + " warns", l.contains("-joint has no effect here: this mode does not mask sequences") && l.split("Warning").length == 2 && lastStatus == 0);
        }
    }

    /** {@code want} when {@code got} is no more than 20 bases off: blocks may end a few chance matches later. */
    private static long near(long got, long want) {
        return Math.abs(got - want) <= 20 ? want : got;
    }

    /** What follows {@code label} on every line that begins with it. */
    private static String numbers(String log, String label) {
        return log.lines().filter(l -> l.startsWith(label)).map(l -> l.substring(label.length())).toList().toString();
    }

    /** Runs {@code args} on both folders and compares what they write. */
    private static void same(Path tmp, String name, Path plain, Path packed, String... args) throws Exception {
        java.util.List<java.util.Map<String, String>> results = new java.util.ArrayList<>();
        for (Path in : new Path[]{plain, packed}) {
            Path out = Files.createDirectories(tmp.resolve("gz_out" + name + "_" + in.getFileName()));
            java.util.List<String> all = new java.util.ArrayList<>(java.util.List.of(in.toString()));
            for (String a : args) {
                all.add(in == packed && a.startsWith("-lib=") ? a + ".gz" : a);
            }
            all.add("-out=" + out);
            TestRunner.eq(name + " ends well", 0, status(all.toArray(String[]::new)));
            results.add(outputs(out, in));
        }
        TestRunner.ok(name + " writes files", !results.get(0).isEmpty());
        TestRunner.eq(name + " of compressed files", "", difference(results.get(0), results.get(1)));
    }

    /** Compresses the files of {@code from} into {@code to}. */
    private static Path pack(Path from, Path to) throws Exception {
        Files.createDirectories(to);
        try (var files = Files.list(from)) {
            for (Path f : files.toList()) {
                byte[] b = Files.readAllBytes(f);
                Files.write(to.resolve(f.getFileName() + ".gz"), InputFileTest.gzip(b, 0, b.length));
            }
        }
        return to;
    }

    /** The files of {@code out} without what differs between two equal runs: times, folders and .gz in names. */
    private static java.util.Map<String, String> outputs(Path out, Path in) throws Exception {
        java.util.Map<String, String> m = new java.util.TreeMap<>();
        try (var files = Files.list(out)) {
            for (Path f : files.toList()) {
                String s = Files.readString(f, java.nio.charset.StandardCharsets.ISO_8859_1);
                m.put(f.getFileName().toString().replace(".gz", ""), f.toString().endsWith(".png") ? s
                        : s.replaceAll("(?im)^.*\\b(time|duration)\\b.*$", "").replace(out.toString(), "").replace(in.toString(), "")
                                .replace(".gz", ""));
            }
        }
        return m;
    }

    /** The names of the files that differ. */
    private static String difference(java.util.Map<String, String> a, java.util.Map<String, String> b) {
        java.util.Set<String> names = new java.util.TreeSet<>(a.keySet());
        names.addAll(b.keySet());
        names.removeIf(n -> java.util.Objects.equals(a.get(n), b.get(n)));
        return String.join(" ", names);
    }

    /** Name, blocks, bases and longest block by ClusterID, from the rows of an annotation table. */
    private static String sums(java.util.List<String> rows) {
        java.util.Map<Integer, long[]> m = new java.util.TreeMap<>();
        java.util.Map<Integer, String> name = new java.util.HashMap<>();
        for (String r : rows) {
            String[] c = r.split("\t");
            if (c.length < 7 || c[0].equals("Seqid")) {
                continue;
            }
            int id = Integer.parseInt(c[2]);
            long length = Long.parseLong(c[5]);
            long[] v = m.computeIfAbsent(id, k -> new long[3]);
            v[0]++;
            v[1] += length;
            v[2] = Math.max(v[2], length);
            name.put(id, c[1]);
        }
        StringBuilder s = new StringBuilder();
        m.forEach((id, v) -> s.append(id).append(' ').append(name.get(id)).append(' ')
                .append(java.util.Arrays.toString(v)).append('\n'));
        return s.toString();
    }

    /** The same from a family table. */
    private static String sumsOf(java.util.List<String> table) {
        StringBuilder s = new StringBuilder();
        for (String l : table.subList(1, table.size())) {
            String[] c = l.split("\t");
            s.append(c[0]).append(' ').append(c[1]).append(" [").append(c[2]).append(", ").append(c[3])
                    .append(", ").append(c[7]).append("]\n");
        }
        return s.toString();
    }

    private static void combinedNames(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("names"));
        Files.writeString(dir.resolve("a.fa"), ">ra\n" + withRepeats(21, 4) + "\n", UTF_8);
        Files.writeString(dir.resolve("b.txt"), "Some notes on the project, nothing else.\n", UTF_8);
        Files.writeString(dir.resolve("c.fa"), ">rc\n" + withRepeats(22, 4) + "\n", UTF_8);
        for (String mode : new String[]{"-collate", "-joint", "-homology"}) {
            Path out = Files.createDirectories(tmp.resolve("names" + mode));
            runMain(dir.toString(), mode, "-out=" + out);
            TestRunner.ok(mode + " writes each genome under its own file name",
                    !Files.exists(out.resolve("b.txt.msk"))
                    && Files.readString(out.resolve("a.fa.msk"), UTF_8).startsWith(">ra ")
                    && Files.readString(out.resolve("c.fa.msk"), UTF_8).startsWith(">rc "));
            TestRunner.eq(mode + " does not fail because of a stray text file", 0, lastStatus);
        }

        // Regression: -collate and -joint ignored -maskonly without notice and ran in full.
        // The masks are those of the complete run, and nothing else is written.
        for (String mode : new String[]{"-collate", "-joint"}) {
            Path full = tmp.resolve("names" + mode);
            Path mask = Files.createDirectories(tmp.resolve("names" + mode + "-maskonly"));
            String log = runMain(dir.toString(), mode, "-maskonly", "-out=" + mask);
            TestRunner.eq(mode + " -maskonly ends well", 0, lastStatus);
            try (var list = Files.list(mask)) {
                TestRunner.eq(mode + " -maskonly writes the masks and nothing else", "[a.fa.msk, c.fa.msk]",
                        list.map(f -> f.getFileName().toString()).sorted().toList().toString());
            }
            TestRunner.ok(mode + " -maskonly writes the masks of a complete run",
                    Files.mismatch(full.resolve("a.fa.msk"), mask.resolve("a.fa.msk")) == -1
                    && Files.mismatch(full.resolve("c.fa.msk"), mask.resolve("c.fa.msk")) == -1);
            TestRunner.ok(mode + " -maskonly does not cluster", !log.contains("Clustering started"));
            TestRunner.eq(mode + " -maskonly prints the coverage of every genome", 2L,
                    log.lines().filter(x -> x.startsWith("Sequence coverage by repeats=")).count());
        }

        // -combinemask takes masks as its input: stopping after them would do nothing
        Path again = Files.createDirectories(tmp.resolve("names-combinemask"));
        String log = runMain(tmp.resolve("names-joint-maskonly").toString(), "-combinemask", "-maskonly", "-out=" + again);
        TestRunner.ok("-combinemask clusters whether or not -maskonly is given", log.contains("Clustering started"));
    }

    // ── The masking time in the reports ─────────────────────────────────────

    /**
     * Regression: the reports of -joint said 0 seconds, and those of -collate all gave the
     * time of the last file. A masker that waits makes the times of short sequences differ.
     */
    private static void maskingTimes(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("times"));
        String[] files = {dir.resolve("a").toString(), dir.resolve("b").toString(), dir.resolve("c").toString()};
        String[] seqs = {withRepeats(51, 4), withRepeats(52, 4), withRepeats(53, 4)};
        TotalRepeatsSearching s = new TotalRepeatsSearching();
        s.SetRepeatLen(19, 80, 19);
        s.SetFileNames(files);
        s.SetReportFile(dir.resolve("report").toString());

        int[] wait = {1050, 500, 500};
        int[] turn = {0};
        s.SetMasker(() -> slowMasker(wait[turn[0]++]));
        s.SetSequences(seqs.clone(), new String[]{"a", "b", "c"});
        String log = capture(() -> s.RunSynchronizingClassification(1, true));
        java.util.List<String> shown = log.lines().filter(x -> x.startsWith("Masking time taken: ")).toList();
        TestRunner.eq("-collate gives each report the masking time of its own file", shown.toString(),
                java.util.List.of(maskingTime(files[0]), maskingTime(files[1]), maskingTime(files[2])).toString());
        TestRunner.ok("-collate: the first file was the slow one: " + shown, seconds(shown.get(0)) >= 1);
        String all = maskingTime(dir.resolve("report").toString());
        TestRunner.ok("-collate gives the combined report the time of all files: " + all, seconds(all) >= 2);

        s.SetMasker(() -> slowMasker(1050));
        s.SetSequences(seqs.clone(), new String[]{"a", "b", "c"});
        log = capture(() -> s.RunCombining(1, true));
        all = maskingTime(dir.resolve("report").toString());
        TestRunner.ok("-joint gives the combined report the time of the shared masking: " + all,
                seconds(all) >= 1 && log.contains("\n" + all));
        TestRunner.eq("-joint gives every file the time of the shared masking", java.util.List.of(all, all, all).toString(),
                java.util.List.of(maskingTime(files[0]), maskingTime(files[1]), maskingTime(files[2])).toString());
    }

    /** The default masker, which first waits for {@code ms} milliseconds. */
    private static RepeatMasker slowMasker(int ms) {
        try {
            Thread.sleep(ms);
        } catch (InterruptedException e) {
            throw new IllegalStateException(e);
        }
        return new MaskingSequence();
    }

    /** The masking time that the annotation table of a file gives, as it is printed. */
    private static String maskingTime(String file) throws Exception {
        return Files.readAllLines(Path.of(file + ".gff"), UTF_8).stream()
                .filter(x -> x.startsWith("#Masking time taken: ")).findFirst().orElse("#none").substring(1);
    }

    private static long seconds(String line) {
        return Long.parseLong(line.replaceAll("\\D", ""));
    }

    /** The header of the combined report is about all files, not about the last one. */
    private static void combinedCoverage(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("coverage"));
        Random rnd = new Random(61);
        String gap = "n".repeat(700);
        Files.writeString(dir.resolve("a.fa"), ">a\n" + withRepeats(61, 9) + "ca".repeat(150) + randomDna(rnd, 200) + "\n", UTF_8);
        Files.writeString(dir.resolve("b.fa"), ">b\n" + randomDna(rnd, 1500) + gap + withRepeats(62, 3) + "\n", UTF_8);
        Files.writeString(dir.resolve("c.fa"), ">c\n" + randomDna(rnd, 9000) + withRepeats(63, 2) + "\n", UTF_8);
        Path masks = Files.createDirectories(tmp.resolve("coverage_masks"));
        double[] collated = null;
        for (String mode : new String[]{"-collate", "-joint", "-combinemask"}) {
            Path out = Files.createDirectories(tmp.resolve("coverage" + mode));
            Path in = mode.equals("-combinemask") ? masks : dir;
            String log = runMain(in.toString(), mode, "-out=" + out);
            double[] all = null;
            double[] sum = new double[4];
            double last = 0;
            try (var walk = Files.walk(out)) {
                for (Path p : walk.filter(f -> f.toString().endsWith(".gff")).sorted().toList()) {
                    double[] h = coverage(p);
                    if (!p.getFileName().toString().matches("[abc]\\..*")) {
                        all = h;
                        continue;
                    }
                    sum[0] += h[0];
                    sum[1] += h[1] * (h[0] - h[3]);
                    sum[2] += h[2] * (h[0] - h[3]);
                    sum[3] += h[3];
                    last = h[1];
                }
            }
            double known = sum[0] - sum[3];
            TestRunner.ok(mode + ": coverage of all files " + java.util.Arrays.toString(all), all != null
                    && all[0] == sum[0] && Math.abs(all[1] - sum[1] / known) < 0.011
                    && Math.abs(all[2] - sum[2] / known) < 0.011 && all[2] > 0 && all[3] == sum[3] && all[3] == 700
                    && Math.abs(all[1] - last) > 1);
            if (mode.equals("-collate")) {
                collated = all;
            } else if (mode.equals("-combinemask")) {
                TestRunner.eq("-combinemask gives the percentages of -collate",
                        java.util.Arrays.toString(collated), java.util.Arrays.toString(all));
            }
            TestRunner.ok(mode + " prints it too", log.contains("Combined: sequence gap (bp)=700 ("));
            if (mode.equals("-collate")) {
                for (String f : new String[]{"a.fa", "b.fa", "c.fa"}) {
                    Files.copy(out.resolve(f + ".msk"), masks.resolve(f + ".msk"));
                }
            }
        }
    }

    /** Length, repeats in %, STR in % and gaps in bases, from the header of an annotation table. */
    private static double[] coverage(Path gff) throws Exception {
        double[] v = new double[4];
        for (String l : Files.readAllLines(gff, UTF_8)) {
            int i = l.startsWith("#Sequence length") ? 0 : l.startsWith("#Sequence coverage") ? 1
                    : l.startsWith("#Short tandem") ? 2 : l.startsWith("#Sequence gap") ? 3 : -1;
            if (i >= 0) {
                v[i] = Double.parseDouble(l.replaceAll(".*=", "").replaceAll("[ %].*", "").replace(',', '.'));
            }
        }
        return v;
    }

    // ── -amask: the same rules and reports as the default masker ────────────

    private static void pairwise(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("amask"));
        Random rnd = new Random(41);
        String str = randomDna(rnd, 600) + "ca".repeat(100) + randomDna(rnd, 300) + "n".repeat(50) + randomDna(rnd, 300);
        Files.writeString(dir.resolve("s.fa"), ">s\n" + str + "\n", UTF_8);
        String log = runMain(dir.resolve("s.fa").toString(), "-amask", "-out=" + dir);
        java.util.List<String> rows = rowsOf(dir.resolve("s.fa_1.gff"));
        TestRunner.ok("-amask reports an STR once", rows.stream().anyMatch(r -> r.contains("\tSTR\t"))
                && rows.stream().noneMatch(r -> r.contains("\tUCRP\t")));
        TestRunner.ok("-amask counts gap bases exactly", log.contains("Sequence gap (bp)=50 "));

        Files.writeString(dir.resolve("g.fa"), ">g\n" + diverged(43) + "\n", UTF_8);
        log = runMain(dir.resolve("g.fa").toString(), "-amask", "-out=" + dir);
        String head = Files.readString(dir.resolve("g.fa.msk"), UTF_8).lines().findFirst().orElse("");
        String shown = log.lines().filter(x -> x.startsWith("Sequence coverage by repeats=")).findFirst().orElse("?");
        TestRunner.ok("the mask header gives the coverage that was printed",
                head.replace(" ", "").contains(shown.substring(shown.indexOf('=') + 1)));
        Path again = Files.createDirectories(tmp.resolve("amask_again"));
        runMain(dir.resolve("g.fa.msk").toString(), "-readmask", "-out=" + again);
        TestRunner.ok("-readmask reproduces the table of an -amask run",
                rowsOf(dir.resolve("g.fa_1.gff")).equals(rowsOf(again.resolve("g.fa.msk_1.gff"))));

        // Regression: -amask was silently ignored in the combined modes. The two genomes
        // hold one diverged copy each, so only a comparison between them finds it all.
        Path two = Files.createDirectories(tmp.resolve("amask_two"));
        String element = randomDna(rnd, 1500);
        Files.writeString(two.resolve("a.fa"), ">a\n" + randomDna(rnd, 500) + element + randomDna(rnd, 500) + "\n", UTF_8);
        Files.writeString(two.resolve("b.fa"), ">b\n" + randomDna(rnd, 500) + mutate(rnd, element, 0.12) + randomDna(rnd, 500)
                + "\n", UTF_8);
        for (String mode : new String[]{"-joint", "-homology"}) {
            Path out = Files.createDirectories(tmp.resolve("amask_two" + mode));
            runMain(two.toString(), mode, "-out=" + out);
            long plain = lowerCase(out.resolve("a.fa.msk"));
            runMain(two.toString(), mode, "-amask", "-out=" + out);
            long pairs = lowerCase(out.resolve("a.fa.msk"));
            TestRunner.ok(mode + " -amask masks the diverged copy in full: " + plain + " -> " + pairs,
                    pairs > 1350 && pairs < 1560 && plain < 1000);
        }
        TestRunner.ok("-amask warns in a mode that does not mask",
                runMain(dir.resolve("g.fa.msk").toString(), "-readmask", "-amask", "-out=" + again).contains("-amask has no effect"));
        Path fam = Files.createDirectories(tmp.resolve("amask_contain"));
        String g = Files.writeString(fam.resolve("f.fa"), ">f\n" + oldFamily(47) + "\n", UTF_8).toString();
        TestRunner.ok("-amask -contain gives no warning", !runMain(g, "-amask", "-contain", "-out=" + fam).contains("Warning"));
        long members = rowsOf(fam.resolve("f.fa_1.gff")).stream().filter(r -> r.contains("\tCRP\t3\t")).count();
        TestRunner.eq("-amask -contain gathers a diverged family", 20L, members);
    }

    /** Twenty copies of an 800 bp element, 7 % diverged each, every other one reversed. */
    private static String oldFamily(long seed) {
        Random rnd = new Random(seed);
        String element = randomDna(rnd, 800);
        StringBuilder sb = new StringBuilder(randomDna(rnd, 300));
        for (int i = 0; i < 20; i++) {
            String copy = mutate(rnd, element, 0.07);
            sb.append(i % 2 == 0 ? copy : Dna.ComplementDNA(copy)).append(randomDna(rnd, 300));
        }
        return sb.toString();
    }

    private static long lowerCase(Path msk) throws Exception {
        return Files.readString(msk, UTF_8).lines().filter(x -> !x.startsWith(">"))
                .flatMapToInt(String::chars).filter(Character::isLowerCase).count();
    }

    // ── A result read back gives the same families and the same figure ──────

    private static void readBack(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("back"));
        Files.writeString(dir.resolve("g.fa"), ">g\n" + diverged(31) + "\n", UTF_8);
        Path out = Files.createDirectories(tmp.resolve("back_run"));
        Path again = Files.createDirectories(tmp.resolve("back_again"));
        for (String measure : new String[]{"-vector", "-contain"}) {
            runMain(dir.resolve("g.fa").toString(), measure, "-out=" + out);
            java.util.List<String> rows = rowsOf(out.resolve("g.fa_1.gff"));
            TestRunner.ok("the test genome has STRs, single repeats and families " + measure,
                    rows.stream().anyMatch(r -> r.contains("\tSTR\t")) && rows.stream().anyMatch(r -> r.contains("\tCRP\t4\t")));
            runMain(out.resolve("g.fa.msk").toString(), "-readmask", measure, "-out=" + again);
            TestRunner.ok("-readmask reproduces the table of the run " + measure,
                    rows.equals(rowsOf(again.resolve("g.fa.msk_1.gff"))));
            TestRunner.eq("-readmask gives the percentages of the run " + measure,
                    java.util.Arrays.toString(coverage(out.resolve("g.fa_1.gff"))),
                    java.util.Arrays.toString(coverage(again.resolve("g.fa.msk_1.gff"))));
        }

        // Regression: the length was not found in the table, so every block was drawn at x = 0
        for (String ssr : new String[]{"-vector", "-nossr"}) {
            runMain(dir.resolve("g.fa").toString(), ssr, "-out=" + out);
            runMain(out.resolve("g.fa_1.gff").toString(), "-readgff", "-out=" + again);
            java.util.List<String> drawn = blocksOf(out.resolve("g.fa.svg"));
            TestRunner.ok("-readgff redraws the figure of the run " + ssr,
                    drawn.size() > 10 && drawn.equals(blocksOf(again.resolve("g.fa_1.gff.svg"))));
        }

        // the number beside a row is the ClusterID of the table
        java.util.Set<String> ids = new java.util.TreeSet<>();
        for (String r : rowsOf(out.resolve("g.fa_1.gff"))) {
            String[] f = r.split("\t");
            if (f.length > 6 && f[1].equals("CRP")) {
                ids.add(f[2]);
            }
        }
        java.util.Set<String> labels = new java.util.TreeSet<>();
        for (String l : Files.readAllLines(out.resolve("g.fa.svg"), UTF_8)) {
            if (l.contains("class=\"labelSmall\"")) {
                labels.add(l.replaceAll("<[^>]*>", "").trim());
            }
        }
        TestRunner.ok("figure labels are ClusterIDs", !ids.isEmpty() && ids.equals(labels));
    }

    private static java.util.List<String> blocksOf(Path svg) throws Exception {
        return Files.readAllLines(svg, UTF_8).stream()
                .filter(l -> l.contains("stroke-width=\"") || l.contains("labelSmall\" x"))
                .map(l -> l.replaceAll(" stroke-width=\"[^\"]*\"", "")).toList();   // the width depends on empty rows
    }

    // ── -lib: the best entry names the family, not the first acceptable one ─

    private static void library(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("lib"));
        String element = randomDna(new Random(41), 300);
        StringBuilder g = new StringBuilder();
        Random rnd = new Random(42);
        for (int c = 0; c < 5; c++) {
            g.append(randomDna(rnd, 250)).append(element);
        }
        Files.writeString(dir.resolve("g.fa"), ">g\n" + g + randomDna(rnd, 250) + "\n", UTF_8);
        String poor = mutate(rnd, element, 0.04);
        Files.writeString(dir.resolve("lib.ref"), ">poor\n" + poor + "\n>exact\n" + element + "\n", UTF_8);
        for (String measure : new String[]{"-vector", "-contain"}) {
            Path out = Files.createDirectories(tmp.resolve("lib" + measure));
            // the poor entry alone is acceptable, so only a comparison can reject it
            Files.writeString(dir.resolve("poor.ref"), ">poor\n" + poor + "\n", UTF_8);
            runMain(dir.resolve("g.fa").toString(), measure, "-lib=" + dir.resolve("poor.ref"), "-out=" + out);
            boolean acceptable = Files.readString(out.resolve("g.fa_1.gff"), UTF_8).contains("\t1:poor\t");
            runMain(dir.resolve("g.fa").toString(), measure, "-lib=" + dir.resolve("lib.ref"), "-out=" + out);
            String table = Files.readString(out.resolve("g.fa_1.gff"), UTF_8);
            TestRunner.ok("the best library entry names the family " + measure,
                    acceptable && table.contains("\t2:exact\t") && !table.contains(":poor\t"));
        }
    }

    // ── Exit status ─────────────────────────────────────────────────────────

    private static void exitStatus(Path tmp) throws Exception {
        Path dir = Files.createDirectories(tmp.resolve("status"));
        Path good = dir.resolve("g.fa");
        Files.writeString(good, ">g\n" + withRepeats(51, 3) + "\n", UTF_8);
        Path notes = dir.resolve("notes.txt");
        Files.writeString(notes, "Nothing but prose in here, no sequence.\n", UTF_8);
        String out = "-out=" + Files.createDirectories(tmp.resolve("status_out"));

        TestRunner.eq("a good run exits with 0", 0, status(good.toString(), "-maskonly", out));
        TestRunner.eq("a folder with a stray text file exits with 0", 0, status(dir.toString(), "-maskonly", out));
        TestRunner.eq("-help exits with 0", 0, status("-help"));
        TestRunner.eq("a missing input exits with 1", 1, status(dir.resolve("none.fa").toString()));
        TestRunner.eq("a file without sequence exits with 1", 1, status(notes.toString(), "-maskonly", out));
        TestRunner.eq("a missing library exits with 1", 1,
                status(good.toString(), "-maskonly", "-lib=" + dir.resolve("none.ref"), out));
        TestRunner.eq("-readgff of something else exits with 1", 1, status(notes.toString(), "-readgff", out));

        Path bad = Files.createDirectories(tmp.resolve("status_bad"));
        Files.write(bad.resolve("x.fa"), new byte[]{'>', 'x', '\n', (byte) 0xff, (byte) 0xfe});
        TestRunner.eq("an unreadable file exits with 1", 1, status(bad.resolve("x.fa").toString(), "-maskonly", out));
        TestRunner.eq("a comparison with nothing to compare exits with 1", 1, status(bad.toString(), "-collate", out));
        Path list = bad.resolve("list.txt");
        Files.writeString(list, "none1.msk none2.msk\n", UTF_8);
        TestRunner.eq("-maskscomp of missing masks exits with 1", 1, status(list.toString(), "-maskscomp", out));
        TestRunner.eq("a failure does not stick to the next run", 0, status(good.toString(), "-maskonly", out));
    }

    private static int status(String... args) throws Exception {
        runMain(args);
        return lastStatus;
    }

    /** Several families of diverged copies on both strands, with tandem tracts between and inside them. */
    private static String diverged(long seed) {
        Random rnd = new Random(seed);
        String[] family = new String[5];
        for (int f = 0; f < family.length; f++) {
            family[f] = randomDna(rnd, 400) + (f == 0 ? "ca".repeat(40) + randomDna(rnd, 200) : "");
        }
        StringBuilder sb = new StringBuilder();
        for (int c = 0; c < 60; c++) {
            String copy = mutate(rnd, family[c % family.length], 0.05);
            sb.append(randomDna(rnd, 150 + rnd.nextInt(200)));
            sb.append(c % 3 == 0 ? Dna.ComplementDNA(copy) : copy);
            if (c % 7 == 0) {
                sb.append("aat".repeat(30));
            }
        }
        return sb.toString();
    }

    private static String mutate(Random rnd, String s, double rate) {
        StringBuilder sb = new StringBuilder(s);
        for (int i = 0; i < sb.length(); i++) {
            if (rnd.nextDouble() < rate) {
                sb.setCharAt(i, "acgt".charAt(rnd.nextInt(4)));
            }
        }
        return sb.toString();
    }

    private static java.util.List<String> rowsOf(Path gff) throws Exception {
        return Files.readAllLines(gff, UTF_8).stream().filter(x -> !x.startsWith("#")).toList();
    }

    /** One random element repeated {@code copies} times between unique spacers. */
    private static String withRepeats(long seed, int copies) {
        Random rnd = new Random(seed);
        String element = randomDna(rnd, 300);
        StringBuilder sb = new StringBuilder();
        for (int c = 0; c < copies; c++) {
            sb.append(randomDna(rnd, 200)).append(element);
        }
        return sb.append(randomDna(rnd, 200)).toString();
    }

    /** The element of {@code withRepeats(seed, ...)} between spacers of its own. */
    private static String sharing(long seed, long spacerSeed, int copies) {
        String element = randomDna(new Random(seed), 300);
        Random rnd = new Random(spacerSeed);
        StringBuilder sb = new StringBuilder();
        for (int c = 0; c < copies; c++) {
            sb.append(randomDna(rnd, 200)).append(element);
        }
        return sb.append(randomDna(rnd, 200)).toString();
    }

    private static String randomDna(Random rnd, int n) {
        StringBuilder sb = new StringBuilder(n);
        for (int i = 0; i < n; i++) {
            sb.append("acgt".charAt(rnd.nextInt(4)));
        }
        return sb.toString();
    }

    /**
     * True when the table reports {@code seq}'s length, has rows, names
     * {@code name} in every row, and every forward-strand row carries that
     * record's own bases from Start to Stop.
     */
    private static boolean tableMatches(Path gff, String name, String seq) throws Exception {
        if (!Files.exists(gff)) {
            return false;
        }
        boolean lengthOk = false;
        int rows = 0;
        for (String line : Files.readAllLines(gff, UTF_8)) {
            if (line.equals("#Sequence length (bp)=" + seq.length())) {
                lengthOk = true;
            }
            String[] f = line.split("\t");
            if (line.startsWith("#") || f.length < 8 || f[0].equals("Seqid")) {
                continue;
            }
            rows++;
            if (!f[0].equals(name)) {
                return false;
            }
            if (f[6].equals("+")) {
                int start = Integer.parseInt(f[3]);
                int stop = Integer.parseInt(f[4]);
                // the sequence is the last field (column 9; Phase, column 8, is empty)
                if (f.length < 9 || !f[f.length - 1].equalsIgnoreCase(seq.substring(start - 1, stop))) {
                    return false;
                }
            }
        }
        return lengthOk && rows > 0;
    }

    // ── helpers ─────────────────────────────────────────────────────────────

    /** Runs {@code TotalRepeats.main} with stdout and stderr captured. */
    private static String runMain(String... args) throws Exception {
        return capture(() -> lastStatus = TotalRepeats.run(args));
    }

    private interface Body {

        void run() throws Exception;
    }

    /** What {@code body} prints. */
    private static String capture(Body body) throws Exception {
        PrintStream oldOut = System.out;
        PrintStream oldErr = System.err;
        ByteArrayOutputStream buf = new ByteArrayOutputStream();
        PrintStream cap = new PrintStream(buf, true, UTF_8);
        try {
            System.setOut(cap);
            System.setErr(cap);
            body.run();
        } finally {
            cap.flush();
            System.setOut(oldOut);
            System.setErr(oldErr);
        }
        return buf.toString(UTF_8);
    }

    static void deleteTree(Path root) {
        try (var walk = Files.walk(root)) {
            walk.sorted(Comparator.reverseOrder()).forEach(p -> {
                try {
                    Files.deleteIfExists(p);
                } catch (Exception ignored) {
                    // a leftover file is not a test failure
                }
            });
        } catch (Exception ignored) {
            // best effort only
        }
    }
}
