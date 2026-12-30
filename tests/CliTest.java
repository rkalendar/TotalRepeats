import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Comparator;
import java.util.Random;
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
            familyAlignment(tmp);
            combinedNames(tmp);
            maskingTimes(tmp);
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
        // -extunique writes FASTA-shaped records under .report, so an unfiltered
        // rerun would read them straight back in.
        Files.writeString(dir.resolve("g.fasta.report"), ">1-4\nacgt\n", UTF_8);
        Path out = Files.createDirectories(tmp.resolve("out2"));

        String log = runMain(dir.toString(), "-maskonly", "-out=" + out);
        TestRunner.ok("previous output is skipped in a normal run",
                log.contains("Skipped 6 previously generated output file(s)"));
        TestRunner.ok("the .report of -extunique is not read back as input",
                log.contains("Skipped 6"));

        // -readmask consumes .msk, so that one must NOT be skipped
        String log2 = runMain(dir.toString(), "-readmask", "-out=" + out);
        TestRunner.ok("readmask keeps .msk as input",
                log2.contains("Skipped 5 previously generated output file(s)"));

        // -readgff consumes .gff
        String log3 = runMain(dir.toString(), "-readgff", "-out=" + out);
        TestRunner.ok("readgff keeps .gff as input",
                log3.contains("Skipped 5 previously generated output file(s)"));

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

    private static void deleteTree(Path root) {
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
