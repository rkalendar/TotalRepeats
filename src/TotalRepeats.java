import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.File;
import java.io.FileReader;
import java.io.FileWriter;
import java.nio.file.Files;
import java.nio.file.InvalidPathException;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.stream.IntStream;

public class TotalRepeats {

    /** Release identifier, printed by -version, in the help header, at the start of
     *  every run and in the header of every annotation table, so that any output
     *  file can be traced to the build that produced it. */
    public static final String VERSION = "4.13.0";

    /** Boolean mode flags, canonical form: leading dashes stripped, lowercased. */
    private static final Set<String> KNOWN_FLAGS = Set.of(
            "amask", "nossr", "normal", "vector", "contain", "extunique",
            "maskonly", "readgff", "readmask", "maskscomp", "extract", "collate",
            "joint", "combinemask", "homology", "seqshow", "msa", "gff3", "bed", "landscape", "sensitive", "split", "insertions", "microsat", "density");

    /** key=value option keys, canonical form: leading dashes stripped, lowercased. */
    private static final Set<String> KNOWN_KEYS = Set.of(
            "out", "lib", "ref", "kmer", "sln", "gap", "imgx", "flanks", "flangs", "image", "pangroup", "msa", "landscape", "homology", "microsat", "density");

    /** Set by {@link #error}; decides the exit status. */
    private static boolean failed;
    /** Whether any input held a sequence / held none: one stray file in a folder is no failure. */
    private static boolean sequencesRead;
    private static boolean emptyInput;

    public static void main(String[] args) throws IOException {
        int status = run(args);
        if (status != 0) {
            System.exit(status);
        }
    }

    /** Runs one command line; 0 when everything asked for was done, 1 otherwise. */
    static int run(String[] args) throws IOException {
        failed = false;
        sequencesRead = false;
        emptyInput = false;
        execute(args);
        return (failed || (emptyInput && !sequencesRead)) ? 1 : 0;
    }

    /** Reports a problem on stderr and makes the program exit with a non-zero status. */
    private static void error(String message) {
        System.err.println(message);
        failed = true;
    }

    private static void execute(String[] args) throws IOException {
        if (args.length > 0) {
            if (isVersionRequest(args)) {
                System.out.println("TotalRepeats " + VERSION);
                return;
            }
            if (isHelpRequest(args)) { // -help, --help, -h, -?, /?, /h, help, usage, ...
                printHelp();
                return;
            }
            String infile = args[0]; // file path or Folder
            String reffile = "";

            // ── Fully token-based option parsing ─────────────────────────────
            // args[0] is the positional input path; every option is a SEPARATE
            // token in args[1..]. Each token is classified on its own and matched
            // EXACTLY after stripping any leading dashes — there is no substring
            // scan over a joined command line, so nothing inside the input path,
            // nor inside a -lib=/-ref=/-out= path value, can be mistaken for a mode.
            //   • a token WITHOUT '=' is a boolean flag  (-joint, joint, --joint → "joint")
            //   • a token WITH    '=' is a key=value pair: the part before the first
            //     '=' is the key (dash-stripped, lowercased); the whole remainder is
            //     the value (original case kept for paths). First occurrence wins.
            //   • an unrecognized option is reported on stderr and ignored (non-fatal).
            Set<String> flagSet = new HashSet<>();
            Map<String, String> opts = new HashMap<>();
            for (int ai = 1; ai < args.length; ai++) {
                String tok = args[ai];
                if (tok == null || tok.isEmpty()) {
                    continue;
                }
                String t = stripLeadingDashes(tok);
                if (t.isEmpty()) {   // token was only dashes ("-", "--") → ignore
                    continue;
                }
                int eq = t.indexOf('=');
                if (eq >= 0) {                                       // key=value option
                    String key = t.substring(0, eq).toLowerCase(Locale.ROOT);
                    if (KNOWN_KEYS.contains(key)) {
                        opts.putIfAbsent(key, t.substring(eq + 1));  // first occurrence wins; value case kept
                    } else {
                        System.err.println("Warning: unrecognized option ignored: " + tok);
                    }
                } else {                                            // boolean flag
                    String flag = t.toLowerCase(Locale.ROOT);
                    if (KNOWN_FLAGS.contains(flag)) {
                        flagSet.add(flag);
                    } else {
                        System.err.println("Warning: unrecognized option ignored: " + tok);
                    }
                }
            }
            int kmer = 19;   // optimal rules: kmer=18-19 seqlen=30...90, kmer=12-18 for short sequences
            int seqlen = 80;
            int gap = kmer + kmer;
            int width = 0;
            int hight = 0;
            int imaged = 10;               // 1...30
            int flanksshow = 0;
            int combine = 0;               // Two or more files analysed simultaneously.
            boolean amask = false;         // -amask: seed-and-extend pairwise masking instead of k-mer coverage
            boolean maskonly = false;      // The process of masking is performed without the use of clustering or annotation.
            boolean seqshow = false;
            boolean fastclustering = true; // Multithreaded clustering: ON by default; disabled by the -normal flag
            int clusterMode = SequencesClustering.MODE_PROFILE;   // -vector, the default: shared k-mers; 4-mer composition when they do not fit in the index
            boolean readmask = false;       // reading masked FASTA for clustering and annotation
            boolean extupmask = false;      // extraction of the UPPER blocks of the masked chromosome contain unique sequences.
            boolean readgff = false;
            boolean extract = false;        // Split a larger FASTA file into multiple FASTA files, works with single file or folder
            boolean maskfiles = false;      // A comparison analysis of masked files obtained from different software or algorithms.
            boolean ssrdetect = true;
            String outdir = "";             // output folder; default = folder of input file

            System.out.println("Current Directory: " + System.getProperty("user.dir"));
            System.out.println("Command-line arguments:");
            System.out.println("Target file or Folder: " + infile);

            if (opts.containsKey("out")) {
                outdir = opts.get("out").trim();
                File outFolder = new File(outdir);
                if (!outFolder.exists()) {
                    if (outFolder.mkdirs()) {
                        System.out.println("Output folder created: " + outFolder.getAbsolutePath());
                    } else {
                        error("Cannot create output folder: " + outdir + ". Using default.");
                        outdir = "";
                    }
                } else if (!outFolder.isDirectory()) {
                    error("Output path is not a folder: " + outdir + ". Using default.");
                    outdir = "";
                } else {
                    System.out.println("Output folder: " + outFolder.getAbsolutePath());
                }
            }

            if (opts.containsKey("lib") || opts.containsKey("ref")) {
                reffile = (opts.containsKey("lib") ? opts.get("lib") : opts.get("ref")).trim();
                File ref = new File(reffile);
                if (!ref.exists() || !ref.isFile()) {
                    error("Reference file does not exist: " + reffile);
                    reffile = "";
                } else {
                    System.out.println("Reference file found: " + ref.getAbsolutePath());
                }
            }
            if (flagSet.contains("amask")) { // seed-and-extend pairwise masking (MaskingPairwiseAlignmentSequence)
                amask = true;
            }
            if (flagSet.contains("nossr")) {
                ssrdetect = false;
            }
            if (flagSet.contains("normal")) { // Force single-threaded clustering. Clustering is multithreaded by default, which significantly accelerates grouping sequences into individual clusters; -normal disables that and uses the single-threaded path.
                fastclustering = false;
            }
            if (flagSet.contains("vector")) { // The DEFAULT: shared k-mers and their order; 4-mer composition only when there are too many k-mers for the index. The flag is still accepted so existing command lines keep working. No effect in -homology (which does not cluster).
                clusterMode = SequencesClustering.MODE_PROFILE;
            }
            if (flagSet.contains("contain")) { // Shared k-mers and their order whatever their number. Checked after -vector, so -contain wins when both are given.
                clusterMode = SequencesClustering.MODE_CONTAIN;
            }
            if (flagSet.contains("extunique")) { // write the UPPERCASE (unmasked) runs of a soft-masked input, filtered by -sln and -gap
                extupmask = true;
            }
            if (flagSet.contains("maskonly")) { // stop after the soft-masked FASTA: no clustering, annotation or figures
                maskonly = true;
            }
            if (flagSet.contains("readgff")) {
                readgff = true;
            }
            if (flagSet.contains("readmask")) {
                readmask = true;
            }
            if (flagSet.contains("maskscomp")) {
                maskfiles = true;
            }
            if (flagSet.contains("extract")) {
                extract = true;
            }
            if (flagSet.contains("collate")) {
                combine = 1;
            }
            if (flagSet.contains("joint")) {
                combine = 2;
            }           
            if (flagSet.contains("combinemask")) {
                combine = 3;
            }
            // -homology: mask all that occurs twice in the files; -homology=between: only what two files have
            boolean between = false;
            if (flagSet.contains("homology") || opts.containsKey("homology")) {
                combine = 4;
                String v = opts.getOrDefault("homology", "all").trim().toLowerCase(Locale.ROOT);
                switch (v) {
                    case "between" -> between = true;
                    case "all" -> between = false;
                    default -> System.err.println("Warning: -homology=" + v + " not recognised (use all or between); using all");
                }
            }
            // A single file is searched with -joint when it is to be masked; the other modes compare files.
            final boolean single = new File(infile).isFile();
            if (single && combine == 2 && (readmask || extupmask || readgff || extract || maskfiles)) {
                System.err.println("Warning: -joint has no effect here: this mode does not mask sequences");
                combine = 0;
            } else if (single && combine > 0 && combine != 2) {
                String mode = new String[]{"-collate", "-joint", "-combinemask", "-homology"}[combine - 1];
                System.err.println("Warning: " + mode + " has no effect here: it compares the files of a folder, and the input is a single file");
                combine = 0;
            }
            if (!reffile.isEmpty() && (maskonly || extupmask || readgff || extract || maskfiles || combine == 4)) {
                System.err.println("Warning: -lib has no effect here: this mode does not annotate repeats");
            }
            if (flagSet.contains("seqshow")) {
                seqshow = true;
            }
            if (amask && (readmask || extupmask || readgff || extract || maskfiles || combine == 3)) {
                System.err.println("Warning: -amask has no effect here: this mode does not mask sequences");
            }
            // -msa / -msa=N: align the copies of every family to its seed after clustering.
            int msa = -1;                  // -1 = off, 0 = every copy, N = the N longest copies
            if (opts.containsKey("msa")) {
                msa = StrToInt(opts.get("msa"));
            } else if (flagSet.contains("msa")) {
                msa = FamilyAlignment.DEFAULT_COPIES;
            }
            if (msa >= 0 && (maskonly || extupmask || readgff || extract || maskfiles || combine == 4)) {
                System.err.println("Warning: -msa has no effect here: this mode does not cluster repeats into families");
            }
            // -landscape / -landscape=N: the divergence of the copies of every family from its consensus.
            int landscape = -1;            // -1 = off, 0 = every copy, N = a sample of N copies
            if (opts.containsKey("landscape")) {
                landscape = StrToInt(opts.get("landscape"));
            } else if (flagSet.contains("landscape")) {
                landscape = RepeatDivergence.DEFAULT_COPIES;
            }
            if (landscape >= 0 && (maskonly || extupmask || readgff || extract || maskfiles || combine == 4)) {
                System.err.println("Warning: -landscape has no effect here: this mode does not cluster repeats into families");
            }
            final boolean sensitive = flagSet.contains("sensitive");   // look for old copies with the consensuses of the families
            if (sensitive && (maskonly || extupmask || readgff || extract || maskfiles || combine == 4)) {
                System.err.println("Warning: -sensitive has no effect here: this mode does not cluster repeats into families");
            }
            final boolean split = flagSet.contains("split");   // cut blocks that hold different elements
            if (split && (maskonly || extupmask || readgff || extract || maskfiles || combine == 4)) {
                System.err.println("Warning: -split has no effect here: this mode does not cluster repeats into families");
            }
            final boolean gff3 = flagSet.contains("gff3");   // -gff3, -bed: the blocks for genome browsers, beside each table
            final boolean bed = flagSet.contains("bed");
            if ((gff3 || bed) && (maskonly || extupmask || readgff || extract || maskfiles || combine == 4)) {
                System.err.println("Warning: -gff3 and -bed have no effect here: this mode writes no annotation table");
            }
            // -microsat / -microsat=10/6/5/5/5/5: the table of microsatellites.
            Microsatellites microsats = null;
            if (opts.containsKey("microsat") || flagSet.contains("microsat")) {
                int[] units = Microsatellites.MIN_UNITS;
                if (opts.containsKey("microsat")) {
                    units = Microsatellites.minUnits(opts.get("microsat"));
                    if (units == null) {
                        System.err.println("Warning: -microsat=" + opts.get("microsat") + " not recognised (six numbers, such as 10/6/5/5/5/5:"
                                + " the fewest units of 1 to 6 bp, at least 6/3/3/3/3/3, or 0 to leave one out); using 10/6/5/5/5/5");
                        units = Microsatellites.MIN_UNITS;
                    }
                }
                microsats = new Microsatellites(units);
                if (maskonly || extupmask || readgff || extract || maskfiles || combine == 4) {
                    System.err.println("Warning: -microsat has no effect here: this mode writes no annotation table");
                }
            }
            // -density / -density=50k/10: the share of repeats in windows along the sequences, for genome browsers.
            RepeatDensity.Plan density = null;
            if (opts.containsKey("density") || flagSet.contains("density")) {
                if (opts.containsKey("density")) {
                    density = RepeatDensity.plan(opts.get("density"));
                    if (density == null) {
                        System.err.println("Warning: -density=" + opts.get("density") + " not recognised (the length of the windows in bp, at least "
                                + RepeatDensity.LEAST_WINDOW + ", such as 50000, 50k or 1m, and behind a slash the number of families that have files"
                                + " of their own, at most " + RepeatDensity.MOST_FAMILIES + ", such as 50k/10); using 100k");
                    }
                }
                if (density == null) {
                    density = new RepeatDensity.Plan(RepeatDensity.DEFAULT_WINDOW, 0);
                }
                if (maskonly || extupmask || readgff || extract || maskfiles || combine == 4) {
                    System.err.println("Warning: -density has no effect here: this mode writes no annotation table");
                }
            }
            // -insertions: the repeats that a genome lacks where another has them
            final boolean insertions = flagSet.contains("insertions");
            if (insertions && (maskonly || extupmask || readgff || extract || maskfiles || combine < 1 || combine > 3)) {
                System.err.println("Warning: -insertions has no effect here: it compares the genomes of -joint, -collate or -combinemask");
            }
            // What one genome is in the pangenome report of a combined run: an input
            // file (all its records together — the default) or every record on its own.
            boolean panByFile = true;
            if (opts.containsKey("pangroup")) {
                String v = opts.get("pangroup").trim().toLowerCase(Locale.ROOT);
                switch (v) {
                    case "file", "genome" -> panByFile = true;
                    case "record", "seq", "sequence" -> panByFile = false;
                    default -> System.err.println("Warning: -pangroup=" + v
                            + " not recognised (use file or record); using file");
                }
            }
            imaged = clamp(intOpt(opts, imaged, "imgx"), 1, 30);            // matches documented -imgx=<1-30>
            flanksshow = clamp(intOpt(opts, flanksshow, "flanks", "flangs"), 0, 1000);
            kmer = clamp(intOpt(opts, kmer, "kmer"), 9, 21);                // documented range; upper bound also caps LongCountSet base-5 packing
            seqlen = Math.max(intOpt(opts, seqlen, "sln"), 1);              // block length must be >= 1
            // gap defaults to 2*kmer, recomputed AFTER kmer is parsed so -kmer without -gap scales correctly.
            gap = opts.containsKey("gap") ? StrToInt(opts.get("gap")) : kmer + kmer;
            if (opts.containsKey("image")) { // image=40000x5000
                String[] d = opts.get("image").toLowerCase(Locale.ROOT).split("x");
                if (d.length > 1) {
                    width = StrToInt(d[0]);
                    hight = StrToInt(d[1]);
                    if (hight == 0 || width == 0) {
                        width = 0;
                        hight = 0;
                    }
                }
            }

            File folder = new File(infile);
            if (folder.exists() && (folder.isDirectory() || folder.isFile())) {
                if (folder.isDirectory()) {
                    File[] files = folder.listFiles();
                    if (files == null) {
                        error("Cannot read directory: " + folder.toString());
                        return;
                    }
                    if (files.length == 0) {
                        error("No files: " + folder.toString());
                        return;
                    }
                    int k = -1;
                    int skipped = 0;
                    String[] filelist = new String[files.length];
                    for (File file : files) {
                        if (file.isFile()) {
                            if (isOwnOutput(file.getName(), readgff, readmask, extupmask, combine)) {
                                skipped++;   // a report/image this tool wrote earlier: not an input
                                continue;
                            }
                            filelist[++k] = file.getAbsolutePath();
                        }
                    }
                    if (skipped > 0) {
                        System.out.println("Skipped " + skipped
                                + " previously generated output file(s) in the input folder.");
                    }
                    if (k < 0) {
                        error("No input sequence files in: " + folder.toString());
                        return;
                    }

                    if (combine > 0) {
                        TotalRepeatsCombinedResult(combine, reffile, filelist, kmer, seqlen, gap, flanksshow, imaged, seqshow, width, hight, maskonly, amask, fastclustering, clusterMode, msa, landscape, sensitive, split, gff3, bed, microsats, density, ssrdetect, outdir, panByFile, between, insertions);
                        return;
                    }

                    if (extract) {
                        // one name set and one report for the whole folder, so a record
                        // named like one in an earlier file does not overwrite it
                        Set<String> used = new HashSet<>();
                        for (String nfile : filelist) {
                            if (nfile != null) {
                                try {
                                    ExtractFiles(nfile, outdir, used);
                                } catch (Exception e) {
                                    error("Failed to open file: " + nfile + " — " + e.getMessage());
                                }
                            }
                        }
                        return;
                    }

                    if (readmask) {
                        for (String nfile : filelist) {
                            if (nfile != null) {
                                try {
                                    ReadingMaskFile(nfile, reffile, kmer, seqlen, gap, flanksshow, imaged, seqshow, width, hight, fastclustering, clusterMode, msa, landscape, sensitive, split, gff3, bed, microsats, density, ssrdetect, outdir);
                                } catch (Exception e) {
                                    error("Failed to open file: " + nfile + " — " + e.getMessage());
                                }
                            }
                        }
                        return;
                    }

                    if (extupmask) {
                        for (String nfile : filelist) {
                            if (nfile != null) {
                                try {
                                    ReadingUpperMaskFile(nfile, seqlen, gap, outdir);
                                } catch (IOException e) {
                                    error("Failed to open file: " + nfile + " — " + e.getMessage());
                                }
                            }
                        }
                        return;
                    }

                    if (readgff) {
                        for (String nfile : filelist) {
                            if (nfile != null) {
                                try {
                                    ReadingGffFile(nfile, imaged, width, hight, outdir);
                                } catch (Exception e) {
                                    error("Failed to open file: " + nfile + " — " + e.getMessage());
                                }
                            }
                        }
                        return;
                    }

                    for (String nfile : filelist) {
                        if (nfile != null) {
                            try {
                                TotalRepeatsResult(nfile, reffile, kmer, seqlen, gap, flanksshow, imaged, seqshow, width, hight, maskonly, amask, fastclustering, clusterMode, msa, landscape, sensitive, split, gff3, bed, microsats, density, ssrdetect, outdir, false, false, false);
                            } catch (Exception e) {
                                error("Failed to open file: " + nfile + " — " + e.getMessage());
                            }
                        }
                    }

                } else {

                    if (maskfiles) {
                        ComparisionMaskFiles(infile, outdir);
                        return;
                    }
                    if (readmask) {
                        ReadingMaskFile(infile, reffile, kmer, seqlen, gap, flanksshow, imaged, seqshow, width, hight, fastclustering, clusterMode, msa, landscape, sensitive, split, gff3, bed, microsats, density, ssrdetect, outdir);
                        return;
                    }
                    if (readgff) {
                        ReadingGffFile(infile, imaged, width, hight, outdir);
                        return;
                    }
                    if (extract) {
                        ExtractFiles(infile, outdir, new HashSet<>());
                        return;
                    }
                    if (extupmask) {
                        ReadingUpperMaskFile(infile, seqlen, gap, outdir);
                        return;
                    }

                    TotalRepeatsResult(infile, reffile, kmer, seqlen, gap, flanksshow, imaged, seqshow, width, hight, maskonly, amask, fastclustering, clusterMode, msa, landscape, sensitive, split, gff3, bed, microsats, density, ssrdetect, outdir, combine == 2, !panByFile, insertions);
                }
            } else {
                // No file or folder to analyse: report the problem and show usage.
                System.err.println();
                error("ERROR: input file or folder not found: " + infile);
                System.err.println("There is no sequence file to analyse. Provide the input path as the first argument.\n");
                printHelp();
            }
        } else {
            printHelp();
        }
    }

    /**
     * Returns {@code true} if the command line asks for the release identifier.
     * Recognised case-insensitively, anywhere in the argument list:
     * {@code -version}, {@code --version}, {@code -v}, {@code /version},
     * {@code version}.
     */
    private static boolean isVersionRequest(String[] args) {
        for (String arg : args) {
            if (arg != null) {
                switch (arg.trim().toLowerCase(Locale.ROOT)) {
                    case "-version", "--version", "-v", "/version", "version" -> {
                        return true;
                    }
                }
            }
        }
        return false;
    }

    /**
     * Returns {@code true} if the command line is an explicit request for help
     * or usage information. Recognised case-insensitively, anywhere in the
     * argument list: {@code -help}, {@code --help}, {@code -h}, {@code --h},
     * {@code -?}, {@code --?}, {@code /?}, {@code /h}, {@code /help},
     * {@code help}, {@code ?}, {@code -usage}, {@code --usage}, {@code /usage}.
     */
    private static boolean isHelpRequest(String[] args) {
        if (args == null) {
            return false;
        }
        for (String arg : args) {
            if (arg == null) {
                continue;
            }
            switch (arg.trim().toLowerCase(Locale.ROOT)) {
                case "-help", "--help", "-h", "--h", "-?", "--?", "/?", "/h", "/help", "help", "?", "-usage", "--usage", "/usage" -> {
                    return true;
                }
            }
        }
        return false;
    }

    private static void printHelp() {
        String jar = "java -jar /path/to/TotalRepeats.jar";
        String jarMem = "java -jar -Xms16g -Xmx32g /path/to/TotalRepeats.jar";

        String[] lines = {
            "TotalRepeats " + VERSION + " (2024-2027) by Ruslan Kalendar (ruslan.kalendar@helsinki.fi)",
            "https://github.com/rkalendar/TotalRepeats",
            "",
            "BASIC USAGE:",
            "  " + jar + " <input_file_or_folder> [options]",
            "  FASTA files may be gzip-compressed (.gz).",
            "",
            "HELP:",
            "  -help, --help, -h, -?, /?, /h    Show this help message and exit",
            "                                  (also shown when no input file is given)",
            "  -version, --version, -v          Print the release identifier and exit",
            "",
            "Options are matched as whole words, case-insensitively; the leading dash is",
            "optional (-kmer=19, kmer=19 and --KMER=19 are equivalent).",
            "",
            "CORE OPTIONS:",
            "  -kmer=<9-21>         K-mer size for repeat detection (default: 19)",
            "  -sln=<int>           Minimum repeat block length in bp (default: 80; can equal kmer)",
            "  -gap=<int>           Largest gap in bp bridged when merging repeated k-mers into one",
            "                       block (default: 2 x kmer)",
            "  -flanks=<0-1000>     Extend repeat flanks by N nucleotides in -seqshow output",
            "                       (default: 0; -flangs=<int> is accepted as an alias)",
            "",
            "IMAGE OPTIONS:",
            "  -image=<WxH>         Output image dimensions, e.g. -image=10000x300",
            "                       (default: auto-determined)",
            "  -imgx=<1-30>         Figure width scale; 1 = most compressed, 10 = default,",
            "                       20-30 = stretched for detailed inspection",
            "",
            "ANALYSIS MODES:",
            "  -maskonly            Generate the soft-masked FASTA only; skip clustering, annotation",
            "                       and figures (uses the least memory). Also with -collate",
            "                       and -joint",
            "  -amask               Mask by seed-and-extend pairwise comparison of repeated k-mer",
            "                       occurrences instead of k-mer coverage: diverged copies are",
            "                       masked in full (slower). Also with -collate, -joint, -homology",
            "  -seqshow             Write each repeat's sequence into the annotation table (default: off)",
            "  -msa, -msa=<int>     Align the copies of every repeat family to its seed (the longest",
            "                       copy) and write one aligned FASTA per family, <output>_msa/",
            "                       family_<ClusterID>.fasta, and the family consensus sequences,",
            "                       <output>.consensus.fasta (default: off). -msa takes the 500",
            "                       longest copies of a family, -msa=N the N longest, -msa=0 all",
            "  -sensitive           After clustering, search the sequence with the consensus of every",
            "                       family, and with the elements of -lib, for old, diverged copies",
            "                       that the masker missed; they are added to the families, the",
            "                       mask and all reports (default: off)",
            "  -split               Cut repeat blocks that hold different elements side by side, so",
            "                       that each comes into its own family (default: off)",
            "  -landscape           Measure how far the copies of every family have diverged from its",
            "                       consensus (Kimura distance), the measure of their age: a table of",
            "                       the families, a table and a figure of the bases by divergence",
            "                       (default: off)",
            "  -landscape=N         The same from N copies per family (default 1000; 0 = all copies)",
            "  -gff3                Also write the repeat blocks as GFF3, <output>.gff3, for genome",
            "                       browsers (IGV, JBrowse) and GFF3 tools; the .gff file is a table",
            "                       of its own format (default: off)",
            "  -bed                 Also write the repeat blocks as BED, <output>.bed, for genome",
            "                       browsers and bedtools (default: off)",
            "  -density, -density=<bp>",
            "                       Also write the share of repeats in windows along the sequences as",
            "                       bedGraph, <input>.density.bedgraph, for genome browsers: percent of",
            "                       the known bases, in windows of 100 kb or of the length given, such",
            "                       as -density=50000, 50k or 1m (default: off)",
            "  -density=100k/10     The same, and a file for the STRs and for each of the 10 largest",
            "                       families (at most 100), <input>.density.family_<ClusterID>.bedgraph;",
            "                       for a genome of many sequences together with -joint",
            "  -microsat            Also write a table of the microsatellites (units of 1-6 bp), one per",
            "                       input file, <input>.microsat.tsv: motif, number of units, place,",
            "                       purity, and the repeat block within 100 bp (default: off).",
            "                       With -joint, -collate or -combinemask of several genomes also the",
            "                       number of units of each in every genome, <report>_alleles.tsv",
            "  -microsat=10/6/5/5/5/5",
            "                       The same with other limits: the fewest units in a row without an",
            "                       error, for units of 1 to 6 bp (these are the default; 0 = none)",
            "  -nossr               Disable short tandem repeat (STR/SSR) detection (default: on)",
            "  -normal              Use single-threaded clustering (default: multithreaded, deterministic)",
            "  -vector              Cluster by the k-mers that blocks share and by their order: groups",
            "                       blocks of very different length (a short element contained in a",
            "                       long one) and diverged copies, on either strand. This is the",
            "                       DEFAULT (the flag is accepted for compatibility). Costs ~8 bytes",
            "                       per distinct k-mer per block, so a large combined run wants -Xmx;",
            "                       above 2.1 billion k-mers the 4-mer composition is compared instead",
            "  -contain             The same measure, but by k-mers whatever their number (slow above",
            "                       2.1 billion). Neither flag has an effect in -homology mode, which",
            "                       does not cluster",
            "",
            "COMPARATIVE / PANGENOME OPTIONS (they require a FOLDER as input, only -joint also takes a",
            "single file; the others are ignored with one, and an ordinary run is performed):",
            "  -collate             Mask each sequence on its own, then cluster all files jointly:",
            "                       per-file reports + combined report + pangenome report",
            "  -joint               One shared k-mer table over all files (repeats shared between",
            "                       files count), then joint clustering; same reports as -collate.",
            "                       With a single file: the same over its records (chromosomes, contigs)",
            "  -combinemask         Joint clustering of previously soft-masked (.msk) inputs;",
            "                       per-file reports + combined report + pangenome report",
            "  -homology            Mask every region homologous within or between the files and",
            "                       keep what is unique (single-copy) to each sequence",
            "  -homology=between    Mask only what other files have too; repeats within one file stay",
            "                       unmasked. With -pangroup=record, or one file: other records",
            "  -insertions          With -joint, -collate or -combinemask: list the repeats that one",
            "                       genome has and another lacks at the same place, with exact ends and",
            "                       target site duplications, <report>_insertions.tsv",
            "  -pangroup=<file|record>",
            "                       What one genome is for -insertions and -microsat and in the report of",
            "                       -collate / -joint / -combinemask: all records of an input file",
            "                       together (file, the default) or every FASTA record on its own (record).",
            "                       With a single file and -joint: record adds a pangenome report",
            "",
            "INPUT / OUTPUT OPTIONS:",
            "  -readmask            Load a soft-masked FASTA (one or more records) for clustering,",
            "                       annotation and figures without re-masking",
            "  -readgff             Load an annotation table written by TotalRepeats and redraw figures",
            "  -extract             Split a multi-record FASTA file (or a folder of them) into one",
            "                       FASTA file per record",
            "  -extunique           Extract the UPPERCASE (unique, non-repetitive) blocks of a masked",
            "                       sequence into <input>.report; runs closer than -gap are merged and",
            "                       only runs longer than -sln are kept",
            "  -maskscomp           Compare masking files produced by different software or algorithms",
            "  -lib=<path>          Annotate repeat families against a FASTA library of known repeats",
            "                       or genes, e.g. Repbase or Dfam (-ref=<path> is accepted as an alias);",
            "                       with -sensitive also look for copies of its sequences",
            "  -out=<path>          Path to output folder (default: the folder of the input file)",
            "",
            "EXAMPLES:",
            "  # Standard run, with repeat sequences and 100 bp flanks in the table:",
            "  " + jarMem + " <input> -seqshow -flanks=100",
            "",
            "  # Alignment and consensus of every repeat family:",
            "  " + jarMem + " <input> -msa",
            "",
            "  # Custom k-mer and block length:",
            "  " + jarMem + " <input> -kmer=18 -sln=100",
            "",
            "  # Directory input with a reference file:",
            "  " + jarMem + " /data/genomes/T2T-CHM13v2.0/ -ref=/data/test/humsub.ref -out=/data/report/",
            "",
            "  # Large genome assembly: allocate up to 64 GB RAM:",
            "  java -jar -Xms16g -Xmx64g /path/to/TotalRepeats.jar /data/genomes/Viscum_album/ -out=/data/report/",
            "",
            "  # Analyse all FASTA files in a directory:",
            "  java -jar -Xms16g -Xmx32g /path/to/TotalRepeats.jar /data/genomes/Aegilops_tauschii/",
            "",
            "  # One genome of many records, repeats searched in all of it together:",
            "  " + jarMem + " genome.fasta -joint",
            "",
            "  # Pangenome run grouping size-disparate homologous repeats (containment):",
            "  " + jarMem + " /data/genomes/ -joint -contain",
            "",
            "NOTE: Size the heap (-Xmx) to the input: a single record may be up to 2 GB, and a",
            "comparative run is limited only by RAM, not by the 2 GB single-sequence cap.",};

        for (String line : lines) {
            System.out.println(line);
        }
    }

    public static int StrToInt(String str) {
        StringBuilder r = new StringBuilder();
        int z = 0;
        r.append(0);
        for (int i = 0; i < str.length(); i++) {
            char chr = str.charAt(i);
            if (chr > 47 && chr < 58) {
                r.append(chr);
                z++;
                if (z > 10) {
                    break;
                }
            }
            if (chr == '.' || chr == ',') {
                break;
            }
        }
        // r is "0" followed by up to 11 digits, so it always fits in a long and
        // Long.parseLong never throws; clamp to int. (Integer.parseInt would throw
        // an uncaught NumberFormatException on 11-digit input, e.g. -kmer=999999999999.)
        long v = Long.parseLong(r.toString());
        return (v > Integer.MAX_VALUE) ? Integer.MAX_VALUE : (int) v;
    }

    /**
     * Returns {@code StrToInt} of the first present {@code key} in {@code opts}
     * (lenient digit parsing), or {@code def} if none of the keys is present. A
     * present key with an empty value yields 0, matching the old parser.
     */
    private static int intOpt(Map<String, String> opts, int def, String... keys) {
        for (String key : keys) {
            String v = opts.get(key);
            if (v != null) {
                return StrToInt(v);
            }
        }
        return def;
    }

    /**
     * True when {@code name} is a file this tool writes and that the CURRENT mode
     * cannot consume as input. Directory mode writes its results next to the input
     * unless {@code -out=} is given, so without this filter a second run over the
     * same folder would re-analyse its own output ({@code a.fasta.gff.gff.gff…}).
     *
     * <p>The test is mode-aware, because several of these extensions ARE valid
     * inputs elsewhere: {@code .gff} feeds {@code -readgff}, and {@code .msk} feeds
     * {@code -readmask}, {@code -extunique} and {@code -combinemask}. Images and the
     * pangenome reports are never inputs. Note that {@code .txt} is deliberately not
     * filtered — plain FASTA input is routinely stored with that extension.
     */
    private static boolean isOwnOutput(String name, boolean readgff, boolean readmask,
            boolean extupmask, int combine) {
        String n = InputFile.plainName(name.toLowerCase(Locale.ROOT));   // also a compressed or indexed one
        if (n.endsWith(".png") || n.endsWith(".svg")) {
            return true;                                  // images: never an input
        }
        if (n.contains("_pangenome") && (n.endsWith(".txt") || n.endsWith(".tsv") || n.endsWith(".nwk"))) {
            return true;                                  // pangenome reports, matrices and tree
        }
        if (n.endsWith(FamilyAlignment.CONSENSUS_SUFFIX)) {
            return true;                                  // family consensus sequences written by -msa
        }
        if (n.endsWith(FamilyTable.SUFFIX) || n.endsWith(RepeatInsertions.SUFFIX) || n.endsWith(RepeatLandscape.FAMILIES_SUFFIX)
                || n.endsWith(RepeatLandscape.LANDSCAPE_SUFFIX)) {
            return true;                                  // tables of the families
        }
        if (n.endsWith(BrowserTracks.GFF3_SUFFIX) || n.endsWith(BrowserTracks.BED_SUFFIX)
                || RepeatDensity.isFile(n) || n.endsWith(MicrosatelliteTable.SUFFIX) || n.endsWith(MicrosatelliteAlleles.SUFFIX)) {
            return true;                                  // written by -gff3, -bed, -density and -microsat
        }
        if (n.endsWith(".report")) {
            // -extunique writes the extracted unique blocks as FASTA records under
            // this extension, so a second pass would happily read them back in.
            return true;
        }
        if (n.endsWith(".gff")) {
            return !readgff;                              // GFF is input only for -readgff
        }
        if (n.endsWith(".msk")) {                         // mask is input for these three
            return !(readmask || extupmask || combine == 3);
        }
        return false;
    }

    /** Removes every leading '-' from {@code t} (canonicalises -flag/--flag/flag). */
    private static String stripLeadingDashes(String t) {
        int i = 0;
        while (i < t.length() && t.charAt(i) == '-') {
            i++;
        }
        return t.substring(i);
    }

    private static int clamp(int v, int lo, int hi) {
        return (v < lo) ? lo : (v > hi) ? hi : v;
    }

    private static void printFastaFormatHelp() {
        emptyInput = true;
        System.out.println("There is no sequence(s).");
        System.out.println("File format in Fasta:\n>header\nsequence here\n\nIn FASTA format the line before the nucleotide sequence, called the FASTA definition line, must begin with a carat (\">\"), followed by a unique SeqID (sequence identifier).\nThe line after the FASTA definition line begins the nucleotide sequence.\n");
        System.out.println(">seq1\nactacatactacatcactctctctccgcacag\n");
    }

    private static void TotalRepeatsCombinedResult(int combine, String reffile, String[] filelist,
            int kmer, int seqlen, int gap, int flanksshow, int imgx, boolean seqshow,
            int width, int hight, boolean maskonly, boolean amask, boolean fst, int clusterMode, int msa, int landscape,
            boolean sensitive, boolean split, boolean gff3, boolean bed, Microsatellites microsats, RepeatDensity.Plan density, boolean ssr, String outdir, boolean panByFile, boolean between, boolean insertions) throws IOException {

        long startTime = System.nanoTime();

        List<String> seqs = new ArrayList<>();
        List<String> names = new ArrayList<>();
        List<String> fnames = new ArrayList<>();
        // For the pangenome report: which input file each record came from.
        List<Integer> recordFile = new ArrayList<>();
        List<String> fileLabels = new ArrayList<>();
        List<String> recordPath = new ArrayList<>();      // that file in the output folder

        String combinedFile = getReportFile(filelist, outdir);
        if (combinedFile != null) {
            System.out.println("Combined report path: " + combinedFile);
        } else {
            System.out.println("File list is empty or invalid.");
        }

        for (String nfile : filelist) {
            if (nfile == null) {
                continue;
            }

            try {
                FastaReader rf = (combine == 3)
                        ? FastaReader.fromPathRaw(Paths.get(nfile)) // without normalisation
                        : FastaReader.fromPath(Paths.get(nfile));   // with normalisation

                if (!rf.isEmpty()) {
                    sequencesRead = true;
                    System.out.println("The target file contains " + rf.getSequenceCount() + " sequence(s)");

                    names.addAll(rf.getNames());
                    seqs.addAll(rf.getSequences());
                    for (int i = 0; i < rf.getSequenceCount(); i++) {
                        recordFile.add(fileLabels.size());
                        recordPath.add(outdir == null || outdir.isEmpty() ? nfile : Paths.get(outdir).resolve(new File(nfile).getName()).toString());
                    }
                    fileLabels.add(new File(nfile).getName());

                    if (rf.getSequenceCount() > 1) {
                        for (int i = 0; i < rf.getSequenceCount(); i++) {
                            fnames.add(nfile + "_" + (i + 1) + "_");
                        }
                    } else {
                        fnames.add(nfile);
                    }

                    System.out.println("Target file: " + nfile);
                } else {
                    // no record, so no entry in fnames either: the lists run in parallel
                    System.out.println("No sequence in: " + nfile);
                    printFastaFormatHelp();
                }
            } catch (IOException e) {
                error("Failed to open file: " + nfile + " — " + e.getMessage());
            }
        }

        if (seqs.isEmpty()) {
            error("No sequences to analyse in the input folder.");
            return;
        }

        System.out.println("\nTotalRepeats " + VERSION + " - running...");
        System.out.println("kmer=" + kmer);
        System.out.println("Repeat block length =" + seqlen);

        String[] nms = names.toArray(String[]::new);
        String[] sqs = seqs.toArray(String[]::new);
        String[] fnms = fnames.toArray(String[]::new);

        // Per-file outputs must honour -out= the same way the single-file Run path does
        // (resolveOutputDir + File.getName). Each per-file base is built from the INPUT
        // path, so without this remap the per-file .gff/.png/.svg/.msk would be written
        // next to the input files, ignoring -out=. Here we move each base into the output
        // folder by its basename (the multi-record "_i_" suffix in the name is preserved).
        // When -out= is not given, the bases are left untouched, so each per-file report is
        // still written next to its own input, exactly as before. The combined report base
        // (combinedFile) already honours -out= via getReportFile, so it is left as is.
        if (outdir != null && !outdir.isEmpty()) {
            Path od = Paths.get(outdir);
            for (int i = 0; i < fnms.length; i++) {
                fnms[i] = od.resolve(new File(fnms[i]).getName()).toString();
            }
        }

        TotalRepeatsSearching s2 = new TotalRepeatsSearching();
        s2.SetSequences(sqs, nms);
        s2.SetRepeatLen(kmer, seqlen, gap);
        s2.SetShowSeq(seqshow);
        s2.SetFlanks(flanksshow);
        s2.SetFileNames(fnms);
        s2.SetInputFiles(recordPath.toArray(String[]::new));
        s2.SetReportFile(combinedFile);
        s2.SetMaskGenerate(maskonly);
        s2.SetPairwiseMask(amask);
        s2.SetSSRdetection(ssr);
        s2.SetClusterMode(clusterMode);
        s2.SetFamilyAlignment(msa);
        s2.SetLandscape(landscape);
        s2.SetSensitive(sensitive);
        s2.SetSplitting(split);
        s2.SetBrowserTracks(gff3, bed);
        s2.SetMicrosatellites(microsats);
        s2.SetDensity(density);
        s2.SetBetweenGenomes(between);
        s2.SetInsertions(insertions);
        if (panByFile) {
            s2.SetPangenomeGroups(recordFile.stream().mapToInt(Integer::intValue).toArray(),
                    fileLabels.toArray(String[]::new));
        }

        Path path = Paths.get(fnms[0]);
        Path parentDir = path.getParent();
        Path effectiveDir = (outdir != null && !outdir.isEmpty()) ? Paths.get(outdir) : parentDir;
        if (effectiveDir == null) {
            error("Cannot determine output directory for combined result.");
            return;
        }

        if (combine == 3) {
            String fileName = effectiveDir.resolve("combined").toString();
            System.out.println("Combined path: " + fileName);
            s2.SetFileName(fileName);
        }

        if (width > 0 && hight > 0) {
            s2.SetImage(width, hight);
        }

        if (!reffile.isEmpty()) {
            FastaReader ref = FastaReader.fromPath(Paths.get(reffile));
            s2.SetRefSequences(
                    ref.getSequences().toArray(String[]::new),
                    ref.getNames().toArray(String[]::new)
            );
            System.out.println("Reference file=" + reffile);
        }

        switch (combine) {
            case 1 ->
                s2.RunSynchronizingClassification(imgx, fst);
            case 2 ->
                s2.RunCombining(imgx, fst);
            case 3 ->
                s2.RunCombineMask(imgx, fst);
            case 4 ->
                s2.RunHomologyMasking(imgx);
        }

        long duration = (System.nanoTime() - startTime) / 1_000_000_000;
        System.out.println("Total duration: " + duration + " seconds\n");
    }

    /**
     * Analyses one file: every record on its own or, with {@code joint}, all its records together.
     * The file is one genome, so there is a pangenome report only when {@code records} are genomes.
     */
    private static void TotalRepeatsResult(String infile, String reffile, int kmer, int seqlen,
            int gap, int flanksshow, int imgx, boolean seqshow, int width, int hight,
            boolean maskonly, boolean amask, boolean fst, int clusterMode, int msa, int landscape, boolean sensitive, boolean split, boolean gff3, boolean bed, Microsatellites microsats, RepeatDensity.Plan density, boolean ssr, String outdir,
            boolean joint, boolean records, boolean insertions) {
        try {
            long startTime = System.nanoTime();

            FastaReader rf = FastaReader.fromPath(Paths.get(infile));

            if (rf.isEmpty()) {
                printFastaFormatHelp();
                return;
            }
            sequencesRead = true;

            System.out.println("\nTotalRepeats " + VERSION + " - running...");
            System.out.println("kmer=" + kmer);
            System.out.println("Repeat block length =" + seqlen);
            System.out.println("Target file: " + infile);
            if (rf.getSequenceCount() > 1) {
                System.out.println("Target FASTA sequences = " + rf.getSequenceCount());
            }

            TotalRepeatsSearching s2 = new TotalRepeatsSearching();
            s2.SetSequences(
                    rf.getSequences().toArray(String[]::new),
                    rf.getNames().toArray(String[]::new)
            );
            s2.SetRepeatLen(kmer, seqlen, gap);
            s2.SetMaskGenerate(maskonly);
            s2.SetPairwiseMask(amask);
            s2.SetShowSeq(seqshow);
            s2.SetSSRdetection(ssr);
            s2.SetClusterMode(clusterMode);
            s2.SetFamilyAlignment(msa);
            s2.SetLandscape(landscape);
            s2.SetSensitive(sensitive);
            s2.SetSplitting(split);
            s2.SetBrowserTracks(gff3, bed);
            s2.SetMicrosatellites(microsats);
            s2.SetDensity(density);
            s2.SetFlanks(flanksshow);
            final String base = resolveOutputDir(infile, outdir) + File.separator + new File(infile).getName();
            s2.SetFileName(base);

            if (width > 0 && hight > 0) {
                s2.SetImage(width, hight);
            }

            if (!reffile.isEmpty()) {
                FastaReader ref = FastaReader.fromPath(Paths.get(reffile));
                s2.SetRefSequences(
                        ref.getSequences().toArray(String[]::new),
                        ref.getNames().toArray(String[]::new)
                );
                System.out.println("Reference file=" + reffile);
            }

            if (joint && rf.getSequenceCount() > 1) {
                // the files of the records are named as in the run of a folder, those of all together after the file
                s2.SetFileNames(IntStream.rangeClosed(1, rf.getSequenceCount()).mapToObj(i -> base + "_" + i + "_").toArray(String[]::new));
                s2.SetInputFiles(Collections.nCopies(rf.getSequenceCount(), base).toArray(String[]::new));
                s2.SetReportFile(base + "_report");
                s2.SetPangenome(records);
                s2.SetInsertions(insertions);
                System.out.println("Combined report path: " + base + "_report");
                if (!records && !maskonly) {
                    System.out.println("The file is one genome, so there is no pangenome report; -pangroup=record compares its records");
                }
                s2.RunCombining(imgx, fst);
            } else {
                if (joint) {
                    System.err.println("Warning: " + (insertions ? "-joint and -insertions have" : "-joint has")
                            + " no effect here: the file holds one sequence");
                }
                if (density != null && density.families() > 0 && rf.getSequenceCount() > 1 && !maskonly) {
                    System.out.println("The families of every sequence are numbered anew, so each has density files of its own; -joint gives one per family");
                }
                s2.Run(imgx, fst);
            }

            long duration = (System.nanoTime() - startTime) / 1_000_000_000;
            System.out.println("Total duration: " + duration + " seconds\n");

        } catch (IOException e) {
            error("Error reading file: " + e.getMessage());
        }
    }

    public static long countLower(String text) {
        long lowercase = 0;
        for (int i = 0, n = text.length(); i < n; i++) {
            if (Character.isLowerCase(text.charAt(i))) {
                lowercase++;
            }
        }
        return lowercase;
    }

    private static void ReadingUpperMaskFile(String inputFile, int seqlen, int gap, String outdir) throws IOException {
        try {
            FastaReader rf = FastaReader.fromPathRaw(Paths.get(inputFile));

            if (rf.isEmpty()) {
                printFastaFormatHelp();
                return;
            }
            sequencesRead = true;

            System.out.println("\nTotalRepeats " + VERSION + " - running...");
            System.out.println("Target file: " + inputFile);
            if (rf.getSequenceCount() > 1) {
                System.out.println("Target FASTA sequences = " + rf.getSequenceCount());
            }

            TotalRepeatsSearching s2 = new TotalRepeatsSearching();
            s2.SetFileName(resolveOutputDir(inputFile, outdir) + File.separator + new File(inputFile).getName());
            s2.SetSequences(
                    rf.getSequences().toArray(String[]::new),
                    rf.getNames().toArray(String[]::new)
            );
            s2.RunUniquesMaskSaving(gap, seqlen);

        } catch (IOException e) {
            error("Error reading file: " + e.getMessage());
        }
    }

    /**
     * Splits {@code inputFile} into one FASTA file per record. {@code used} holds
     * the file names already written in this run (lower case) and is shared by
     * every file of a folder run; report.txt starts afresh until the run has
     * written a record, and is appended to after that.
     */
    private static void ExtractFiles(String inputFile, String outdir, Set<String> used) {
        String parentDir = resolveOutputDir(inputFile, outdir);
        Path input = Paths.get(inputFile);

        try (BufferedReader reader = InputFile.lines(input); BufferedWriter report = new BufferedWriter(new FileWriter(parentDir + File.separator + "report.txt", !used.isEmpty()))) {
            System.out.println("\nTotalRepeats " + VERSION + " - running...");
            long l = 0;
            long r = 0;
            int n = 0;
            String line;
            BufferedWriter writer = null;

            while ((line = reader.readLine()) != null) {
                line = InputFile.text(line);
                if (line.contains(">")) {
                    if (writer != null) {
                        writeExtractTotals(report, l, r);
                        writer.close();
                    }
                    n++;
                    String id = line.substring(line.indexOf('>') + 1).trim().split("\\s+")[0];
                    Path outputFile = extractTarget(parentDir, id, n, used, input);
                    if (!outputFile.getFileName().toString().equals(id + ".fasta")) {
                        System.out.println("Record " + n + " (" + id + ") saved as " + outputFile.getFileName());
                    }
                    writer = new BufferedWriter(new FileWriter(outputFile.toFile()));
                    writer.write(line);
                    writer.newLine();
                    report.write(line);
                    report.newLine();
                    l = 0;
                    r = 0;
                } else {
                    if (writer != null) {
                        writer.write(line);
                        writer.newLine();
                        l += line.length();
                        r += countLower(line);
                    }
                }
            }
            if (writer != null) {
                writer.close();
                writeExtractTotals(report, l, r);
            }
            System.out.println("File(s) processed successfully.");
        } catch (IOException e) {
            error("Error processing file: " + inputFile + " — " + e.getMessage());
        }
    }

    /** Length and soft-masked share of one extracted record, as listed in report.txt. */
    private static void writeExtractTotals(BufferedWriter report, long l, long r) throws IOException {
        report.write("Total length (nt)= " + l);
        report.newLine();
        report.write("Total masked length (nt)= " + r);
        report.newLine();
        report.write("Masked= " + String.format(Locale.ROOT, "%.2f", l > 0 ? (100.0 * r) / l : 0.0) + "%\n");
    }

    /**
     * The file that -extract writes record {@code n} to. Its identifier is made a
     * valid file name on every platform — NCBI identifiers carry '|', which
     * aborted the whole extraction on Windows — and unique within the run, so
     * two records sharing an identifier no longer overwrite each other. It is
     * never the input file itself, which a record named after its own file
     * (NC_017844.1 in NC_017844.1.fasta) would otherwise truncate while it is
     * being read.
     */
    private static Path extractTarget(String dir, String id, int n, Set<String> used, Path input) throws IOException {
        String base = id.replaceAll("[\\\\/:*?\"<>|\\p{Cntrl}]", "_");
        if (base.isEmpty()) {
            base = "record_" + n;
        } else if (base.matches("(?i)con|prn|aux|nul|com[1-9]|lpt[1-9]")) {
            base = "_" + base;   // device names Windows reserves whatever the extension
        }
        try {
            Paths.get(dir, base);
        } catch (InvalidPathException e) {           // letters this system cannot have in a name
            base = base.replaceAll("[^ -~]", "_");
        }
        Path out = Paths.get(dir, base + ".fasta");
        for (int k = 2; used.contains(out.getFileName().toString().toLowerCase(Locale.ROOT))
                || (Files.exists(out) && Files.isSameFile(out, input)); k++) {
            out = Paths.get(dir, base + "_" + k + ".fasta");
        }
        used.add(out.getFileName().toString().toLowerCase(Locale.ROOT));
        return out;
    }

    private static void ComparisionMaskFiles(String inputFile, String outdir) {
        String parentDir = resolveOutputDir(inputFile, outdir);
        try (BufferedReader reader = new BufferedReader(new FileReader(inputFile))) {
            System.out.println("\nTotalRepeats " + VERSION + " - running...");
            String line;
            StringBuilder sb = new StringBuilder();
            String saveFile = parentDir + File.separator + "result.txt";
            while ((line = reader.readLine()) != null) {
                String[] s = line.trim().split("[\t ]+");
                if (s.length > 1) {
                    String inputFile1 = parentDir + File.separator + s[0].trim();
                    String inputFile2 = parentDir + File.separator + s[1].trim();

                    FileMasksComparator fc = new FileMasksComparator();
                    StringBuilder result = fc.AnalysisFiles(inputFile1, inputFile2);
                    if (result.indexOf("ERROR: ") >= 0) {
                        error("Error comparing " + inputFile1 + " and " + inputFile2 + ": see " + saveFile);
                    }
                    sb.append(result).append("\n\n");
                }
            }
            try (BufferedWriter report = new BufferedWriter(new FileWriter(saveFile))) {
                report.write(sb.toString());
            }
            System.out.println("Files processed successfully.");
        } catch (IOException e) {
            error("Error processing mask comparison: " + e.getMessage());
        }
    }

    private static void ReadingMaskFile(String inputFile, String reffile, int kmer, int seqlen,
            int gap, int flanksshow, int imgx, boolean seqshow, int width, int hight,
            boolean fst, int clusterMode, int msa, int landscape, boolean sensitive, boolean split, boolean gff3, boolean bed, Microsatellites microsats, RepeatDensity.Plan density, boolean ssr, String outdir) {
        try {
            FastaReader rf = FastaReader.fromPathRaw(Paths.get(inputFile));

            if (rf.isEmpty()) {
                printFastaFormatHelp();
                return;
            }
            sequencesRead = true;

            System.out.println("\nTotalRepeats " + VERSION + " - running...");
            System.out.println("Target file: " + inputFile);
            if (rf.getSequenceCount() > 1) {
                System.out.println("Target FASTA sequences = " + rf.getSequenceCount());
            }

            TotalRepeatsSearching s2 = new TotalRepeatsSearching();
            s2.SetSequences(
                    rf.getSequences().toArray(String[]::new),
                    rf.getNames().toArray(String[]::new)
            );
            s2.SetRepeatLen(kmer, seqlen, gap);
            s2.SetShowSeq(seqshow);
            s2.SetSSRdetection(ssr);
            s2.SetClusterMode(clusterMode);
            s2.SetFamilyAlignment(msa);
            s2.SetLandscape(landscape);
            s2.SetSensitive(sensitive);
            s2.SetSplitting(split);
            s2.SetBrowserTracks(gff3, bed);
            s2.SetMicrosatellites(microsats);
            s2.SetDensity(density);
            s2.SetFlanks(flanksshow);
            s2.SetFileName(resolveOutputDir(inputFile, outdir) + File.separator + new File(inputFile).getName());

            if (width > 0 && hight > 0) {
                s2.SetImage(width, hight);
            }

            if (!reffile.isEmpty()) {
                FastaReader ref = FastaReader.fromPath(Paths.get(reffile));
                s2.SetRefSequences(
                        ref.getSequences().toArray(String[]::new),
                        ref.getNames().toArray(String[]::new)
                );
                System.out.println("Reference file=" + reffile);
            }

            s2.RunThroughMask(imgx, fst);

        } catch (IOException e) {
            error("Error reading file: " + e.getMessage());
        }
    }

    private static void ReadingGffFile(String inputGFFfile, int imgx, int width, int hight, String outdir) {
        try {
            System.out.println("\nTotalRepeats " + VERSION + " - running...");
            System.out.println("GFF file: " + inputGFFfile);
            TotalRepeatsSearching s2 = new TotalRepeatsSearching();
            s2.SetFileName(resolveOutputDir(inputGFFfile, outdir) + File.separator + new File(inputGFFfile).getName());
            if (width > 0 && hight > 0) {
                s2.SetImage(width, hight);
            }
            s2.RunThroughGFF(inputGFFfile, imgx);
        } catch (IOException e) {
            error("Error reading file: " + e.getMessage());
        }
    }

    /**
     * Returns the effective output directory for a given input file. Uses
     * outdir if specified; otherwise falls back to the input file's parent
     * folder.
     */
    private static String resolveOutputDir(String inputFile, String outdir) {
        if (outdir != null && !outdir.isEmpty()) {
            return outdir;
        }
        String parent = new File(inputFile).getParent();
        return (parent != null) ? parent : ".";
    }

    private static String getReportFile(String[] filelist, String outdir) {
        if (filelist == null || filelist.length == 0) {
            return "";
        }
        String dir = (outdir != null && !outdir.isEmpty()) ? outdir : resolveOutputDir(filelist[0], "");
        return dir + File.separator + "report";
    }

}
