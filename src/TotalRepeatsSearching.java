import java.io.BufferedWriter;
import java.io.FileWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.concurrent.CompletableFuture;
import java.util.concurrent.CompletionException;
import java.util.function.Supplier;
import java.util.stream.IntStream;

public final class TotalRepeatsSearching {

    public void SetSequences(String[] seq, String[] sname) {
        this.seq = seq;
        this.sname = new String[sname.length];
        for (int i = 0; i < sname.length; i++) {
            this.sname[i] = sname[i].split("\\s+", 2)[0];
        }
        nseq = seq.length;
    }

    /** The library; a tab in a name, as in those of Repbase, would shift the columns of the tables. */
    public void SetRefSequences(String[] refseq, String[] refsname) {
        this.refseq = refseq;
        this.refsname = Arrays.stream(refsname).map(n -> n.replace('\t', ' ')).toArray(String[]::new);
    }

    public void SetReportFile(String a) {
        ReportFilePath = a;
    }

    public void SetPangenome(boolean b) {
        this.pangenome = b;
    }

    /**
     * Defines what one genome is for the pangenome report of a combined run.
     * {@code recordGenome[i]} is the genome (input file) index of sequence record
     * {@code i}, and {@code genomeNames} names each genome. Pass {@code null} to
     * treat every record as its own genome.
     */
    public void SetPangenomeGroups(int[] recordGenome, String[] genomeNames) {
        this.panRecordGenome = recordGenome;
        this.panGenomeNames = genomeNames;
    }

    /** Whether a combined run lists the repeats that a genome lacks where another has them. */
    public void SetInsertions(boolean i) {
        insertions = i;
    }

    public void SetFileName(String a) {
        filePath = a;
    }

    public void SetFileNames(String[] n) {
        filesPath = n;
    }

    public void SetRepeatLen(int kmerln, int minlenseq, int gap) {
        this.kmerln = kmerln;
        if (this.kmerln < 9) {
            this.kmerln = 9;
        }
        if (this.kmerln > 21) {
            this.kmerln = 21;
        }
        this.gap = gap;
        if (this.gap < kmerln) {
            this.gap = kmerln;
        }
        this.minlenseq = minlenseq;
        if (this.minlenseq < kmerln) {
            this.minlenseq = kmerln;
        }
    }

    public void SetFlanks(int i) {
        flanks = i;
    }

    public void SetSSRdetection(boolean i) {
        SSRdetection = i;
    }

    public void SetMaskGenerate(boolean i) {
        MaskOnly = i;
    }

    /** Mask by pairwise extension of shared k-mers ({@code -amask}) instead of k-mer coverage. */
    public void SetPairwiseMask(boolean i) {
        pairwise = i;
        SetMasker(i ? MaskingPairwiseAlignmentSequence::new : MaskingSequence::new);
    }

    /** The source of maskers, one for each masking; the tests pass their own. */
    void SetMasker(Supplier<RepeatMasker> s) {
        maskers = s;
    }

    private RepeatMasker newMasker() {
        return maskers.get();
    }

    /** Which measure clusters the blocks: SequencesClustering.MODE_PROFILE / MODE_CONTAIN. */
    public void SetClusterMode(int i) {
        clusterMode = i;
    }

    /** Copies aligned per family for the -msa output: -1 = no alignment, 0 = every copy. */
    public void SetFamilyAlignment(int i) {
        msaCopies = i;
    }

    /** Whether the blocks are also written for genome browsers, as GFF3 and as BED. */
    public void SetBrowserTracks(boolean gff3, boolean bed) {
        writeGff3 = gff3;
        writeBed = bed;
    }

    /** The search for the table of microsatellites; null = no table. */
    public void SetMicrosatellites(Microsatellites search) {
        microsatellites = search;
    }

    /** The windows in which the share of repeats is written; null = it is not. */
    public void SetDensity(RepeatDensity.Plan plan) {
        densityPlan = plan;
    }

    /** The path of the input file of every record in the output folder, for the combined modes. */
    public void SetInputFiles(String[] paths) {
        inputFiles = paths;
    }

    /** Copies aligned per family for the -landscape output: -1 = none, 0 = every copy. */
    public void SetLandscape(int i) {
        landscapeCopies = i;
    }

    /** Whether the sequence is searched for old copies with the consensuses of the families. */
    public void SetSensitive(boolean i) {
        sensitive = i;
    }

    /** Whether blocks that hold different elements are cut before the clustering. */
    public void SetSplitting(boolean i) {
        splitting = i;
    }

    public void SetShowSeq(boolean i) {
        SeqShow = i;
    }

    public void SetImage(int w, int h) {
        if (w > 0) {
            iwidth = w;
        }
        if (h > 0) {
            iheight = h;
        }
    }

    // ── long-coordinate helpers for the combined (>2.1 Gb) run ──────────────────
    /**
     * Copies a LOCAL block array (pairs: start, length; lengths may be negative
     * for the reverse strand) into a GLOBAL long block array, shifting every
     * start by {@code sz}. Lengths (and their sign) are preserved. The input
     * array is not modified, so the caller can keep using the local coordinates
     * afterwards.
     */
    private long[] shiftToGlobal(int[] blocks, long sz) {
        long[] g = new long[blocks.length];
        for (int j = 0; j + 1 < blocks.length; j += 2) {
            g[j] = (long) blocks[j] + sz;   // start → global
            g[j + 1] = blocks[j + 1];       // length (sign preserved)
        }
        return g;
    }

    /** All of them one after another; joined at once, as an assembly may have many thousand records. */
    private static long[] concat(List<long[]> blocks) {
        final long[] all = new long[blocks.stream().mapToInt(b -> b.length).sum()];
        int n = 0;
        for (long[] b : blocks) {
            System.arraycopy(b, 0, all, n, b.length);
            n += b.length;
        }
        return all;
    }

    /**
     * Where a combined run gets its repeat blocks. The rest of the pipeline —
     * global long coordinates, joint clustering, the combined report and the
     * per-file slices — is identical either way, which is why the two modes
     * share {@link #runCombined}.
     */
    private enum CombineSource {
        /** Detect repeats in the sequences themselves ({@code -collate}). */
        SEQUENCES,
        /** Read repeats from soft-masked sequences supplied as input ({@code -combinemask}). */
        MASKS
    }

    /** Genome-wide analysis with each sequence masked individually, then clustered jointly. */
    public void RunSynchronizingClassification(int k, boolean fst) throws IOException {
        runCombined(k, fst, CombineSource.SEQUENCES);
    }

    /** Genome-wide analysis taking previously masked sequences as the input. */
    public void RunCombineMask(int k, boolean fst) throws IOException {
        runCombined(k, fst, CombineSource.MASKS);
    }

    /**
     * The shared body of the two combined modes. They differ only in how each
     * sequence is masked — see {@link CombineSource} — and in whether a per-file
     * mask is written, which only makes sense when this run produced it. Then
     * {@code -maskonly} ends the run after the masks.
     */
    private void runCombined(int k, boolean fst, CombineSource source) throws IOException {
        withFiles(() -> combineMasked(k, fst, source));
    }

    private void combineMasked(int k, boolean fst, CombineSource source) throws IOException {
        startTime = System.nanoTime();

        // Global coordinates are long: the concatenation of all sequences may exceed
        // the ~2.1 Gb int/String limit even though each individual chromosome fits in
        // a String. seqslen[i] is the cumulative global end of sequence i; u2/ssr2 are
        // the masked-repeat / STR blocks remapped to global coordinates.
        long[] seqslen = new long[nseq];
        final List<long[]> repeats = new ArrayList<>(), tandem = new ArrayList<>();

        // Per-sequence statistics, remembered for the individual report headers
        // (the per-file output is built afterwards as a slice of the combined run).
        double[] repStat = new double[nseq];
        double[] ssrStat = new double[nseq];
        double[] gapLenStat = new double[nseq];
        double[] gapPctStat = new double[nseq];
        long[] maskTime = new long[nseq];      // nanoseconds, STR search and masking
        long repBpAll = 0;                     // bases of all files together, for the combined report
        long ssrBpAll = 0;
        long gapBpAll = 0;

        String[] seqs = seq;     // keep the individual sequences for the per-file reports

        long sz = 0;
        for (int i = 0; i < nseq; i++) {
            long seqStart = System.nanoTime();   // this sequence's own masking clock
            repeatslen = 0;
            gapslen = 0;
            int l = seq[i].length();   // a single chromosome always fits in an int

            System.out.println("\n" + sname[i]);
            System.out.println("Target sequence length = " + l + " nt");

            // A mask-derived input carries its repeats as lower case, which the STR
            // detector must not read as a case distinction.
            final CompletableFuture<LowComplexitySequence2> strs = findStrs(source == CombineSource.MASKS ? seq[i].toLowerCase(Locale.ROOT) : seq[i]);

            int[] u;
            if (source == CombineSource.MASKS) {
                // The input is already masked: read the lower-case runs back out.
                MaskResult fc = new MaskResult();
                u = fc.ReadMask(seq[i], gap, minlenseq, resultOf(strs).MapBytes());
                repeatslen = fc.getRepeatsLen();
                gapslen = fc.getGaps();
            } else {
                RepeatMasker ms = newMasker();
                u = ms.mask(seq[i], () -> resultOf(strs).IntBlocks(), kmerln, minlenseq, gap);
                repeatslen = ms.repeatLength();
                gapslen = ms.gapsLength();
            }
            int[] ssr = resultOf(strs).IntBlocks();

            // Append this sequence's STR blocks to the combined run in GLOBAL long
            // coordinates (shift local starts by sz). The local ssr stays untouched.
            tandem.add(shiftToGlobal(ssr, sz));

            ssrglobal = resultOf(strs).GetTotalRepeats();
            repBpAll += (long) repeatslen;
            ssrBpAll += (long) ssrglobal;
            gapBpAll += (long) gapslen;
            repeatslen = percent(repeatslen, l - gapslen);
            ssrglobal = percent(ssrglobal, l - gapslen);
            gaps = percent(gapslen, l);
            System.out.println("Sequence coverage by repeats=" + String.format(Locale.ROOT, "%.2f", repeatslen) + "%");
            System.out.println("Short tandem repeat (STR) sequence coverage=" + String.format(Locale.ROOT, "%.2f", ssrglobal) + "%");
            System.out.println("Sequence gap (bp)=" + (int) gapslen + " (" + String.format(Locale.ROOT, "%.4f", gaps) + "%)");
            maskTime[i] = System.nanoTime() - seqStart;
            maskduration = maskTime[i] / 1_000_000_000;
            System.out.println("Masking time taken: " + maskduration + " seconds\n");

            // remember this sequence's own statistics for the individual report
            repStat[i] = repeatslen;
            ssrStat[i] = ssrglobal;
            gapLenStat[i] = gapslen;
            gapPctStat[i] = gaps;

            // Per-file mask is written from LOCAL coordinates over seq[i] — but only
            // when this run did the masking. In -combinemask the masks are the input,
            // so writing them back out would merely copy them.
            if (source == CombineSource.SEQUENCES && (MaskOnly || !sensitive)) {
                filePath = filesPath[i];
                files.add(0, masks().ownMask(i, u, ssr, COVERED));
            }

            // Append this sequence's masked-repeat blocks to the combined run (global).
            repeats.add(shiftToGlobal(u, sz));
            sz = sz + l;            // long accumulation (no int overflow at >2.1 Gb)
            seqslen[i] = sz;
        }

        printCombinedHeader(repBpAll, ssrBpAll, gapBpAll, sz);   // also for the combined report

        if (MaskOnly && source == CombineSource.SEQUENCES) {
            return;                 // masks and statistics are out
        }

        // Virtual concatenation: a SeqStore replaces String.join("", seq) and never
        // builds a single >2.1 Gb String, so the "Requested string length exceeds VM
        // limit" OutOfMemoryError can no longer occur here.
        SeqStore store = new SeqStore(seqs);
        long l = store.length();

        final long[] u2 = concat(repeats), ssr2 = concat(tandem);

        // Combined cluster table in GLOBAL long coordinates. Index 0 is the STR row
        // (matching the old bb[0]); ClusteringMaskingCombined then appends UCRP + the
        // families (so the row/colour/ClusterID layout is identical to before).
        ArrayList<long[]> bbL = new ArrayList<>();
        bbL.add(ssr2);

        System.out.println("\nClustering started...");
        ClusteringMaskingCombined(store, u2, fst, bbL);
        if (sensitive) {
            ArrayList<long[]> found = searchFamilies(store, bbL, fst);
            printCombinedHeader(repBpAll + foundBp, ssrBpAll, gapBpAll, l);
            seq = seqs;
            final RecordBlocks old = new RecordBlocks(bbL, seqslen), now = new RecordBlocks(found, seqslen), strs = new RecordBlocks(ssr2, seqslen);
            for (int i = 0; i < nseq; i++) {
                int[] before = blocksOf(old.of(i));
                int[] after = blocksOf(now.of(i));
                repStat[i] += percent(lengthOf(after) - lengthOf(before), seqs[i].length() - gapLenStat[i]);
                if (source == CombineSource.SEQUENCES) {
                    double all = repeatslen;
                    repeatslen = repStat[i];            // of this file, for the header of its mask
                    filePath = filesPath[i];
                    files.add(0, masks().ownMask(i, after, strs.firstOf(i), COVERED));
                    repeatslen = all;
                }
            }
            bbL = found;
        }

        if (bbL != null) {
            if (density != null) {
                density.share(bbL);
            }
            maskduration = Arrays.stream(maskTime).sum() / 1_000_000_000;   // of all files together

            // Combined report + picture use long coordinates and read the sequence
            // through the SeqStore (so SeqShow works across the whole concatenation).
            SavingGFFLong(ReportFilePath, l, seqslen, bbL, store);
            SavingFamilyTableLong(ReportFilePath, nseq + " sequences", bbL, store, (long) gapslen, fst);
            SavingFamiliesLong(ReportFilePath, bbL, store, sname, fst);
            SavingSVGLong(ReportFilePath, k, l, iwidth, iheight, seqslen, bbL);
            SavingPangenomeCombined(ReportFilePath, seqslen, bbL, l);   // pangenome: core / accessory / unique families
            SavingInsertions(ReportFilePath, store, bbL, fst);
            SavingAlleles(ReportFilePath, store, seqslen, bbL, fst);

            // --- Individual (per-file) reports and pictures ---
            // Built as exact slices of the COMBINED clustering so that each sequence's
            // individual report/picture matches its region in the combined one: the
            // same families keep the same cluster index (hence the same colour, row and
            // ClusterID) and reference labels; only the blocks are restricted to this
            // sequence and remapped to its own LOCAL int coordinates (always < 2.1 Gb),
            // which lets the unchanged int-based savers be reused as-is. refclust stays
            // the combined one (ordering is preserved).
            seq = seqs;                          // individual sequences (for SeqShow)
            final RecordBlocks local = new RecordBlocks(bbL, seqslen);
            for (int i = 0; i < nseq; i++) {
                int li = seqs[i].length();

                bb = local.of(i);                        // same order and count as in the combined run

                // restore this sequence's own statistics for the report header
                repeatslen = repStat[i];
                ssrglobal = ssrStat[i];
                gapslen = gapLenStat[i];
                gaps = gapPctStat[i];
                maskduration = maskTime[i] / 1_000_000_000;

                filePath = filesPath[i];
                SavingGFF(filesPath[i], i, li, new int[0]);
                SavingFigures(filesPath[i], k, i, li, new int[0]);
            }
        }
    }


    public void RunUniquesMaskSaving(int gap, int minLenSeq) throws IOException {
        for (int i = 0; i < nseq; i++) {

            // Compute runs of UPPERCASE (unique) once
            MaskResult mr = new MaskResult();
            int[] runs = mr.ReadUpperMask(seq[i], gap, minLenSeq); // [start0, len0, start1, len1, ...]

            // Pick output path
            final String maskedFile = (nseq == 1) ? (filePath + ".report") : (filePath + "_" + (i + 1) + ".report");
            System.out.println("Saving report file: " + maskedFile);
            Path out = Path.of(maskedFile);

            // Ensure parent directory exists (if any)
            Path parent = out.getParent();
            if (parent != null) {
                Files.createDirectories(parent);
            }

            try (BufferedWriter w = Files.newBufferedWriter(out, StandardCharsets.UTF_8)) {
                w.write(filePath);
                if (nseq > 1) {     // name the record this report belongs to
                    w.write(" ");
                    w.write(sname[i]);
                }
                w.write("\n");
                for (int j = 0; j + 1 < runs.length; j += 2) {
                    int start = runs[j];        // 0-based, inclusive
                    int len = runs[j + 1];

                    // Keep the threshold logic consistent with ReadUpperMask (>=)
                    if (len > minLenSeq && start > -1 && start + len <= seq[i].length()) {
                        // 1-based, inclusive coordinates for the header
                        int start1 = start + 1;
                        int end1 = start + len; // inclusive end, correct (not start + len - 1 + 1)
                        // Header
                        // Example: >12345-67890 
                        w.write(">");
                        w.write(Integer.toString(start1));
                        w.write("-");
                        w.write(Integer.toString(end1));
                        w.newLine();
                        w.write(seq[i], start, len);
                        w.newLine();
                    }
                }
            }
        }
    }

    /** Whether -homology masks only what other genomes have too, and not the repeats within one. */
    public void SetBetweenGenomes(boolean i) {
        between = i;
    }

    /**
     * The {@code -homology} mode: masks everything that occurs twice in the whole set, or, with
     * {@link #SetBetweenGenomes}, what occurs in at least two genomes. A genome is there what it is
     * in the pangenome report: an input file, or a record when so chosen or when there is one file.
     */
    public void RunHomologyMasking(int k) throws IOException {
        withQueue(this::maskHomology);
    }

    private void maskHomology() throws IOException {
        startTime = System.nanoTime();
        int[][] ssr = new int[nseq][];
        long[] seqslen = new long[nseq];   // global end offset of each sequence (for slicing u2)

        long sz = 0;
        for (int i = 0; i < nseq; i++) {
            LowComplexitySequence2 m1 = new LowComplexitySequence2();
            m1.FindAllSSRs(seq[i], telomers, SSRdetection);
            ssr[i] = m1.IntBlocks();
            sz += seq[i].length();
            seqslen[i] = sz;
        }

        // Global cross-sequence repeat masking with the single masker: ONE shared
        // k-mer map over ALL sequences (the same cross-sequence detection the former
        // MaskingSequences gave), returning GLOBAL long blocks. ssr holds the
        // STR blocks of every sequence. No >2.1 Gb String/array is ever built.
        final boolean byFile = panRecordGenome != null && panGenomeNames != null && panGenomeNames.length >= 2;
        RepeatMasker ms = newMasker();
        if (between) {
            final int[] genome = byFile ? panRecordGenome : IntStream.range(0, nseq).toArray();
            ms = pairwise ? new MaskingPairwiseAlignmentSequence(genome) : new MaskingSequence(genome);
            if (nseq < 2) {
                System.err.println("Warning: -homology=between has nothing to compare: the folder holds a single sequence");
            }
            System.out.println("Masking what occurs in at least two of the " + (byFile ? panGenomeNames.length + " files" : nseq + " records") + "\n");
        }
        final String covered = between ? "Sequence shared with other genomes" : "Sequence coverage by total repeats";
        long[] u2 = ms.maskCombined(seq, ssr, kmerln, minlenseq, gap);
        long repBpAll = ms.repeatLength();   // combined totals (used for the summary line)
        long gapBpAll = ms.gapsLength();

        final RecordBlocks local = new RecordBlocks(u2, seqslen);
        for (int i = 0; i < nseq; i++) {
            int l = seq[i].length();

            // per-sequence masked-repeat blocks, remapped to LOCAL int coordinates.
            // Identical to the old rs.get(i), since maskCombined emits the same blocks.
            int[] u = local.firstOf(i);

            statistics(seq[i], u, ssr[i]);
            System.out.println(sname[i]);
            System.out.println("Target sequence length = " + l + " nt");
            System.out.println(covered + "=" + String.format(Locale.ROOT, "%.2f", repeatslen) + "%");
            System.out.println("Short tandem repeat (STR) sequence coverage=" + String.format(Locale.ROOT, "%.2f", ssrglobal) + "%");
            System.out.println("Sequence gap (bp)=" + (int) gapslen + " (" + String.format(Locale.ROOT, "%.4f", gaps) + "%)\n");

            // filesPath[i] already names this record, so no record number is appended
            filePath = filesPath[i];
            files.add(0, between ? masks().ownMask(i, u, besideBlocks(ssr[i], u, gap), covered) : masks().ownMask(i, u, ssr[i], COVERED));
        }

        // Combined summary over all sequences.
        long effAll = (sz - gapBpAll > 0) ? (sz - gapBpAll) : sz;
        System.out.println((between ? "Combined share of such sequence=" : "Combined coverage by total repeats=") + String.format(Locale.ROOT, "%.2f", percent(repBpAll, effAll)) + "%");

        maskduration = (System.nanoTime() - startTime) / 1000000000;
        System.out.println("Masking time taken: " + maskduration + " seconds\n");
    }

    /**
     * The STRs that lie at most {@code gap} bases from a block, or from another such STR. An STR alone
     * tells nothing of common descent, so what stands around it decides whether it is shared.
     */
    static int[] besideBlocks(int[] str, int[] blocks, int gap) {
        final boolean[] beside = new boolean[str.length / 2];
        long end = Long.MIN_VALUE / 2;                 // of the last block or such STR before this one
        for (int i = 0, b = 0; i < beside.length; i++) {
            for (; b < blocks.length && blocks[b] <= str[2 * i]; b += 2) {
                end = Math.max(end, blocks[b] + blocks[b + 1]);
            }
            if (str[2 * i] - end <= gap) {
                beside[i] = true;
                end = str[2 * i] + str[2 * i + 1];
            }
        }
        long start = Long.MAX_VALUE;                   // of the first one after it
        for (int i = beside.length - 1, b = blocks.length - 2; i >= 0; i--) {
            for (; b >= 0 && blocks[b] >= str[2 * i]; b -= 2) {
                start = Math.min(start, blocks[b]);
            }
            beside[i] |= start - (str[2 * i] + str[2 * i + 1]) <= gap;
            if (beside[i]) {
                start = str[2 * i];
            }
        }
        return IntStream.range(0, str.length).filter(j -> beside[j / 2]).map(j -> str[j]).toArray();
    }

    /**
     * The {@code -joint} mode: one shared k-mer table over ALL sequences
     * ({@link MaskingSequence#maskCombined}), so a repeat whose copies lie in
     * different files is detected, then joint clustering, per-file reports and
     * the pangenome report. STR detection stays per sequence. No sequence is
     * ever concatenated, so the total may exceed 2.1 Gb. With {@code -maskonly}
     * the masks are written and the statistics printed, and that is all.
     */
    public void RunCombining(int k, boolean fst) throws IOException {
        withFiles(() -> combine(k, fst));
    }

    private void combine(int k, boolean fst) throws IOException {
        startTime = System.nanoTime();

        long[] seqslen = new long[nseq];
        final List<long[]> tandem = new ArrayList<>();      // STR blocks, GLOBAL long coords
        String[] seqs = seq;                // keep individual sequences for per-file output

        // ── 1) STR detection per sequence (intra-sequence; same as RunCombine) ──
        // ssr[i] are the LOCAL STR blocks fed to maskCombined (so STR positions are
        // excluded from repeat coverage, exactly like the single-sequence path).
        int[][] ssr = new int[nseq][];
        long sz = 0, ssrBpAll = 0;
        for (int i = 0; i < nseq; i++) {
            int l = seqs[i].length();       // a single chromosome always fits in an int
            System.out.println("\n" + sname[i]);
            System.out.println("Target sequence length = " + l + " nt");

            LowComplexitySequence2 m1 = new LowComplexitySequence2();
            m1.FindAllSSRs(seqs[i], telomers, SSRdetection);
            ssr[i] = m1.IntBlocks();
            tandem.add(shiftToGlobal(ssr[i], sz));
            ssrBpAll += m1.GetTotalRepeats();

            sz += l;
            seqslen[i] = sz;
        }
        final long[] ssr2 = concat(tandem);

        // ── 2) ONE global repeat masking over ALL sequences ──
        // Shared k-mer map across every sequence -> cross-sequence repeats detected;
        // no window crosses a junction -> no repeat spans a boundary. Equivalent to
        // "merge into one sequence, block junctions, mask once", but without building
        // a >2.1 Gb String/array. Returns blocks already in GLOBAL long coordinates.
        RepeatMasker ms = newMasker();
        long[] u2 = ms.maskCombined(seqs, ssr, kmerln, minlenseq, gap);
        long repBpAll = ms.repeatLength();
        long gapBpAll = ms.gapsLength();

        // ── combined header ──
        printCombinedHeader(repBpAll, ssrBpAll, gapBpAll, sz);
        maskduration = (System.nanoTime() - startTime) / 1_000_000_000;   // of all files together
        System.out.println("Masking time taken: " + maskduration + " seconds\n");

        // ── 3) per-file .msk from sliced LOCAL blocks ──
        if (MaskOnly || !sensitive) {
            saveMasks(seqslen, u2, ssr2);
        }

        if (MaskOnly) {
            final RecordBlocks repeats = new RecordBlocks(u2, seqslen);
            for (int i = 0; i < nseq; i++) {
                recordStatistics(i, seqs[i], repeats.firstOf(i), ssr[i]);
            }
            return;
        }

        // ── 4) clustering over the virtual concatenation + reports (long pipeline) ──
        SeqStore store = new SeqStore(seqs);
        long l = store.length();
        seq = seqs;

        ArrayList<long[]> bbL = new ArrayList<>();
        bbL.add(ssr2);                                  // index 0 = STR row (canonical layout)
        if (u2.length > 1) {
            System.out.println("Clustering started...");
            ClusteringMaskingCombined(store, u2, fst, bbL);
        }
        if (sensitive) {
            bbL = searchFamilies(store, bbL, fst);
            u2 = longBlocksOf(bbL);
            printCombinedHeader(repBpAll + foundBp, ssrBpAll, gapBpAll, sz);
            saveMasks(seqslen, u2, ssr2);
        }

        if (bbL != null) {
            if (density != null) {
                density.share(bbL);
            }
            SavingGFFLong(ReportFilePath, l, seqslen, bbL, store);
            SavingFamilyTableLong(ReportFilePath, nseq + " sequences", bbL, store, (long) gapslen, fst);
            SavingFamiliesLong(ReportFilePath, bbL, store, sname, fst);
            SavingSVGLong(ReportFilePath, k, l, iwidth, iheight, seqslen, bbL);
            SavingPangenomeCombined(ReportFilePath, seqslen, bbL, l);
            SavingInsertions(ReportFilePath, store, bbL, fst);
            SavingAlleles(ReportFilePath, store, seqslen, bbL, fst);
            savePerFileReports(k, seqs, seqslen, ssr2, u2, bbL);
        }
    }

// ─── shared private helpers (keep RunCombining short) ─────────────────────────
    /**
     * {@code part} as a percentage of {@code whole}. An empty or all-gap record
     * of a multi-FASTA has nothing to measure against and reads 0, not NaN.
     */
    private static double percent(double part, double whole) {
        return (whole > 0) ? (part * 100) / whole : 0;
    }

    private void printCombinedHeader(long repBp, long ssrBp, long gapBp, long lenAll) {
        long eff = (lenAll - gapBp > 0) ? (lenAll - gapBp) : lenAll;
        repeatslen = percent(repBp, eff);
        ssrglobal = percent(ssrBp, eff);
        gapslen = gapBp;
        gaps = percent(gapBp, lenAll);
        System.out.println("\nCombined: sequence coverage by repeats=" + String.format(Locale.ROOT, "%.2f", repeatslen) + "%");
        System.out.println("Combined: short tandem repeat (STR) sequence coverage=" + String.format(Locale.ROOT, "%.2f", ssrglobal) + "%");
        System.out.println("Combined: sequence gap (bp)=" + gapBp + " (" + String.format(Locale.ROOT, "%.4f", gaps) + "%)");
    }

    /** The masks of all files of a {@code -joint} run, from its GLOBAL blocks. */
    private void saveMasks(long[] seqslen, long[] u2, long[] ssr2) throws IOException {
        final RecordBlocks repeats = new RecordBlocks(u2, seqslen), strs = new RecordBlocks(ssr2, seqslen);
        for (int i = 0; i < nseq; i++) {
            filePath = filesPath[i];            // and stays so: the pangenome report falls back to it when it has no name of its own
            files.add(0, masks().ownMask(i, repeats.firstOf(i), strs.firstOf(i)));
        }
    }

    /**
     * Per-file reports as exact slices of the COMBINED clustering: the same
     * families keep the same cluster index, colour, {@code ClusterID} and
     * reference label as in the combined report; only the blocks are restricted
     * to one sequence and remapped to its own local int coordinates.
     */
    private void savePerFileReports(int k, String[] seqs, long[] seqslen,
            long[] ssr2, long[] u2, ArrayList<long[]> bbL) throws IOException {
        seq = seqs;
        final RecordBlocks local = new RecordBlocks(bbL, seqslen), repeats = new RecordBlocks(u2, seqslen), strs = new RecordBlocks(ssr2, seqslen);
        for (int i = 0; i < nseq; i++) {
            int li = seqs[i].length();
            recordStatistics(i, seqs[i], repeats.firstOf(i), strs.firstOf(i));

            bb = local.of(i);

            filePath = filesPath[i];
            SavingGFF(filesPath[i], i, li, new int[0]);
            SavingFigures(filesPath[i], k, i, li, new int[0]);
        }
    }

    /** Sets the coverage of one sequence by its blocks and STRs. Gaps are, as for the maskers, all that is not a, c, g or t. */
    private void statistics(String s, int[] u, int[] ssr) {
        final int l = s.length();
        long repBp = 0;
        for (int j = 1; j < u.length; j += 2) {
            repBp += Math.abs(u[j]);
        }
        long ssrBp = 0;
        for (int j = 1; j < ssr.length; j += 2) {
            ssrBp += Math.abs(ssr[j]);
        }
        long gapBp = 0;
        for (int p = 0; p < l; p++) {
            gapBp += (Tables.dx2[s.charAt(p)] == 4) ? 1 : 0;
        }
        final long eff = (l - gapBp > 0) ? (l - gapBp) : l;
        repeatslen = percent(repBp, eff);
        ssrglobal = percent(ssrBp, eff);
        gapslen = gapBp;
        gaps = percent(gapBp, l);
    }

    /** Sets and prints the statistics of record {@code i} of a combined run, from its LOCAL blocks. */
    private void recordStatistics(int i, String s, int[] u, int[] ssr) {
        statistics(s, u, ssr);
        final int l = s.length();

        System.out.println("\n" + sname[i]);
        System.out.println("Target sequence length = " + l + " nt");
        System.out.println("Sequence coverage by repeats=" + String.format(Locale.ROOT, "%.2f", repeatslen) + "%");
        System.out.println("Short tandem repeat (STR) sequence coverage=" + String.format(Locale.ROOT, "%.2f", ssrglobal) + "%");
        System.out.println("Sequence gap (bp)=" + (int) gapslen + " (" + String.format(Locale.ROOT, "%.4f", gaps) + "%)");
    }

    /**
     * Announces record {@code i} of a single-file run and tells whether it is
     * long enough to analyse. The label carries the record number that suffixes
     * its output files, so the statistics printed next can be matched to them;
     * a record that is too short says so instead of silently leaving a gap in
     * that numbering.
     */
    private boolean startRecord(int i, int l) {
        if (nseq > 1) {
            System.out.println("\nSequence " + (i + 1) + " of " + nseq + ": " + sname[i]);
        }
        if (l > minlenseq) {
            return true;
        }
        System.out.println("Skipped " + sname[i] + ": " + l + " nt is not longer than the minimal repeat block size ("
                + minlenseq + " nt); no output is written for it.");
        return false;
    }

    public void RunThroughMask(int k, boolean fst) throws IOException {
        withFiles(() -> runMaskedRecords(k, fst));
    }

    private void runMaskedRecords(int k, boolean fst) throws IOException {
        for (int i = 0; i < nseq; i++) {
            int l = seq[i].length();
            repeatslen = 0;
            ssrglobal = 0;
            gapslen = 0;
            bb = new ArrayList<>();

            if (startRecord(i, l)) {
                startTime = System.nanoTime();
                System.out.println("Target sequence length = " + l + " nt");

                LowComplexitySequence2 m1 = new LowComplexitySequence2();
                m1.FindAllSSRs(seq[i].toLowerCase(Locale.ROOT), telomers, SSRdetection);
                byte[] ssrmsk = m1.MapBytes();
                int[] ssr = m1.IntBlocks();
                ssrglobal = m1.GetTotalRepeats();
                bb.add(ssr);

                MaskResult fc = new MaskResult();
                int[] u = fc.ReadMask(seq[i], gap, minlenseq, ssrmsk);
                repeatslen = fc.getRepeatsLen();
                gapslen = fc.getGaps();

                repeatslen = percent(repeatslen, l - gapslen);
                ssrglobal = percent(ssrglobal, l - gapslen);
                gaps = percent(gapslen, l);

                System.out.println("Sequence coverage by repeats=" + String.format(Locale.ROOT, "%.2f", repeatslen) + "%");
                System.out.println("Short tandem repeat (STR) sequence coverage=" + String.format(Locale.ROOT, "%.2f", ssrglobal) + "%");
                System.out.println("Sequence gap (bp)=" + (int) gapslen + " (" + String.format(Locale.ROOT, "%.4f", gaps) + "%)\n");

                maskduration = (System.nanoTime() - startTime) / 1000000000;
                System.out.println("Time taken for mask analysis: " + maskduration + " seconds\n");

                if (u.length > 1) {
                    System.out.println("Clustering started...");
                    ClusteringMasking(seq[i], u, fst);
                    if (sensitive) {
                        SearchingFamilies(i, l, fst);
                    }
                }
                if (bb != null) {
                    SavingGFF("", i, l, new int[0]);
                    SavingFamilyTable(i, fst);
                    SavingFamilies(i, fst);
                    SavingFigures("", k, i, l, new int[0]);
                }
            }
        }
    }

    public void RunThroughGFF(String inputGFFfile, int k) throws IOException {
        withFiles(() -> drawTable(inputGFFfile, k));
    }

    private void drawTable(String inputGFFfile, int k) throws IOException {
        seq = new String[1];
        sname = new String[1];
        nseq = 1;
        int[] x = new int[1];
        startTime = System.nanoTime();

        OpenGFFfile fc = new OpenGFFfile(inputGFFfile);
        bb = fc.getData();
        x[0] = fc.getSeqLen();
        sname[0] = fc.getName();
        System.out.println("Target sequence length = " + x[0] + " nt");

        if (bb != null) {
            SavingFigures("", k, 0, x[0], x);
        }

    }

    public void Run(int k, boolean fst) throws IOException {
        withFiles(() -> runRecords(k, fst));
    }

    private void runRecords(int k, boolean fst) throws IOException {
        for (int i = 0; i < nseq; i++) {
            int l = seq[i].length();
            repeatslen = 0;
            ssrglobal = 0;
            gapslen = 0;
            bb = new ArrayList<>();

            if (startRecord(i, l)) {
                startTime = System.nanoTime();
                System.out.println("Target sequence length = " + l + " nt");

                final CompletableFuture<LowComplexitySequence2> strs = findStrs(seq[i]);
                RepeatMasker ms = newMasker();
                int[] u = ms.mask(seq[i], () -> resultOf(strs).IntBlocks(), kmerln, minlenseq, gap);
                int[] ssr = resultOf(strs).IntBlocks();
                ssrglobal = resultOf(strs).GetTotalRepeats();
                bb.add(ssr);
                repeatslen += ms.repeatLength();
                gapslen = ms.gapsLength();
                repeatslen = percent(repeatslen, l - gapslen);
                ssrglobal = percent(ssrglobal, l - gapslen);
                gaps = percent(gapslen, l);

                System.out.println("Sequence coverage by repeats=" + String.format(Locale.ROOT, "%.2f", repeatslen) + "%");
                System.out.println("Short tandem repeat (STR) sequence coverage=" + String.format(Locale.ROOT, "%.2f", ssrglobal) + "%");
                System.out.println("Sequence gap (bp)=" + (int) gapslen + " (" + String.format(Locale.ROOT, "%.4f", gaps) + "%)\n");

                maskduration = (System.nanoTime() - startTime) / 1000000000;
                System.out.println("Masking time taken: " + maskduration + " seconds\n");

                //   if (u.length > 1) {
                if (MaskOnly) {
                    SavingMask(i, u, ssr);
                } else {
                    if (!sensitive) {
                        SavingMask(i, u, ssr);
                    }
                    System.out.println("Clustering started...");
                    ClusteringMasking(seq[i], u, fst);
                    if (sensitive) {
                        SearchingFamilies(i, l, fst);
                        SavingMask(i, blocksOf(bb), ssr);
                    }
                }
                // }

                if (!MaskOnly && bb != null) {
                    SavingGFF("", i, l, new int[0]);
                    SavingFamilyTable(i, fst);
                    SavingFamilies(i, fst);
                    SavingFigures("", k, i, l, new int[0]);
                }
            }
        }
    }

    /** Looks for the short tandem repeats of a sequence, when it is long while the run goes on. */
    private CompletableFuture<LowComplexitySequence2> findStrs(String s) {
        final Supplier<LowComplexitySequence2> search = () -> {
            final LowComplexitySequence2 strs = new LowComplexitySequence2();
            strs.FindAllSSRs(s, telomers, SSRdetection);
            return strs;
        };
        return s.length() > FileQueue.LARGE ? CompletableFuture.supplyAsync(search) : CompletableFuture.completedFuture(search.get());
    }

    /** Waits for work that another thread does; what it failed with is thrown as it was. */
    static <T> T resultOf(CompletableFuture<T> work) {
        try {
            return work.join();
        } catch (CompletionException e) {
            switch (e.getCause()) {
                case Error x -> throw x;
                case RuntimeException x -> throw x;
                default -> throw e;
            }
        }
    }

    // Single-sequence clustering. A single sequence always fits in one String
    // (and therefore one int-addressable segment), so it is wrapped in a one-segment
    // SeqStore and the int block offsets are promoted to the global long coordinates
    // the new SequencesClustering expects. The long results are safely narrowed back
    // to int for bb (every coordinate here is < 2.1 Gb). For the >2.1 Gb combined
    // case use ClusteringMaskingCombined instead.
    private int ClusteringMasking(String seq, int[] z2, boolean fst) {
        SeqStore store = new SeqStore(new String[]{seq});
        long[] offsets = new long[z2.length];
        for (int t = 0; t < z2.length; t++) {
            offsets[t] = z2[t];
        }

        long[][] rows = clusters(store, offsets, fst);
        if (rows == null) {
            return -1;
        }

        for (long[] row : rows) {
            bb.add(Arrays.stream(row).mapToInt(v -> (int) v).toArray());
        }

        return bb.size();
    }

    // Combined clustering for the virtually-concatenated SeqStore: identical logic
    // to ClusteringMasking, but keeps GLOBAL long coordinates (the combined space can
    // exceed the ~2.1 Gb int limit). Cluster rows are appended to {@code bbL} in the
    // same order as the single-sequence path: index 0 is reserved by the caller for
    // the STR row, this method appends the UCRP row (cluster id 2) and then every
    // family (cluster ids 3..ncl), keeping empty rows as placeholders so that the
    // bb index aligns with the cluster id and with refclust exactly as before.
    private void ClusteringMaskingCombined(SeqStore store, long[] offsets, boolean fst,
            ArrayList<long[]> bbL) {
        long[][] rows = clusters(store, offsets, fst);
        if (rows != null) {
            bbL.addAll(Arrays.asList(rows));
        }
    }

    /** The unclustered blocks and then the families, as {@link #familyRows} gives them; null without any block. */
    private long[][] clusters(SeqStore store, long[] blocks, boolean fst) {
        final BlockSplitter splitter = splitting ? new BlockSplitter(store, minlenseq, fst) : null;
        long[] pieces = splitting ? splitter.cut(blocks) : blocks;
        SequencesClustering sc = new SequencesClustering(store, refseq, pieces, fst, clusterMode);
        for (int pass = 0; splitting && pass < BlockSplitter.PASSES && sc.getClusterCount() > 0; pass++) {
            final long[] finer = splitter.cut(pieces, familyRows(sc.getSequenceOffsets(), sc.getClusterIds(), sc.getClusterCount()));
            if (finer.length == pieces.length) {
                break;
            }
            pieces = finer;
            sc = sc.again(pieces);
        }
        refclust = sc.getReferenceIds(); // ID+1 for each cluster
        int ncl = sc.getClusterCount();
        if (ncl < 1) {
            return null;
        }
        long[][] rows = familyRows(sc.getSequenceOffsets(), sc.getClusterIds(), ncl);
        if (splitting) {
            rows = present(splitter.join(rows, r -> r + 2 < refclust.length && refclust[r + 2] > 0));
            int now = 0;
            for (long[] z : rows) {
                now += z.length / 2;
            }
            System.out.println("Blocks of different elements split: " + (now - blocks.length / 2) + " more blocks");
        }
        return rows;
    }

    /** The rows without the families that lost all blocks; the names in refclust move along. The last row is empty anyway. */
    private long[][] present(long[][] rows) {
        int n = 1;
        for (int r = 1; r < rows.length; r++) {
            if (rows[r].length > 0 || r == rows.length - 1) {
                rows[n] = rows[r];
                if (r + 2 < refclust.length) {
                    refclust[n + 2] = refclust[r + 2];
                }
                n++;
            }
        }
        refclust = Arrays.copyOf(refclust, Math.min(refclust.length, n + 2));
        return Arrays.copyOf(rows, Math.min(n, rows.length));
    }

    /**
     * The blocks of every cluster 2 .. ncl as start, length, start, length ..., in the order of
     * d; the length is negative for a reverse complement. Blocks without a cluster (id 0)
     * make up row 2. Takes one pass, however many clusters there are.
     */
    static long[][] familyRows(long[][] d, int[] q, int ncl) {
        final int[] size = new int[Math.max(3, ncl + 1)];
        for (int id : q) {
            size[(id == 0) ? 2 : Math.abs(id)] += 2;
        }
        final long[][] rows = new long[size.length - 2][];
        for (int j = 0; j < rows.length; j++) {
            rows[j] = new long[size[j + 2]];
        }
        final int[] at = new int[rows.length];
        for (int i = 0; i < q.length; i++) {
            final int j = (q[i] == 0) ? 0 : Math.abs(q[i]) - 2;
            rows[j][at[j]++] = d[i][0];
            rows[j][at[j]++] = (q[i] < 0) ? -d[i][1] : d[i][1];
        }
        return rows;
    }

    // ===================================================================

    /** The same as {@link #withQueue} for a run with figures, whose fonts are made ready meanwhile. */
    private void withFiles(FileQueue.Output work) throws IOException {
        fonts = null;
        if (!MaskOnly && sname != null) {
            final String[] names = sname;
            fonts = CompletableFuture.runAsync(() -> RepeatFigure.makeReady(names));
        }
        try (MicrosatelliteTable table = (microsatellites == null) ? null : new MicrosatelliteTable(microsatellites);
                RepeatDensity windows = (densityPlan == null) ? null : new RepeatDensity(densityPlan, SSRdetection)) {
            microsatelliteTable = table;
            density = windows;
            withQueue(work);
        }
    }

    /** Runs {@code work}, whose files are written meanwhile, and waits for the last of them. */
    private void withQueue(FileQueue.Output work) throws IOException {
        try (FileQueue queue = new FileQueue()) {
            files = queue;
            work.write();
        }
    }

    /**
     * The renderer for the current state of this run. A fresh instance is built
     * per figure because {@code bb} and {@code filePath} are reassigned as the
     * run walks through the input files.
     */
    private RepeatFigure figure() {
        return new RepeatFigure(bb, sname, filePath, nseq);
    }

    /**
     * The mask writer for the current file path. Built per file, like the other
     * helpers, so it sees {@code filePath} as it stands at that moment.
     */
    private MaskWriter masks() {
        return new MaskWriter(filePath, seq, sname, nseq, repeatslen);
    }

    /** Written while the search goes on, however long the record is: that takes one thread and no memory. */
    private void SavingMask(int n, int[] m, int[] ssr) throws IOException {
        files.add(0, masks().mask(n, m, ssr));
    }

    /**
     * The annotation writer for the current state of this run. Like
     * {@link #figure()} it is built per report, so it captures the coverage
     * statistics as they stand for the sequence being written.
     */
    private AnnotationWriter annotations() {
        return new AnnotationWriter(
                new AnnotationWriter.Inputs(seq, sname, filesPath, filePath, nseq, bb, refclust, refsname),
                new AnnotationWriter.Stats(kmerln, minlenseq, flanks, gap, SeqShow,
                        repeatslen, ssrglobal, gapslen, gaps, maskduration, startTime));
    }

    private void SavingGFF(String reportfile, int n, int l, int[] h) throws IOException {
        files.add(0, annotations().table(reportfile, n, l, h));         // line by line: one thread and no memory, too
        final String input = (inputFiles == null) ? filePath : inputFiles[n];
        if (microsatelliteTable != null) {
            microsatelliteTable.add(input, sname[n], seq[n], bb, refclust, refsname);
        }
        if (density != null) {
            density.add(input, filePath + "_" + (n + 1), sname[n], seq[n], bb, refclust, refsname);
        }
        if (writeGff3 || writeBed) {
            String base = reportfile.isEmpty() ? filePath + "_" + (n + 1) : reportfile;
            BrowserTracks tracks = new BrowserTracks(sname[n], l, bb, refclust, refsname);
            if (writeGff3) {
                tracks.writeGff3(base);
            }
            if (writeBed) {
                tracks.writeBed(base);
            }
        }
    }

    private void SavingGFFLong(String reportfile, long l, long[] h, ArrayList<long[]> bbL, SeqStore store) throws IOException {
        annotations().writeTableLong(reportfile, l, h, bbL, store);
    }

    /** The family table of one record, named like its annotation table. */
    private void SavingFamilyTable(int n, boolean fst) throws IOException {
        SavingFamilyTableLong(filePath + "_" + (n + 1), sname[n], longRows(), new SeqStore(new String[]{seq[n]}), (long) gapslen, fst);
    }

    private void SavingFamilyTableLong(String base, String title, ArrayList<long[]> rows, SeqStore store, long gapBp, boolean fst)
            throws IOException {
        List<FamilyTable.Row> table = new FamilyTable(store, refclust, refsname, gapBp, fst).write(base, rows);
        if (landscapeCopies >= 0) {
            long t0 = System.nanoTime();
            System.out.println("Measuring the divergence of the copies...");
            new RepeatLandscape(store.length() - gapBp).write(base, title, table,
                    new RepeatDivergence(store, landscapeCopies, fst).families(rows));
            System.out.println("Divergence time taken: " + (System.nanoTime() - t0) / 1_000_000_000 + " seconds\n");
        }
    }

    /** The -sensitive step: the clusters with the old copies that their consensuses and the elements of the library find. */
    private ArrayList<long[]> searchFamilies(SeqStore store, ArrayList<long[]> rows, boolean fst) {
        long t0 = System.nanoTime();
        byte[][] library = (refseq == null) ? new byte[0][] : Arrays.stream(refseq).map(FamilyAligner::encode).toArray(byte[][]::new);
        System.out.println("\nSearching for old copies with the consensuses of the families"
                + (library.length > 0 ? " and " + library.length + " elements of the library..." : "..."));
        FamilySearch search = new FamilySearch(store, minlenseq, fst);
        ArrayList<long[]> found = search.extend(rows, library, refclust);
        foundBp = search.addedBp();
        if (library.length > 0) {
            refclust = search.names();
            System.out.println("Families found only with the library: " + (found.size() - Math.max(2, rows.size())));
        }
        System.out.println("Added to the repeats: " + foundBp + " bp; blocks: " + (search.addedBlocks() < 0 ? "" : "+") + search.addedBlocks());
        System.out.println("Search time taken: " + (System.nanoTime() - t0) / 1_000_000_000 + " seconds");
        return found;
    }

    /** The same for record {@code i} of a single-file run, whose clusters and coverage it replaces. */
    private void SearchingFamilies(int i, int l, boolean fst) {
        ArrayList<long[]> found = searchFamilies(new SeqStore(new String[]{seq[i]}), longRows(), fst);
        bb = new RecordBlocks(found, new long[]{l}).of(0);
        repeatslen += percent(foundBp, l - gapslen);
        System.out.println("Sequence coverage by repeats=" + String.format(Locale.ROOT, "%.2f", repeatslen) + "%\n");
    }

    /** The repeat blocks of an annotation table by position, start and length, without the STRs. */
    private static long[] longBlocksOf(List<long[]> rows) {
        ArrayList<long[]> all = new ArrayList<>();
        for (long[] z : rows.subList(1, rows.size())) {
            for (int j = 0; j + 1 < z.length; j += 2) {
                all.add(new long[]{z[j], Math.abs(z[j + 1])});
            }
        }
        all.sort(Comparator.comparingLong(b -> b[0]));
        return all.stream().flatMapToLong(Arrays::stream).toArray();
    }

    private static int[] blocksOf(ArrayList<int[]> rows) {
        List<long[]> all = rows.stream().map(z -> Arrays.stream(z).asLongStream().toArray()).toList();
        return Arrays.stream(longBlocksOf(all)).mapToInt(v -> (int) v).toArray();
    }

    private static long lengthOf(int[] blocks) {
        long bp = 0;
        for (int j = 1; j < blocks.length; j += 2) {
            bp += blocks[j];
        }
        return bp;
    }

    /** The clusters of the current record with long coordinates. */
    private ArrayList<long[]> longRows() {
        ArrayList<long[]> rows = new ArrayList<>(bb.size());
        for (int[] z : bb) {
            rows.add(Arrays.stream(z).asLongStream().toArray());
        }
        return rows;
    }

    /** The -msa output of one record: aligned families and consensus, named like its table. */
    private void SavingFamilies(int n, boolean fst) throws IOException {
        if (msaCopies < 0) {
            return;
        }
        SavingFamiliesLong(filePath + "_" + (n + 1), longRows(), new SeqStore(new String[]{seq[n]}),
                new String[]{sname[n]}, fst);
    }

    private void SavingFamiliesLong(String base, ArrayList<long[]> rows, SeqStore store,
            String[] names, boolean fst) throws IOException {
        if (msaCopies >= 0) {
            new FamilyAlignment(store, names, refclust, refsname, msaCopies, fst).write(base, rows);
        }
    }

    /**
     * Pangenome analysis of the combined clustering. The clusters and record
     * boundaries are passed in global long coordinates, so the report is
     * produced at any size. Records are grouped into genomes as configured by
     * {@link #SetPangenomeGroups}; when that grouping yields fewer than two
     * genomes (a single multi-record file), every record is treated as a genome
     * instead, so a one-file run still gets its comparison. {@code l} is
     * accepted for call-site uniformity across the combine modes.
     */
    private void SavingPangenomeCombined(String reportBase, long[] seqslen, ArrayList<long[]> bbL, long l) throws IOException {
        if (!pangenome || bbL == null || nseq < 2 || seqslen == null || seqslen.length < nseq) {
            return;
        }
        String base = (reportBase == null || reportBase.isEmpty()) ? filePath : reportBase;
        PangenomeAnalysis pa;
        if (panRecordGenome != null && panGenomeNames != null && panGenomeNames.length >= 2) {
            pa = new PangenomeAnalysis(bbL, seqslen, sname, refclust, refsname, panRecordGenome, panGenomeNames);
        } else {
            if (panRecordGenome != null) {
                System.out.println("Pangenome: all records come from one input file, so each record is treated as a genome.");
            }
            pa = new PangenomeAnalysis(bbL, seqslen, sname, refclust, refsname);
        }
        pa.write(base);
    }

    /** The -insertions output of a combined run; genomes are those of the pangenome report. */
    private void SavingInsertions(String base, SeqStore store, ArrayList<long[]> rows, boolean fst) throws IOException {
        if (!insertions || rows == null) {
            return;
        }
        if (nseq < 2) {
            System.out.println("\n-insertions has nothing to compare: the folder holds one sequence");
            return;
        }
        System.out.println("\nComparing the places of the repeats in the genomes...");
        final long t0 = System.nanoTime();
        new RepeatInsertions(store, sname, recordGenomes(), genomeNames(), refclust, refsname, minlenseq, fst).write(base, rows);
        System.out.println("Comparison time taken: " + (System.nanoTime() - t0) / 1_000_000_000 + " seconds\n");
    }

    /** Whether the genomes of a combined run are its files; otherwise they are the records. */
    private boolean isGrouped() {
        return panRecordGenome != null && panGenomeNames != null && panGenomeNames.length >= 2;
    }

    private int[] recordGenomes() {
        return isGrouped() ? panRecordGenome : IntStream.range(0, nseq).toArray();
    }

    private String[] genomeNames() {
        return PangenomeAnalysis.uniqueNames(isGrouped() ? panGenomeNames : sname);
    }

    /** What -microsat adds to a combined run of several genomes: the units of every microsatellite in each of them. */
    private void SavingAlleles(String base, SeqStore store, long[] seqslen, ArrayList<long[]> rows, boolean fst) throws IOException {
        if (microsatellites == null || !pangenome || rows == null || nseq < 2) {
            return;
        }
        System.out.println("\nComparing the microsatellites of the genomes...");
        final long t0 = System.nanoTime();
        final RecordBlocks blocks = new RecordBlocks(rows, seqslen);
        new MicrosatelliteAlleles(store, sname, recordGenomes(), genomeNames(), microsatellites, fst)
                .write(base, blocks::of, refclust, refsname);
        System.out.println("Comparison time taken: " + (System.nanoTime() - t0) / 1_000_000_000 + " seconds\n");
    }

    /** The PNG and the SVG figure of one record. That of a long one in PNG takes all threads, but for the one that writes the SVG. */
    private void SavingFigures(String reportfile, int k, int n, int len, int[] seqslen) throws IOException {
        if (fonts == null) {                       // a run that learns the names from its input
            RepeatFigure.makeReady(sname);
        } else {
            resultOf(fonts);
        }
        final FileQueue.Output png = figure().png(reportfile, k, n, len, iwidth, iheight, seqslen);
        final FileQueue.Output svg = figure().svg(reportfile, k, n, len, iwidth, iheight, seqslen);
        files.add(0, svg);
        files.add(len, png);
    }

    private void SavingSVGLong(String reportfile, int k, long len, int dw, int dh, long[] seqslen, ArrayList<long[]> bbL) throws IOException {
        figure().writeSvgLong(reportfile, k, len, dw, dh, seqslen, bbL);
    }

    private FileQueue files;            // the files being written, during a run
    private CompletableFuture<Void> fonts;      // ready for the figures of this run
    private long maskduration = 0;
    private double gaps = 0;
    private double gapslen = 0;
    private double repeatslen = 0;
    private double ssrglobal = 0;
    private long startTime;
    private static final String COVERED = "Sequence coverage by repeats";     // in the header of a mask
    private int nseq = 0;
    private int iwidth = 0;
    private int iheight = 0;
    // Run parameters. The command line always sets them through SetRepeatLen /
    // SetFlanks (CLI defaults: kmer=19, sln=80, gap=2*kmer, flanks=0); the
    // initial values here only matter for a caller that skips those setters.
    private int minlenseq = 90;      // minimal repeat block length, bp (-sln)
    private int kmerln = 19;         // k-mer length, 9..21 (-kmer)
    private int flanks = 20;         // flank length added to -seqshow sequences (-flanks)
    private int gap = 21;            // largest gap bridged between repeated k-mers (-gap), never below kmer
    private final int telomers = 14; // STR detector: diversity threshold and gap-bridging length (11 -> SSR only, 14 -> SSR + telomeric repeats)
    private boolean SeqShow;
    private boolean SSRdetection = true;
    private boolean MaskOnly;
    private Supplier<RepeatMasker> maskers = MaskingSequence::new;
    private boolean pairwise;           // -amask
    private boolean between;            // -homology=between
    private boolean sensitive;          // -sensitive
    private boolean splitting;          // -split
    private long foundBp;               // bases that step added
    private boolean writeGff3;          // -gff3
    private boolean writeBed;           // -bed
    private Microsatellites microsatellites;            // -microsat; null = off
    private MicrosatelliteTable microsatelliteTable;    // the one being written
    private RepeatDensity.Plan densityPlan;             // -density; null = off
    private RepeatDensity density;                      // the files being written
    private String[] inputFiles;        // one per record, in the output folder; null = all records are of filePath
    private int msaCopies = -1;         // -msa: copies aligned per family; -1 = off, 0 = all
    private int landscapeCopies = -1;   // -landscape: copies aligned per family; -1 = off, 0 = all
    private int clusterMode = SequencesClustering.MODE_PROFILE;   // the default; see SequencesClustering
    private String filePath;
    private String ReportFilePath;
    private int[] refclust;
    private String[] filesPath;
    private String[] seq;
    private String[] sname;
    private String[] refseq;
    private String[] refsname;
    private ArrayList<int[]> bb;
    private boolean pangenome = true;   // generate pangenome (core/accessory/unique) report in combined runs
    private boolean insertions;         // -insertions
    private int[] panRecordGenome;      // record -> genome (input file) index for the pangenome report; null = each record is a genome
    private String[] panGenomeNames;    // one name per genome when panRecordGenome is set
}
