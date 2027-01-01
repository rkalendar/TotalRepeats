import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.Map;
import java.util.Random;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.ForkJoinTask;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicIntegerArray;
import java.util.function.BooleanSupplier;
import java.util.function.IntConsumer;
import java.util.function.IntFunction;
import java.util.function.IntSupplier;
import java.util.function.IntUnaryOperator;
import java.util.function.Supplier;
import java.util.stream.IntStream;

/**
 * Clusters DNA sequences by the k-mers they share and the order of these k-mers or, when
 * there are too many k-mers for one index, by the similarity of their 4-mer counts (the
 * profile measure). Both forward and reverse-complement orientations are considered. Optionally matches clusters against a set of reference sequences.
 *
 * Coordinates are global {@code long} offsets into a {@link SeqStore} (a
 * segmented view over many chromosomes), so the combined data may exceed the
 * ~2.1 Gb String limit. Each clustered item is a repeat block that lies fully
 * within one segment.
 *
 * <h2>How the profile measure works, and what it used to get wrong</h2>
 * A block's profile is its raw 4-mer count vector over a 238-entry palette, held as
 * sparse CSR rows. Two blocks are compared by the COSINE of those vectors, and a
 * candidate joins a seed when the cosine clears a chance floor that is calibrated,
 * per length scale, from this run's own data ({@link #calibrateProfileFloors}). When
 * the seed is much longer than the candidate, the comparison is made against the best
 * scale-matched WINDOW of the seed rather than against the seed as a whole
 * ({@link #buildWindowDense}).
 *
 * <p>All three of those are corrections to a measure that was, when checked against
 * ground truth independent of it (exact 25-mer sharing, adjudicated by Smith-Waterman
 * against a shuffled null), wrong in both directions at once — it missed most real
 * homology AND ~45% of what it grouped was noise. On MF782455 (1.39 Mb, 765 blocks):
 *
 * <pre>
 *                          blocks   families   real members   verified (SW)
 *   -vector, before          205       79            67            52%
 *   -vector, after           436       74           354            98%
 *   -contain (untouched)     465       92           365           100%
 * </pre>
 *
 * The same holds away from that genome. On E. coli MG1655 (NC_000913, 4.6 Mb) -vector goes
 * from 93 blocks at 60% real to 294 at 100% real (100 of 100 sampled pairs confirmed by
 * alignment) — MORE than -contain finds there (210). On a 6.6 Mb fungal chromosome, 384
 * blocks at 50% real to 600 at 88%. Across 42 Mb of E. coli with -collate, 2293 blocks to
 * 5594, in 85 s against the old 62 s.
 *
 * <p>In those runs only half to three-quarters of the members share an exact 25-mer with
 * their seed, yet alignment confirms them — composition sees copies that have diverged past
 * any exact 25-mer match. The short k-mers of the containment measure and their order find
 * those copies too, and more of them, which is why it is the default now.
 *
 * The three causes, each measured rather than reasoned:
 * <ul>
 * <li><b>No chance control.</b> The containment measure always had one
 * ({@link #containmentFloor}); the profile compared every pair at every length against
 * one flat threshold. The null score of two UNRELATED 250 bp windows has p99 = 65, so
 * ~1% of unrelated short pairs cleared a bar of 70 per comparison — and the greedy loop
 * offers every candidate to ~90 seeds in turn. Meanwhile at 2 kb the null never once
 * exceeded -1 across 20000 draws, so the same bar was discarding real homology by a huge
 * margin. No flat threshold can be right for both.</li>
 * <li><b>The wrong statistic.</b> The old ratio-of-ratios similarity read only the
 * dimensions two vectors shared, discarding which 4-mers were ABSENT — the dominant
 * signal for a short block. It also needed a count &gt; 3 to see a slot at all, which
 * left 40% of blocks with too few non-zeros to be compared at all. See
 * {@link #cosineMerge}.</li>
 * <li><b>Whole-block averaging.</b> Real repeat homology is partial; averaging a shared
 * region into a whole block dilutes it away before any comparison happens. See
 * {@link #buildWindowDense}.</li>
 * </ul>
 *
 * <h2>Representation notes</h2>
 * <ul>
 * <li><b>Sparse CSR vectors.</b> Instead of {@code int[numSeqs][256]} dense rows we keep
 * three flat arrays (idx, val, ptr) per orientation. Cosine merges two sparse vectors in
 * O(nnz) instead of scanning all 256 slots, and the flat layout removes the per-row
 * allocations / pointer chasing that pressured GC and memory bandwidth (the real limiter
 * for multi-core scaling).</li>
 * <li><b>Fused forward+reverse scan.</b> One pass per seed instead of two: each candidate
 * is tested forward first (priority preserved), and only reverse if forward failed.</li>
 * <li><b>Early rejection.</b> A dot is taken in parts, and a pair whose remaining slots
 * cannot lift it to the floor any more is dropped; see {@link #anyWindowMatches}.</li>
 * <li><b>Containment by index.</b> The k-mers of all blocks are in one {@link KmerIndex},
 * so a seed meets only the blocks that share a k-mer with it. Many seeds are compared at a
 * time, and a block goes to the earliest of those that take it, as if they had come one by
 * one; see {@link #clusterContainmentIndexed}.</li>
 * <li><b>Active set.</b> In the other measures the greedy outer loop stays sequential, and
 * candidates are drawn from a compacted list of still-unclustered indices, so each scan
 * touches only live candidates.</li>
 * <li><b>Reference matching.</b> The forward vectors built during clustering are reused
 * (no per-member recomputation from the store), and members are grouped by cluster in a
 * single pass instead of re-scanning all sequences per cluster.</li>
 * </ul>
 */
public final class SequencesClustering {

    // ── Tuning constants ────────────────────────────────────────────────────────
    private static final int KMER_SIZE = 4;
    private static final int MIN_REF_LENGTH = 80;     // min length of a reference sequence

    // ── Containment backend tuning (the -contain mode) ──────────────────────────
    // A separate, asymmetric measure for sequences of very different length: a
    // short block is absorbed into a longer seed when half of its canonical k-mers
    // occur in that seed, or when those it still shares stand in the order of the
    // seed over half of its length. The first test is ported from GeneDistance's
    // -contain. It is also the default measure.
    private static final int CONTAIN_K_MIN = 11;         // odd: a k-mer cannot be its own reverse complement
    private static final int CONTAIN_K_MAX = 24;         // 2*k <= 48 bits, always safe in a long
    private static final double MIN_CONTAINMENT = 0.50;  // share of a block's k-mers, or of its bases in shared runs
    /**
     * Share of a block's k-mers that must occur in the seed beyond the chance level before the
     * order of the shared ones is looked at. A copy that differs in a fifth of its bases keeps
     * twice as much over half of its length, unrelated blocks almost never have it; without
     * this test they are most of the pairs whose sequences would be compared.
     */
    private static final double MIN_INTACT = 0.02;
    private static final int MIN_SHARED_KMERS = 5;       // fewer shared k-mers than this is treated as chance
    private static final long[] EMPTY_L = new long[0];

    /**
     * How many standard deviations clear of the chance level a containment ratio
     * must stand to count as evidence. One-sided 5 sigma is ~3e-7 per test, which
     * holds the expected false positives well under one across the ~1e5-1e6
     * candidate tests a large run makes. See {@link #containmentFloor}.
     */
    private static final double CHANCE_SIGMA = 5.0;

    // ── Profile chance floor and local windowing (the -vector mode) ─────────────
    // Three coupled corrections to the profile measure — a per-scale chance floor
    // (calibrateProfileFloors), scale-matched seed windows (buildWindowDense) and cosine
    // over raw counts (cosineMerge). They exist because the profile was measured, against
    // ground truth independent of it, to be wrong in BOTH directions at once: it missed
    // most real homology AND ~45% of what it grouped was noise. Each method's javadoc
    // carries the measurement that motivates it.

    /**
     * Number of windows drawn per length class when calibrating the chance floor. They
     * are compared all-against-all, so this yields n*(n-1)/2 null scores — 384 windows
     * give ~73k — while paying only 384 vector builds. That ratio is the whole reason the
     * calibration is affordable: building vectors is the cost, and scoring pairs is nearly
     * free by comparison.
     *
     * <p>This is not just a precision knob, it is THE precision knob: the floor is the
     * maximum of the null sample, so the maximum of n*(n-1)/2 draws estimates the
     * ~1-2/n^2 quantile, and raising n raises the bar. It should be read against how many
     * comparisons a run makes — every candidate is offered to every seed, so a few hundred
     * blocks already means ~1e4-1e5 comparisons, and the floor has to be a tail quantile
     * of that order or chance matches get through. Swept end-to-end on two genomes
     * (verified = member shares exact 25-mers with its seed):
     *
     * <pre>
     *          ch3_MG8 (6.6 Mb)              MF782455 (1.4 Mb)
     *   n      blocks  verified  real        blocks  verified  real     time (ch3_MG8)
     *   192      596     73.4%    369          525     92.7%    416         12 s
     *   384      602     83.9%    421          454     96.1%    370         17 s
     *   640      604      —        —           445      —        —          30 s
     * </pre>
     *
     * 384 is the chosen point: on ch3_MG8 it is strictly better than 192 on BOTH axes —
     * more precise and MORE real homology found, which looks contradictory until you
     * remember the greedy loop is not monotone in the threshold. A lax floor lets an early
     * promiscuous seed swallow the hub blocks that would otherwise have nucleated their
     * own families, so tightening it can raise recall. On MF782455 it trades 46 real
     * members for 3.4 points of precision. 640 costs nearly twice the time for no further
     * gain.
     */
    private static final int NULL_WINDOWS = 384;

    /** Bits that hold a window number below {@link #NULL_WINDOWS} beside a packed k-mer. */
    static final int WINDOW_BITS = 9;

    /**
     * Cap on draws per usable null window. Short classes reject most draws (at 128 bp
     * only ~3% of windows yield a usable vector), so the draw loop needs headroom; the
     * cap stops it spinning when a scale is simply unusable. Draws are cheap — a
     * substring, a shuffle and one vector build.
     */
    private static final int NULL_DRAW_LIMIT = 80;

    /**
     * Fewest usable null windows that still make a floor meaningful. Below this the
     * class is declared unusable rather than given a floor estimated from a handful of
     * pairs — an underestimated floor is exactly how noise gets in.
     */
    private static final int MIN_NULL_WINDOWS = 32;

    /**
     * Fewest non-homologous null PAIRS that still make a floor meaningful. Distinct from
     * {@link #MIN_NULL_WINDOWS}: enough windows can be drawn and still leave almost no
     * usable pairs, because a repetitive genome has most window pairs sharing a k-mer and
     * therefore screened out of the null. The floor is a maximum over the surviving pairs,
     * so a handful of them estimates nothing.
     */
    private static final int MIN_NULL_PAIRS = 256;

    /**
     * k for the exact-match screen that keeps homologous pairs OUT of the null. Two
     * windows sharing even one exact 25-mer might be related (4^25 makes that essentially
     * impossible by chance), so the pair is dropped rather than counted as chance.
     *
     * <p>This screen is why the null is drawn from REAL windows instead of shuffled ones.
     * Shuffling is the obvious way to get a homology-free null and it is valid for some
     * statistics — it was checked against the real thing for the old ratio statistic on
     * two genomes and tracked it closely. But it is NOT valid in general: D2* centres
     * counts on their compositional expectation, which is exactly what a shuffle flattens,
     * so its shuffled null collapses and its threshold comes out far too lax (6% false
     * positives, versus 0% on a real screened null). Screening real windows is honest for
     * any statistic, and costs one small k-mer set per calibration window.
     */
    private static final int NULL_SCREEN_K = 25;

    /**
     * Fewest distinct 4-mers a vector needs before a cosine against it means anything.
     * This replaces the old MIN_PAIRS_NNZ bound (9), which existed because the old
     * ratio similarity needed more than MIN_VECTOR_PAIRS dimension pairs to return
     * anything. Combined with the old rule that a slot needed a count &gt; 3 to survive
     * at all, it silently excluded 40% of blocks on the benchmark genome before any
     * comparison ran — the single largest cause of the mode's blindness. Cosine reads
     * raw counts, so the only real requirement is that the vector not be degenerate.
     */
    private static final int MIN_COSINE_NNZ = 8;

    /**
     * Fixed PRNG seed for the calibration draw. The floors, and therefore the cluster
     * set, must not depend on run-to-run randomness: with this fixed, the whole mode
     * stays deterministic and thread-count-independent, exactly as before.
     */
    private static final long NULL_SEED = 0x9E3779B97F4A7C15L;

    /** Shortest length class; shorter blocks all fall in class 0 and share its floor. */
    private static final int PROFILE_CLASS_BASE = 128;

    /** Number of sqrt(2)-spaced length classes: 128 … ~46 kb. */
    private static final int PROFILE_CLASS_COUNT = 18;

    private static final double LN2 = Math.log(2);

    /**
     * A seed is scanned window-by-window only once it is at least this many times
     * longer than the candidate. Below the ratio the whole-seed vector already IS a
     * scale-matched comparison, so windowing would only add cost and multiple testing.
     */
    private static final double WINDOW_MIN_RATIO = 1.5;

    /**
     * How much of the gap between the measured chance level and 1.0 to add to the floor,
     * per doubling of the number of windows searched — a multiple-comparisons charge for
     * keeping the best of W window comparisons.
     *
     * <p>Measured to be ZERO. It looks like it should be positive: searching W windows is
     * W chances at a chance match. But {@link #calibrateProfileFloors} already sets the
     * floor at the MAXIMUM over ~18k screened null pairs (~p99.995), which leaves so
     * little room above it that the extra charge buys almost no precision and costs a
     * great deal of recall. On MF782455, sweeping this constant end-to-end:
     *
     * <pre>
     *   penalty   blocks   families   verified   real members
     *     0.0       525       76        92.7%        416
     *     0.25      437      127        93.2%        289
     *     0.5       409      116        87.4%        256
     *     1.0       399      113        87.1%        249
     * </pre>
     *
     * 0.25 buys half a point of precision for 127 real members — a bad trade, and
     * Smith-Waterman put both operating points at 98% real regardless. So it is set to 0.
     *
     * <p>The mechanism is kept rather than deleted because the measurement has a known
     * boundary: the benchmark's longest block is ~6 kb, so W never exceeded ~46 here. A
     * run whose blocks are orders of magnitude longer would search far more windows per
     * seed, and if such a run ever shows chance absorptions this is the knob to raise —
     * with the sweep above as the guide to what it costs.
     */
    private static final double WINDOW_PENALTY_PER_DOUBLING = 0.0;

    /**
     * Minimum candidate span before a per-seed similarity scan is run in
     * parallel.
     */
    private static final int PARALLEL_SCAN_THRESHOLD = 256;

    /**
     * Canonical 4-mer palette: 238 entries — all 256 4-mers over {a,c,g,t} except
     * 18 low-complexity ones, which are deliberately absent so that microsatellites
     * cannot drive the profile (SSRs are detected separately). The excluded set is
     * every 4-mer of period 1 or 2 — the four homopolymers (aaaa, cccc, gggg, tttt)
     * and the twelve dinucleotide repeats (acac/gtgt, caca/tgtg, atat, cgcg, gcgc,
     * tata, agag/ctct, gaga/tctc) — plus the two AT-only palindromes aatt and ttaa.
     *
     * <p>A code with no palette entry maps to -1 in FWD_INDEX/RC_INDEX and is simply
     * not counted, so the exclusions are a filter, not a remapping.
     *
     * <p>The set is closed under reverse complement, which matters: it is what keeps
     * the forward and reverse profiles of a window mirror images of each other. It
     * was NOT closed before — ctct and gaga were dropped while their reverse
     * complements agag and tctc were kept, leaving the (AG)n/(CT)n family the only
     * dinucleotide family half-suppressed and the two strands measuring subtly
     * different things. That was corrected by also dropping agag and tctc.
     *
     * <p>aatt and ttaa are the two exclusions the period rule does not explain (both
     * have period 4). They are excluded together so the AT-only palindromes are
     * treated symmetrically; previously only aatt was dropped.
     */
   private static final String[] KMERS = {"acgt", "agct", "tgca", "tcga", "catg", "ctag", "gatc", "gtac", "ccgg", "ggcc", "tttc", "gaaa", "attt", "aaat", "tttg", "caaa", "tgaa", "ttct", "aaca", "ttca", "agaa", "tgtt", "tctt", "ttga", "aaga", "tcaa", "ttgt", "aaac", "gttt", "acaa", "aaag", "tgat", "cttt", "atca", "tcat", "atga", "catt", "acat", "attg", "caat", "atgt", "aatg", "attc", "gaat", "gatt", "aatc", "tatt", "aata", "atct", "ttcc", "agtt", "aact", "gaag", "cttc", "agat", "aagt", "ggaa", "actt", "ccaa", "tcca", "ttgg", "tgga", "ttgc", "gcaa", "gatg", "catc", "tcct", "caac", "gttg", "agga", "caag", "tgta", "aagg", "taca", "agca", "tatc", "cctt", "gata", "tgct", "acca", "atgg", "tggt", "atac", "gtat", "cttg", "ccat", "cata", "gtga", "tatg", "tctg", "gctt", "ttat", "gcat", "gttc", "ggat", "ataa", "atcc", "aagc", "ggtt", "gaac", "caga", "aacc", "atgc", "ttac", "gtaa", "ctga", "tcag", "ctgt", "atag", "ctat", "agta", "aggt", "tact", "ctcc", "atta", "taat", "tgtc", "tcac", "tgag", "acct", "acag", "ctca", "ggag", "gtca", "agtg", "taga", "tcta", "cctc", "taaa", "tgac", "ttta", "gaca", "gagg", "actc", "gagt", "actg", "tggc", "cagt", "taac", "gtta", "gtgg", "ggga", "tagt", "ccac", "gctg", "acta", "cacc", "cagc", "tccc", "ctgc", "gcag", "ggta", "gtct", "tacc", "ccag", "cact", "gtag", "ctgg", "ggtg", "agac", "tgcc", "tggg", "agtc", "cagg", "gact", "ggca", "cctg", "aggg", "taag", "ctaa", "gcca", "tagc", "ccct", "ctta", "gctc", "gcta", "ttag", "gagc", "ggct", "ctac", "ttcg", "gcac", "tagg", "cgaa", "ccta", "gtgc", "gggt", "tcgt", "aggc", "cgtt", "acga", "gcct", "aacg", "atcg", "cgat", "gacc", "ggtc", "ggac", "accc", "ccca", "gtcc", "ctcg", "agcc", "ccga", "cgag", "acgg", "tcgc", "cgct", "cgga", "tccg", "cgtc", "cacg", "gacg", "tcgg", "agcg", "gcga", "cgcc", "gccc", "accg", "cgta", "gccg", "tacg", "cgtg", "ccgc", "cgac", "ggcg", "gggc", "cggt", "cggc", "gtcg", "ccgt", "cgca", "tgcg", "gcgg", "cggg", "acgc", "gcgt", "cccg"};

    /**
     * Pre-built immutable lookup: kmer string → vector index.
     */
    private static final Map<String, Integer> KMER_INDEX;
    private static final int NUM_KMERS;

    /**
     * Encoded-kmer lookup tables (replace the per-position String/HashMap
     * path). A 4-mer over {a,c,g,t} is packed into 8 bits (2 bits per base),
     * giving a direct index in [0,256). FWD_INDEX maps that code to the forward
     * vector slot (or -1), RC_INDEX maps it to the reverse-complement vector
     * slot (or -1), and BASE_CODE maps an ASCII base to its 2-bit code (or -1
     * for any non-acgt char). The reverse-complement table is built once via
     * {@code Dna.ComplementDNA2} so its exact semantics are preserved without
     * per-position string allocation.
     */
    private static final int[] FWD_INDEX = new int[256];
    private static final int[] RC_INDEX = new int[256];
    private static final int[] BASE_CODE = new int[128];

    static {
        Map<String, Integer> map = new HashMap<>(KMERS.length * 2);
        for (int i = 0; i < KMERS.length; i++) {
            map.put(KMERS[i], i);
        }
        KMER_INDEX = Collections.unmodifiableMap(map);
        NUM_KMERS = KMER_INDEX.size();

        Arrays.fill(BASE_CODE, -1);
        BASE_CODE['a'] = 0;
        BASE_CODE['c'] = 1;
        BASE_CODE['g'] = 2;
        BASE_CODE['t'] = 3;
        // Upper case too: a sequence read from a soft mask keeps its case, and its unmasked
        // part is needed to calibrate the chance floors exactly as in the original run.
        BASE_CODE['A'] = 0;
        BASE_CODE['C'] = 1;
        BASE_CODE['G'] = 2;
        BASE_CODE['T'] = 3;

        Arrays.fill(FWD_INDEX, -1);
        Arrays.fill(RC_INDEX, -1);
        final char[] bases = {'a', 'c', 'g', 't'};
        for (int b0 = 0; b0 < 4; b0++) {
            for (int b1 = 0; b1 < 4; b1++) {
                for (int b2 = 0; b2 < 4; b2++) {
                    for (int b3 = 0; b3 < 4; b3++) {
                        int code = (b0 << 6) | (b1 << 4) | (b2 << 2) | b3;
                        String s = new String(new char[]{bases[b0], bases[b1], bases[b2], bases[b3]});
                        Integer f = KMER_INDEX.get(s);
                        if (f != null) {
                            FWD_INDEX[code] = f;
                        }
                        Integer r = KMER_INDEX.get(Dna.ComplementDNA2(s));
                        if (r != null) {
                            RC_INDEX[code] = r;
                        }
                    }
                }
            }
        }
    }

    /**
     * Per-thread scratch: the per-row count accumulators used only while building
     * vectors. Cosine needs no comparison scratch — it merges two CSR rows in place.
     */
    private static final ThreadLocal<int[]> DENSE_FWD = ThreadLocal.withInitial(() -> new int[NUM_KMERS]);
    private static final ThreadLocal<int[]> DENSE_REV = ThreadLocal.withInitial(() -> new int[NUM_KMERS]);

    private static final int[] EMPTY = new int[0];

    // ── Instance state ──────────────────────────────────────────────────────────
    private long[][] sequences;          // [i] = {globalOffset, length}, sorted by length desc
    private final int[] clusterIds;      // cluster assignment per sequence
    private int[] refClusterIds;         // cluster → reference-sequence mapping; null until it is asked for
    private boolean byKmers;             // the measure in use: shared k-mers, or 4-mer composition
    private final boolean parallel;
    private final int mode;
    private int clusterCount;
    private final SeqStore store;        // segmented view over the combined data
    private final String[] referenceSeqs;
    private final int numReferenceSeqs;

    // Sequence vectors in CSR form (built once, retained for reference matching).
    // Row j occupies [fwdPtr[j], fwdPtr[j+1]); entries are (index, count), index-ascending.
    // Values are RAW 4-mer counts: see cosineMerge for why the old thresholded,
    // reciprocal-frequency encoding was dropped.
    private int[] fwdIdx, fwdVal, fwdPtr;
    private int[] revIdx, revVal, revPtr;
    private double[] fwdNorm, revNorm;

    // Reference vectors in CSR form.
    private int[] refFwdIdx, refFwdVal, refFwdPtr;
    private int[] refRevIdx, refRevVal, refRevPtr;
    private double[] refFwdNorm, refRevNorm;

    /**
     * Per length class, the smallest profile score that is not a chance match at that
     * scale, calibrated from this run's own data. Integer.MAX_VALUE marks a class that
     * was never calibrated (no block of that length exists), so nothing can pass it.
     * See {@link #calibrateProfileFloors}.
     */
    private double[] profileNullFloor;

    // Containment backend state, only built when the k-mer index cannot be: per block, the
    // sorted distinct forward k-mers. Storing the forward set alone, rather than one
    // canonical min(fwd, rev) set, is what lets a match recover its orientation — the
    // opposite-strand set is derived per seed by reverseComplementSet, not kept here
    // (see scanSeedContainment). Cost ~8 bytes per distinct k-mer per block.
    private long[][] cFwd;
    private int containK;   // the exact k the containment backend uses this run

    // ── Clustering measure ──────────────────────────────────────────────────────
    /**
     * The default: as {@link #MODE_CONTAIN}, but when the blocks hold more k-mers than one index
     * can take, by the 4-mer composition profile instead of a slow pairwise k-mer comparison.
     *
     * <p>The profile used to do all the work. Judged by local alignment of the members to their
     * seeds, on seven genomes, the k-mers and their order ({@link SharedRuns}) put up to half as
     * many blocks again into families, and with fewer wrong ones. What the profile found among
     * the blocks left over was under 1 % of them and mostly wrong, so it is not asked.
     */
    public static final int MODE_PROFILE = 0;
    /** Cluster by asymmetric k-mer containment, whatever the number of k-mers. */
    public static final int MODE_CONTAIN = 1;

    // ── Constructor ─────────────────────────────────────────────────────────────
    /**
     * @param store segmented view over the concatenated sequence data
     * @param refSeqs reference sequences for cluster annotation (nullable)
     * @param offsets flat array of [offset0, length0, offset1, length1, …]
     * (global long coords)
     * @param useParallelClustering if true, uses the parallel clustering
     * strategy
     */
    public SequencesClustering(SeqStore store, String[] refSeqs, long[] offsets, boolean useParallelClustering) {
        this(store, refSeqs, offsets, useParallelClustering, MODE_PROFILE);
    }

    /**
     * @param useContainment kept for callers written against the old two-measure
     * API; maps to {@link #MODE_CONTAIN} / {@link #MODE_PROFILE}.
     */
    public SequencesClustering(SeqStore store, String[] refSeqs, long[] offsets,
            boolean useParallelClustering, boolean useContainment) {
        this(store, refSeqs, offsets, useParallelClustering,
                useContainment ? MODE_CONTAIN : MODE_PROFILE);
    }

    /**
     * @param mode which measure clusters the blocks: {@link #MODE_PROFILE} or
     * {@link #MODE_CONTAIN}. The output contract — signed cluster ids, longest-first
     * offsets, exclusive count, refClusterIds shape — is identical whichever is chosen.
     */
    public SequencesClustering(SeqStore store, String[] refSeqs, long[] offsets,
            boolean useParallelClustering, int mode) {
        this(store, refSeqs, offsets, useParallelClustering, mode, 0);
    }

    /** @param k length of the k-mers; 0 = by the median length of the blocks */
    private SequencesClustering(SeqStore store, String[] refSeqs, long[] offsets,
            boolean useParallelClustering, int mode, int k) {
        this.store = store;
        this.parallel = useParallelClustering;
        this.mode = mode;

        if (refSeqs != null) {
            this.referenceSeqs = refSeqs;
            this.numReferenceSeqs = refSeqs.length;
        } else {
            this.referenceSeqs = new String[0];
            this.numReferenceSeqs = 0;
        }

        int numSeqs = offsets.length / 2;
        if (numSeqs < 1) {
            this.clusterIds = new int[0];
            this.refClusterIds = new int[0];
            return;
        }

        this.sequences = parseAndSortByLengthDesc(offsets, numSeqs);
        this.clusterIds = new int[numSeqs];

        this.containK = (k > 0) ? k : containmentK((int) sequences[numSeqs / 2][1]);   // k from the median block length
        final boolean pairwise = mode == MODE_CONTAIN;
        final int count = onOwnThreads(useParallelClustering, () -> clusterContainment(numSeqs, pairwise));
        this.byKmers = count > 0;
        if (byKmers) {
            this.clusterCount = count;
        } else {
            System.out.println("Too many k-mers in the repeats for one index: clustering by 4-mer composition instead (-contain keeps to k-mers, but is slow).");
            this.clusterCount = cluster(numSeqs, useParallelClustering);
        }
    }

    // ── Public API ──────────────────────────────────────────────────────────────
    public int getClusterCount() {
        return clusterCount;
    }

    public int[] getClusterIds() {
        return clusterIds;
    }

    /** For every cluster the number of its library entry, from 1; 0 if it has none. */
    public int[] getReferenceIds() {
        if (refClusterIds == null) {
            refClusterIds = (numReferenceSeqs == 0) ? new int[clusterCount]
                    : byKmers ? matchClustersToReferencesContainment(clusterCount)
                    : matchClustersToReferences(clusterIds.length, clusterCount);
        }
        return refClusterIds;
    }

    public long[][] getSequenceOffsets() {
        return sequences;
    }

    // ── Clustering after some blocks were cut ───────────────────────────────────
    /** The clusters put together by {@link #again}. */
    private SequencesClustering(SequencesClustering former, long[][] sequences, int[] clusterIds, int clusterCount, boolean byKmers) {
        this.store = former.store;
        this.referenceSeqs = former.referenceSeqs;
        this.numReferenceSeqs = former.numReferenceSeqs;
        this.parallel = former.parallel;
        this.mode = former.mode;
        this.containK = former.containK;
        this.sequences = sequences;
        this.clusterIds = clusterIds;
        this.clusterCount = clusterCount;
        this.byKmers = byKmers;
    }

    /**
     * The clusters after some blocks were cut into pieces. Whether a seed takes a block depends on
     * these two alone, so only a part is clustered again: the pieces, the members of a cluster whose
     * seed was cut, the unclustered blocks and the seeds. The other members stay with their seed;
     * when a longer block takes the seed, they come along.
     *
     * <p>The clusters are nearly those of all blocks clustered anew. They differ where a piece that
     * becomes a seed would take members of other clusters, and where a member that came along with
     * its seed would become a seed itself.
     *
     * @param offsets all blocks and pieces, by ascending offset
     */
    SequencesClustering again(long[] offsets) {
        cFwd = null;                                             // made for the former blocks, and large
        fwdIdx = fwdVal = revIdx = revVal = null;

        final int n = clusterIds.length, now = offsets.length / 2;
        final long[] start = new long[now];
        Arrays.setAll(start, i -> offsets[2 * i]);
        final boolean[] whole = new boolean[n], former = new boolean[now];
        final int[] seed = new int[clusterCount];
        Arrays.fill(seed, -1);
        for (int i = 0; i < n; i++) {
            final int at = Arrays.binarySearch(start, sequences[i][0]);
            whole[i] = at >= 0 && offsets[2 * at + 1] == sequences[i][1];
            if (whole[i]) {
                former[at] = true;
            }
            final int id = Math.abs(clusterIds[i]);
            if (id > 0 && seed[id] < 0) {
                seed[id] = i;                                    // the longest one comes first
            }
        }

        final long[] some = new long[offsets.length];
        int m = 0;
        for (int i = 0; i < now; i++) {
            if (!former[i]) {
                some[m++] = offsets[2 * i];
                some[m++] = offsets[2 * i + 1];
            }
        }
        final boolean[] stays = new boolean[n];
        final Map<Long, Integer> cluster = new HashMap<>();      // of the seeds that keep members, by their offset
        for (int i = 0; i < n; i++) {
            final int id = Math.abs(clusterIds[i]);
            stays[i] = whole[i] && id > 0 && seed[id] != i && whole[seed[id]];
            if (stays[i]) {
                cluster.put(sequences[seed[id]][0], id);
            } else if (whole[i]) {
                some[m++] = sequences[i][0];
                some[m++] = sequences[i][1];
            }
        }

        final SequencesClustering part = new SequencesClustering(store, referenceSeqs, Arrays.copyOf(some, m), parallel, mode, containK);
        final int[] becomes = new int[clusterCount];             // the cluster that the seed is in now, and its strand there
        int ids = Math.max(3, part.clusterCount);
        final long[][] all = new long[now][];                    // offset, length, signed cluster
        int a = 0;
        for (int i = 0; i < part.clusterIds.length; i++) {
            final long[] b = part.sequences[i];
            final Integer id = cluster.get(b[0]);
            int is = part.clusterIds[i];
            if (id != null) {
                is = (is == 0) ? ids++ : is;
                becomes[id] = is;
            }
            all[a++] = new long[]{b[0], b[1], is};
        }
        for (int i = 0; i < n; i++) {
            if (stays[i]) {
                final int is = becomes[Math.abs(clusterIds[i])];
                all[a++] = new long[]{sequences[i][0], sequences[i][1], (clusterIds[i] < 0) ? -is : is};
            }
        }

        // Numbers without gaps, by the longest block, which is on the forward strand.
        Arrays.sort(all, Comparator.comparingLong((long[] b) -> -b[1]).thenComparingLong(b -> b[0]));
        final int[] number = new int[ids];
        final long[][] blocks = new long[now][];
        final int[] numbers = new int[now];
        int last = 2;
        for (int i = 0; i < now; i++) {
            final int is = (int) all[i][2], id = Math.abs(is);
            blocks[i] = new long[]{all[i][0], all[i][1]};
            if (id > 0) {
                if (number[id] == 0) {
                    last++;
                    number[id] = (is < 0) ? -last : last;
                }
                numbers[i] = (is < 0) ? -number[id] : number[id];
            }
        }
        return new SequencesClustering(this, blocks, numbers, last + 1, part.byKmers);
    }

    // ── Parsing ─────────────────────────────────────────────────────────────────
    private static long[][] parseAndSortByLengthDesc(long[] offsets, int numSeqs) {
        final long[] order = new long[numSeqs];                  // by length, and among equal ones as they come
        for (int j = 0; j < numSeqs; j++) {
            order[j] = Integer.MAX_VALUE - offsets[j * 2 + 1] << 31 | j;
        }
        Arrays.parallelSort(order);
        final long[][] seqs = new long[numSeqs][];
        for (int i = 0; i < numSeqs; i++) {
            final int j = (int) order[i] & Integer.MAX_VALUE;
            seqs[i] = new long[]{offsets[j * 2], offsets[j * 2 + 1]};
        }
        return seqs;
    }

    // ── K-mer vector construction (CSR) ─────────────────────────────────────────
    /**
     * Builds forward and reverse-complement 4-mer count vectors for every sequence and
     * stores them in the instance CSR arrays, together with each row's Euclidean norm so
     * that {@link #cosineMerge} is a single merge pass.
     *
     * <p>Values are RAW COUNTS. Every slot the block actually contains is kept — there is
     * no minimum-occurrence rule, because cosine reads the whole vector and the pattern of
     * rare and absent 4-mers is the main thing that distinguishes two short blocks.
     */
    private void buildKmerVectors(int numSeqs) {
        final int[][] tFidx = new int[numSeqs][];
        final int[][] tFval = new int[numSeqs][];
        final int[][] tRidx = new int[numSeqs][];
        final int[][] tRval = new int[numSeqs][];
        final long[][] seqData = sequences;
        final SeqStore st = store;

        IntStream.range(0, numSeqs).parallel().forEach(j -> {
            long offset = seqData[j][0];
            int length = (int) seqData[j][1];   // a repeat block always fits in an int

            int[] fd = DENSE_FWD.get();
            int[] rd = DENSE_REV.get();
            Arrays.fill(fd, 0);
            Arrays.fill(rd, 0);

            accumulateKmers(st, offset, length, fd, rd);

            int[][] f = compactRow(fd);
            int[][] r = compactRow(rd);
            tFidx[j] = f[0];
            tFval[j] = f[1];
            tRidx[j] = r[0];
            tRval[j] = r[1];
        });

        int[][] fwd = flatten(tFidx, tFval, numSeqs);
        int[][] rev = flatten(tRidx, tRval, numSeqs);
        fwdIdx = fwd[0];
        fwdVal = fwd[1];
        fwdPtr = fwd[2];
        revIdx = rev[0];
        revVal = rev[1];
        revPtr = rev[2];
        fwdNorm = rowNorms(fwdVal, fwdPtr, numSeqs);
        revNorm = rowNorms(revVal, revPtr, numSeqs);
    }

    /** Euclidean norm of every CSR row, precomputed once so cosine stays a single pass. */
    private static double[] rowNorms(int[] val, int[] ptr, int rows) {
        double[] n = new double[rows];
        for (int j = 0; j < rows; j++) {
            long acc = 0;
            for (int t = ptr[j]; t < ptr[j + 1]; t++) {
                acc += (long) val[t] * val[t];
            }
            n[j] = Math.sqrt((double) acc);
        }
        return n;
    }

    /**
     * Compacts a normalised dense row into ascending (index, value) arrays,
     * value &gt; 0 only.
     */
    private static int[][] compactRow(int[] dense) {
        int m = 0;
        for (int k = 0; k < NUM_KMERS; k++) {
            if (dense[k] > 0) {
                m++;
            }
        }
        if (m == 0) {
            return new int[][]{EMPTY, EMPTY};
        }
        int[] idx = new int[m];
        int[] val = new int[m];
        int p = 0;
        for (int k = 0; k < NUM_KMERS; k++) {
            int v = dense[k];
            if (v > 0) {
                idx[p] = k;
                val[p] = v;
                p++;
            }
        }
        return new int[][]{idx, val};
    }

    /**
     * Concatenates per-row sparse arrays into flat CSR {idx, val, ptr}.
     */
    private static int[][] flatten(int[][] rowIdx, int[][] rowVal, int numRows) {
        int[] ptr = new int[numRows + 1];
        for (int j = 0; j < numRows; j++) {
            ptr[j + 1] = ptr[j] + rowIdx[j].length;
        }
        int total = ptr[numRows];
        int[] idx = new int[total];
        int[] val = new int[total];
        for (int j = 0; j < numRows; j++) {
            int len = rowIdx[j].length;
            if (len > 0) {
                System.arraycopy(rowIdx[j], 0, idx, ptr[j], len);
                System.arraycopy(rowVal[j], 0, val, ptr[j], len);
            }
        }
        return new int[][]{idx, val, ptr};
    }

    /**
     * Accumulates forward and reverse-complement 4-mer counts over the global
     * window {@code [offset, offset+length)} of {@code store}. A repeat block
     * lies inside a single segment, so the common path resolves that segment
     * once and delegates to the String loop with int-local coordinates; the
     * rare spanning case falls back to per-base global access for correctness.
     */
    private static void accumulateKmers(SeqStore store, long offset, int length, int[] fwdRow, int[] revRow) {
        if (length < KMER_SIZE) {
            return;
        }
        int seg = store.segmentOf(offset);
        long segStart = store.segmentStart(seg);
        String s = store.segment(seg);
        long local = offset - segStart;

        if (local + length <= s.length()) {                       // within one segment (the norm)
            accumulateKmers(s, (int) local, length, fwdRow, revRow);
        } else {                                                  // rare: block crosses a boundary
            accumulateKmersSpanning(store, offset, length, fwdRow, revRow);
        }
    }

    /**
     * Core rolling-code accumulator over {@code seq[offset, offset+length)}
     * using direct table lookups — no per-position String, HashMap or boxing. A
     * non-acgt character resets the rolling window (the kmer is skipped). Pass
     * {@code revRow == null} for forward-only.
     */
    private static void accumulateKmers(String seq, int offset, int length, int[] fwdRow, int[] revRow) {
        int code = 0;
        int valid = 0;
        final int end = offset + length;
        for (int p = offset; p < end; p++) {
            char ch = seq.charAt(p);
            int b = (ch < 128) ? BASE_CODE[ch] : -1;
            if (b < 0) {
                valid = 0;                       // reset window on a non-acgt base
                continue;
            }
            code = ((code << 2) | b) & 0xFF;
            if (++valid >= KMER_SIZE) {
                int fi = FWD_INDEX[code];
                if (fi >= 0) {
                    fwdRow[fi]++;
                }
                if (revRow != null) {
                    int ri = RC_INDEX[code];
                    if (ri >= 0) {
                        revRow[ri]++;
                    }
                }
            }
        }
    }

    /**
     * Boundary-spanning fallback: identical semantics via global per-base
     * access.
     */
    private static void accumulateKmersSpanning(SeqStore store, long offset, int length, int[] fwdRow, int[] revRow) {
        int code = 0;
        int valid = 0;
        final long end = offset + length;
        for (long p = offset; p < end; p++) {
            char ch = store.charAt(p);
            int b = (ch < 128) ? BASE_CODE[ch] : -1;
            if (b < 0) {
                valid = 0;
                continue;
            }
            code = ((code << 2) | b) & 0xFF;
            if (++valid >= KMER_SIZE) {
                int fi = FWD_INDEX[code];
                if (fi >= 0) {
                    fwdRow[fi]++;
                }
                if (revRow != null) {
                    int ri = RC_INDEX[code];
                    if (ri >= 0) {
                        revRow[ri]++;
                    }
                }
            }
        }
    }

    /**
     * Builds CSR k-mer vectors for the reference sequences.
     */
    private void buildReferenceKmerVectors() {
        final int n = numReferenceSeqs;
        final int[][] tFidx = new int[n][];
        final int[][] tFval = new int[n][];
        final int[][] tRidx = new int[n][];
        final int[][] tRval = new int[n][];
        final String[] refs = referenceSeqs;

        IntStream.range(0, n).parallel().forEach(j -> {
            int length = refs[j].length();
            if (length <= MIN_REF_LENGTH) {
                tFidx[j] = EMPTY;
                tFval[j] = EMPTY;
                tRidx[j] = EMPTY;
                tRval[j] = EMPTY;
                return;
            }
            int[] fd = DENSE_FWD.get();
            int[] rd = DENSE_REV.get();
            Arrays.fill(fd, 0);
            Arrays.fill(rd, 0);

            accumulateKmers(refs[j], 0, length, fd, rd);

            int[][] f = compactRow(fd);
            int[][] r = compactRow(rd);
            tFidx[j] = f[0];
            tFval[j] = f[1];
            tRidx[j] = r[0];
            tRval[j] = r[1];
        });

        int[][] fwd = flatten(tFidx, tFval, n);
        int[][] rev = flatten(tRidx, tRval, n);
        refFwdIdx = fwd[0];
        refFwdVal = fwd[1];
        refFwdPtr = fwd[2];
        refRevIdx = rev[0];
        refRevVal = rev[1];
        refRevPtr = rev[2];
        refFwdNorm = rowNorms(refFwdVal, refFwdPtr, n);
        refRevNorm = rowNorms(refRevVal, refRevPtr, n);
    }

    /**
     * Cosine similarity of two raw 4-mer count vectors held as CSR rows, in [0, 1].
     *
     * <h3>Why this replaced the ratio-of-ratios similarity</h3>
     * The old {@code similarityCore} compared, for every pair of dimensions (k,h), how
     * alike the two vectors express the ratio between k and h — but ONLY over the
     * dimensions both vectors share. Two things follow, and both were measured to be
     * severe:
     *
     * <ul>
     * <li><b>It throws away the support pattern.</b> Which 4-mers are ABSENT is the
     * dominant signal for a short block: a 200 bp block has ~197 4-mers spread over a
     * 238-slot palette, so its vector is mostly zeros and ones, and two homologous 200 bp
     * blocks agree slot-by-slot including the zeros. Intersecting the supports and
     * comparing ratios inside the intersection discards exactly that. Cosine reads the
     * whole vector.</li>
     * <li><b>It needed a count &gt; 3 to see a slot at all</b> (the old
     * {@code normalizeVector}'s MIN_KMER_HITS), which is why 40% of blocks on the
     * benchmark genome produced fewer than the 9 non-zeros it required and were skipped
     * before any comparison ran. Raw counts have no such floor.</li>
     * </ul>
     *
     * Measured head-to-head on MF782455, each statistic judged at ITS OWN zero-chance
     * threshold (the maximum over a null of real, verified-non-homologous window pairs at
     * the same scale), over 214 verified-homologous and 427 verified-non-homologous pairs:
     *
     * <pre>
     *   statistic          recall     false positives
     *   ratio (old)          30%           1.0%
     *   cosine               77%           0.2%
     *   D2* (centred)        62%           0.0%
     * </pre>
     *
     * Cosine is both more sensitive and more specific, so this is not a recall/precision
     * trade — it is strictly better on both. It is also cheaper: O(nnz) on one merge pass
     * versus the old O(m^2) double loop over the shared support, which is why the mode got
     * faster rather than slower despite now scanning windows.
     *
     * <p>D2* (counts centred on their expectation under each window's own base composition)
     * scored better than the old statistic too, and is the more principled measure in the
     * alignment-free literature, but it lost to cosine here and carries a trap worth
     * recording: its null CANNOT be estimated by shuffling, because a shuffle flattens the
     * very compositional deviation D2* centres on. A shuffled null put its threshold far
     * too low and produced 6% false positives; only a real, homology-screened null gives it
     * an honest one. Cosine's null does not have that sensitivity.
     *
     * <p>Scale-invariance is a free bonus: cosine divides by both norms, so a window that
     * is a little longer than the candidate does not bias the score. That removes the
     * length artefact documented on the old {@code normalizeVector} — the {@code +1} pseudocount
     * in count space, which shrank short blocks toward uniformity — rather than working
     * around it.
     *
     * <p>This merge defines the score and serves the tests; the clustering computes the same
     * number faster with {@link #anyWindowMatches}, {@link #denseDot} and {@link #dotDenseSparse}.
     */
    static double cosineMerge(int[] idxA, int[] valA, int fromA, int toA, double normA,
            int[] idxB, int[] valB, int fromB, int toB, double normB) {
        if (normA <= 0 || normB <= 0) {
            return 0.0;
        }
        long dot = 0;
        int pa = fromA, pb = fromB;
        while (pa < toA && pb < toB) {
            int ia = idxA[pa], ib = idxB[pb];
            if (ia == ib) {
                dot += (long) valA[pa] * valB[pb];
                pa++;
                pb++;
            } else if (ia < ib) {
                pa++;
            } else {
                pb++;
            }
        }
        return dot / (normA * normB);
    }

    // ── Profile chance floor: length classes ────────────────────────────────────
    /**
     * The sqrt(2)-spaced length class of a block. Classes are geometric because the
     * profile's noise scales with the LOG of length, not with length: the gap between
     * 200 bp and 400 bp matters enormously, the gap between 20 kb and 40 kb not at all.
     */
    private static int lengthClass(int len) {
        if (len <= PROFILE_CLASS_BASE) {
            return 0;
        }
        int c = (int) Math.floor(2.0 * (Math.log(len / (double) PROFILE_CLASS_BASE) / LN2));
        return Math.max(0, Math.min(PROFILE_CLASS_COUNT - 1, c));
    }

    /** Representative length of a class: the shortest block that falls in it. */
    private static int classLength(int c) {
        return (int) Math.round(PROFILE_CLASS_BASE * Math.pow(2, c / 2.0));
    }

    /**
     * The cosine a candidate in length class {@code cls} must EXCEED to be believed, when
     * the decision was taken as the best of {@code nWindows} window comparisons. Returns
     * a value &gt; 1 for a scale where chance could not be measured, which no cosine can
     * clear.
     *
     * <p>Takes the CLASS, not a length, deliberately. An earlier version took the window
     * length and recovered the class with {@code lengthClass(classLength(c))}, which is
     * not the identity: {@code classLength} rounds to an int, and for every odd class the
     * rounded value falls a hair below the class boundary, so the round trip returned
     * {@code c-1} — 7 of the 18 classes silently read a floor calibrated for a different
     * scale. Passing the class removes the hazard rather than papering over it with an
     * epsilon.
     */
    private double profileFloor(int cls, int nWindows) {
        double base = profileNullFloor[cls];
        if (base >= 1.0) {
            return Double.MAX_VALUE;
        }
        // Searching W windows and keeping the best is W chances at a chance match. Charge
        // for it by moving the floor a fraction of the way from the measured chance level
        // to 1, geometrically in the number of windows.
        double penalty = (nWindows <= 1) ? 0.0
                : WINDOW_PENALTY_PER_DOUBLING * (Math.log(nWindows) / LN2) * (1.0 - base);
        return Math.min(0.999, base + penalty);
    }

    // ── Profile chance floor: calibration ───────────────────────────────────────
    /**
     * Calibrates, per length class, the highest profile score that mere chance produces
     * at that scale in THIS run's data — the profile's answer to
     * {@link #containmentFloor}.
     *
     * <h3>Why this exists</h3>
     * The containment measure has always had a chance control ({@link #containmentFloor},
     * 5 sigma clear of the null). The profile had NONE: it compared every pair, at every
     * length, against one flat threshold (MIN_SIMILARITY, 70). That is wrong in both
     * directions at once, and both were measured on MF782455 (1.39 Mb, 765 blocks) against ground
     * truth independent of either measure — pairs sharing >= 3 exact canonical 25-mers
     * (chance ~ 4^-25), cross-checked by Smith-Waterman against a shuffled null:
     *
     * <ul>
     * <li><b>Far too lax when blocks are short.</b> The null score of two NON-homologous
     * real 250 bp windows has p99 = 65 and p99.9 = 83 — so ~1% of unrelated 250 bp pairs
     * clear a flat bar of 70 per comparison, and the greedy loop offers every candidate
     * to ~90 seeds in turn. End to end that dominated the output: of the 205 blocks
     * -vector clustered, only 53% showed ANY homology to their family seed; Smith-Waterman
     * put the noise fraction at 45%, and those pairs scored at or BELOW their own shuffled
     * null (score/null 0.73–0.96), so they were not diverged homology — they were nothing.</li>
     * <li><b>Far too strict when blocks are long.</b> At 2 kb the null never once exceeded
     * -1 across 20000 draws. A flat bar of 70 there discards real homology by a huge
     * margin: blocks at 1313571 and 1320896 (5354 bp and 4415 bp) share 2028 exact 31-mers
     * and a 600 bp exact common substring — unambiguous homology — and score 62. They were
     * rejected. Both are among the 11 of the 12 longest blocks in the genome that -vector
     * left unclustered while -contain placed every one of them in a family.</li>
     * </ul>
     *
     * No flat threshold can fix this, and the constant was not simply mistuned: sweeping
     * the old MIN_SIMILARITY end-to-end trades noise for signal at nearly 1:1 (70 → 205
     * blocks at 53% verified; 80 → 102 at 75%; 90 → 29 at 100%). The bar has to depend on
     * length, because the null does.
     *
     * <h3>Why it is calibrated per run rather than tabulated</h3>
     * The null is a property of the GENOME, not of the algorithm. At 600 bp its p99 is 45
     * on MF782455 but 85 on E. coli CP006627 — a compositionally homogeneous replicon
     * makes unrelated windows resemble each other. A constant table fitted to one genome
     * would be badly wrong on the next, so the floor is measured from the data in hand,
     * exactly as containmentFloor derives its chance level from the actual set sizes.
     *
     * <h3>Method</h3>
     * For each length class that some block occupies, draw {@link #NULL_WINDOWS} windows
     * of that length from the store and score them all against each other, keeping only
     * pairs that share no exact {@link #NULL_SCREEN_K}-mer — i.e. pairs that are certainly
     * not homologous. The floor is the maximum cosine any such pair reaches.
     *
     * <p>The maximum of ~18k screened pairs is about the p99.995 point, which is
     * deliberately matched to the size of a run: a candidate is offered to every seed in
     * turn, so a run makes ~1e4-1e5 comparisons and a per-comparison false-positive rate
     * of ~5e-5 keeps expected chance absorptions to a handful rather than the hundreds a
     * flat bar admits. Drawing 192 windows and pairing them all is what makes this
     * affordable: the cost is 192 vector builds, not 18k.
     *
     * <p>Cost is a few hundred vector builds and ~18k cosines per occupied class — a small
     * fraction of the clustering itself. The k-mer sets are built for the calibration
     * sample only (a few hundred windows) and dropped immediately, so -vector keeps the
     * small, flat memory profile that is its reason to exist; it does not acquire
     * -contain's per-block k-mer index.
     */
    private void calibrateProfileFloors(int numSeqs) {
        final double[] floors = new double[PROFILE_CLASS_COUNT];
        Arrays.fill(floors, 2.0);   // > 1: unusable until measured

        final boolean[] need = new boolean[PROFILE_CLASS_COUNT];
        for (int j = 0; j < numSeqs; j++) {
            need[lengthClass((int) sequences[j][1])] = true;
        }

        final long total = store.length();
        IntStream.range(0, PROFILE_CLASS_COUNT).parallel().forEach(c -> {
            if (!need[c]) {
                return;
            }
            final int wlen = classLength(c);
            if (wlen < KMER_SIZE || wlen >= total) {
                return;
            }
            floors[c] = nullFloorForLength(wlen, total, NULL_SEED + c);
        });

        this.profileNullFloor = floors;
    }

    /**
     * The highest cosine {@link #NULL_WINDOWS} non-homologous windows of {@code wlen}
     * produce against each other — the chance level at that scale.
     *
     * <p>The null must be conditioned on the SAME event the real test is: a comparison
     * only happens when both vectors clear {@link #MIN_COSINE_NNZ}, so only windows that
     * clear it may enter the null. That is why this draws until it has
     * {@link #NULL_WINDOWS} USABLE windows rather than drawing NULL_WINDOWS and keeping
     * whatever survives.
     * The distinction is not academic — it was measured, and getting it wrong is a
     * silent, one-directional failure. At 128 bp only 5 windows in 192 yield a usable
     * vector, so the naive version took its maximum over ~10 pairs: that is the p90 of
     * the null, not its tail, and it set the floor for the 128 bp class at 42 when the
     * conditional null runs far higher. Short blocks are the bulk of a typical run
     * (452 of 765 here), so this one bug would have re-admitted most of the noise the
     * floor exists to exclude.
     *
     * <p>Returns Integer.MAX_VALUE when the draw cap is hit without enough usable
     * windows. That correctly makes the class unusable: if chance cannot be measured at
     * a scale, nothing at that scale can be believed.
     */
    private double nullFloorForLength(int wlen, long total, long seed) {
        final Random rnd = new Random(seed);
        final int[][] dense = new int[NULL_WINDOWS][];
        final double[] nrm = new double[NULL_WINDOWS];
        final long[] offsets = new long[NULL_WINDOWS];

        final int maxDraws = NULL_WINDOWS * NULL_DRAW_LIMIT;
        int built = 0;
        for (int draw = 0; draw < maxDraws && built < NULL_WINDOWS; draw++) {
            long off = (long) (rnd.nextDouble() * (total - wlen));
            int[] counts = new int[NUM_KMERS];
            accumulateKmers(store.substring(off, off + wlen), 0, wlen, counts, null);
            int distinct = 0;
            for (int v : counts) {
                distinct += (v > 0) ? 1 : 0;
            }
            if (distinct < MIN_COSINE_NNZ) {
                continue;                     // would never be compared: not part of the null
            }
            dense[built] = counts;
            nrm[built] = denseNorm(counts);
            offsets[built] = off;
            built++;
        }
        if (built < MIN_NULL_WINDOWS) {
            return 2.0;   // chance is not measurable here: nothing at this scale can be believed
        }

        final long[][] sharing = markSharing(built, (long) built * wlen,
                i -> taggedKmers(store.substring(offsets[i], offsets[i] + wlen), i));
        double best = 0.0;
        long pairs = 0;
        for (int i = 0; i < built; i++) {
            for (int j = i + 1; j < built; j++) {
                if ((sharing[i][j >>> 6] >>> j & 1L) != 0) {
                    continue;                 // the two windows may be homologous: not part of the null
                }
                pairs++;
                double scale = nrm[i] * nrm[j];
                double s = denseDot(dense[i], dense[j], scale) / scale;     // as cosineMerge
                if (s > best) {
                    best = s;
                }
            }
        }
        // A highly repetitive genome can leave almost every drawn pair sharing a k-mer, and
        // so screened out. Without this the floor would fall back to its 0.0 initialiser and
        // admit EVERYTHING at that scale — the failure would be silent and maximally wrong.
        // Too few surviving pairs means chance was not measured, so the scale is unusable.
        if (pairs < MIN_NULL_PAIRS) {
            return 2.0;
        }
        return best;
    }

    /**
     * The {@link #NULL_SCREEN_K}-mers of calibration window {@code window}, repeats
     * included, each as {@code kmer << WINDOW_BITS | window}. A non-acgt symbol restarts
     * the k-mer, as in {@link #forwardSet}.
     */
    private static long[] taggedKmers(String w, int window) {
        final long[] out = new long[Math.max(0, w.length() - NULL_SCREEN_K + 1)];
        int n = 0;
        final long mask = (1L << (2 * NULL_SCREEN_K)) - 1;
        long fwd = 0;
        int valid = 0;
        for (int p = 0; p < w.length(); p++) {
            final char ch = w.charAt(p);
            final int b = (ch < 128) ? BASE_CODE[ch] : -1;
            if (b < 0) {
                valid = 0;
                continue;
            }
            fwd = ((fwd << 2) | b) & mask;
            if (++valid >= NULL_SCREEN_K) {
                out[n++] = (fwd << WINDOW_BITS) | window;
            }
        }
        return (n == out.length) ? out : Arrays.copyOf(out, n);
    }

    /**
     * Which calibration windows share at least one k-mer: bit j of row i is set when i
     * and j do. Sorting the tagged k-mers brings the windows that hold the same one
     * together, so a single sort answers all pairs at once. Merging the k-mer sets pair
     * by pair gives the same answer but cost most of the clustering time: 73 thousand
     * merges per length class, each as long as two windows.
     *
     * @param total upper bound on the number of k-mers of all windows
     */
    static long[][] markSharing(int windows, long total, IntFunction<long[]> tagged) {
        final int words = (windows + 63) >>> 6;
        final long[][] sharing = new long[windows][words];
        final int windowMask = (1 << WINDOW_BITS) - 1;
        final KmerIndex.Partitions sorted
                = KmerIndex.Partitions.sort(windows, 2 * NULL_SCREEN_K + WINDOW_BITS, total, tagged);
        final long[] data = sorted.data;
        sorted.forEachRange((begin, end) -> {
            final long[] group = new long[words];
            final long[][] found = new long[windows][];           // of this range; merged at its end
            for (int from = begin, to; from < end; from = to) {
                final long kmer = data[from] >>> WINDOW_BITS;
                to = from + 1;
                while (to < end && data[to] >>> WINDOW_BITS == kmer) {
                    to++;
                }
                if (data[from] == data[to - 1]) {
                    continue;                     // held by one window only
                }
                Arrays.fill(group, 0);
                for (int t = from; t < to; t++) {
                    final int w = (int) data[t] & windowMask;
                    group[w >>> 6] |= 1L << w;
                }
                for (int t = from; t < to; t++) {
                    if (t > from && data[t] == data[t - 1]) {
                        continue;
                    }
                    final int w = (int) data[t] & windowMask;
                    if (found[w] == null) {
                        found[w] = new long[words];
                    }
                    for (int k = 0; k < words; k++) {
                        found[w][k] |= group[k];
                    }
                }
            }
            synchronized (sharing) {
                for (int w = 0; w < windows; w++) {
                    for (int k = 0; found[w] != null && k < words; k++) {
                        sharing[w][k] |= found[w][k];
                    }
                }
            }
        });
        return sharing;
    }

    // ── Profile chance floor: scale-matched seed windows ────────────────────────

    /**
     * The seed's own profile, recomputed over each window of {@code wlen} bases as a DENSE
     * palette-slot vector (one {@code int[NUM_KMERS]} per window, NUM_KMERS = 238). Windows step by half their
     * length so that a homologous stretch cannot fall between two of them.
     *
     * <h3>Why windowing</h3>
     * The whole-block profile answers "do these two blocks have the same overall
     * composition?", but real repeat homology is PARTIAL — a short element copied from
     * part of a long one, or two elements sharing only some modules. Averaging the shared
     * part into the whole block dilutes it away before any comparison happens, which is
     * why the profile went blind to length-disparate pairs. Comparing the candidate
     * against the best window of the seed AT THE CANDIDATE'S OWN SCALE restores it, and
     * has the second virtue of making both sides the same length — so the length artefact
     * baked into the old {@code normalizeVector}'s pseudocount cancels, and one chance floor per
     * scale is exactly the right null.
     *
     * <p>Measured on MF782455 against 25-mer-verified homology: of pairs whose candidate
     * is long enough to have an estimable profile, the whole-block comparison finds 15%
     * and the windowed one 35%. Broken out by candidate length the effect is stark — in
     * the 200-300 bp band, 5% found before, 81% after. At every length ratio above 1.5x
     * the old comparison found essentially nothing (0-1%).
     *
     * <h3>Why dense</h3>
     * The dense form lets a candidate's sparse vector be dotted against a window by direct
     * indexing ({@link #dotDenseSparse}): a branch-free O(candidate nnz) pass rather than the
     * sorted merge {@link #cosineMerge} runs, which for the near-dense windows of a long seed
     * was the dominant cost of the scan (about 4-6x faster here). The score is byte-identical
     * — same integer dot, same norm.
     *
     * <p>Cost is O(seedLen) per class regardless of window count, because the windows tile
     * the seed: 2*seedLen/wlen windows of wlen bases each, built once per (seed, class) and
     * shared by every candidate in that class.
     */
    private int[][] buildWindowDense(long seedOff, int seedLen, int wlen) {
        final int step = Math.max(1, wlen / 2);
        final int nWin = (seedLen - wlen) / step + 1;
        final int[][] windows = new int[nWin][NUM_KMERS];
        for (int w = 0; w < nWin; w++) {
            accumulateKmers(store, seedOff + (long) w * step, wlen, windows[w], null);
        }
        return windows;
    }

    /** Scatters a sparse CSR row into a dense {@code int[NUM_KMERS]} vector. */
    private static int[] denseFromSparse(int[] idx, int[] val, int from, int to) {
        final int[] d = new int[NUM_KMERS];
        for (int k = from; k < to; k++) {
            d[idx[k]] = val[k];
        }
        return d;
    }

    /** Euclidean norm of a dense {@code int[NUM_KMERS]} vector. */
    private static double denseNorm(int[] dense) {
        long acc = 0;
        for (int v : dense) {
            acc += (long) v * v;
        }
        return Math.sqrt((double) acc);
    }

    /** Dot of a dense window against a sparse candidate row: O(candidate nnz), branch-free. */
    private static long dotDenseSparse(int[] dense, int[] idx, int[] val, int from, int to) {
        long dot = 0;
        for (int k = from; k < to; k++) {
            dot += (long) dense[idx[k]] * val[k];
        }
        return dot;
    }

    // ── Clustering (shared greedy loop, sequential or parallel scan) ─────────────

    /** Runs a step whose parallel streams use all processors, or one thread only (-normal). */
    private static int onOwnThreads(boolean parallel, IntSupplier step) {
        if (parallel) {
            return step.getAsInt();
        }
        try (ForkJoinPool one = new ForkJoinPool(1)) {
            return one.submit(step::getAsInt).join();
        }
    }

    /**
     * Greedy seed-and-absorb clustering. The outer loop is sequential and
     * deterministic (a sequence becomes a new seed only if no earlier, longer
     * seed absorbed it — an order-dependent decision). The per-seed candidate
     * scan is the parallel part. Candidates are pulled from a compacted active
     * set of still- unclustered indices, kept ascending, so the seed is always
     * {@code active[0]}.
     *
     * <p>
     * Ids are COMPACT (a rejected singleton's id is reused) and the returned
     * value is the EXCLUSIVE upper bound (maxAssignedId + 1), matching the
     * original.
     *
     * <p>The blocks are sorted by length, so the seed is always the longest block left.
     */
    private int cluster(int numSeqs, boolean parallel) {
        buildKmerVectors(numSeqs);
        calibrateProfileFloors(numSeqs);

        final int[] active = IntStream.range(0, numSeqs).toArray();
        int activeLen = numSeqs;
        final int[] assignBuf = new int[numSeqs];     // reused; one slot per candidate
        int nextCluster = 2;

        while (activeLen > 0) {
            int seed = active[0];

            nextCluster++;
            clusterIds[seed] = nextCluster;

            int matched = scanSeed(seed, active, activeLen, nextCluster, parallel, assignBuf);

            // Remove singleton clusters; reuse the id so numbering stays gap-free.
            if (matched == 0) {
                nextCluster--;
                clusterIds[seed] = 0;
            }

            // Compact the active set: drop the seed (slot 0) and everything absorbed.
            int w = 0;
            for (int t = 1; t < activeLen; t++) {
                int idx = active[t];
                if (clusterIds[idx] == 0) {
                    active[w++] = idx;
                }
            }
            activeLen = w;
        }
        return nextCluster + 1;
    }

    /**
     * Fused forward+reverse candidate scan for one seed. Each candidate
     * {@code active[1..activeLen)} is judged forward first; if it clears the
     * threshold it is assigned {@code +clusterId}, otherwise it is judged
     * reverse and, on success, assigned {@code -clusterId}. This is exactly the
     * original "all forward, then all remaining reverse" outcome (forward keeps
     * priority), in a single pass.
     *
     * <p>
     * The parallel stage only writes to {@code assignBuf} (one private slot per
     * candidate) and reads shared state that does not change during the scan,
     * so it is race-free; the cluster-id writes are applied afterwards on the
     * caller.
     */
    private int scanSeed(int seedIdx, int[] active, int activeLen, int clusterId,
            boolean parallel, int[] assignBuf) {
        final int from = 1, to = activeLen;
        if (to <= from) {
            return 0;
        }

        final int nnzSeed = fwdPtr[seedIdx + 1] - fwdPtr[seedIdx];
        if (nnzSeed < MIN_COSINE_NNZ) {
            return 0;   // seed vector degenerate: nothing to compare against
        }

        final int seedLen = (int) sequences[seedIdx][1];
        final long seedOff = sequences[seedIdx][0];
        final int posId = clusterId, negId = -clusterId;
        final int[] act = active;
        final int[] fI = fwdIdx, fV = fwdVal, fP = fwdPtr;
        final int[] rI = revIdx, rV = revVal, rP = revPtr;
        final double[] fN = fwdNorm, rN = revNorm;
        final int[] out = assignBuf;
        Arrays.fill(out, 0, to - from, 0);

        // Bucket the candidates by length class. Every candidate in a class is judged at
        // the same scale, against the same seed windows and the same calibrated floor, so
        // the windows are built once per class rather than once per candidate.
        final int[] clsOf = new int[to - from];
        final int[] clsCount = new int[PROFILE_CLASS_COUNT];
        for (int p = from; p < to; p++) {
            int c = lengthClass((int) sequences[act[p]][1]);
            clsOf[p - from] = c;
            clsCount[c]++;
        }

        for (int c = 0; c < PROFILE_CLASS_COUNT; c++) {
            if (clsCount[c] == 0) {
                continue;
            }
            final int wlen = classLength(c);
            final boolean windowed = seedLen >= WINDOW_MIN_RATIO * wlen;

            // Windows of the seed at this class's scale as DENSE palette-slot vectors, or the
            // seed's own vector when the two are already the same size (then the whole-block
            // comparison IS scale-matched). Dense windows let each candidate be scored by a
            // branch-free dot (dotDenseSparse) instead of the sorted merge — identical score.
            final Windows windows = new Windows(windowed
                    ? buildWindowDense(seedOff, seedLen, wlen)
                    : new int[][]{denseFromSparse(fI, fV, fP[seedIdx], fP[seedIdx + 1])});
            final int nWin = windows.dense.length;
            final double floor = profileFloor(c, nWin);
            if (floor > 1.0) {
                continue;   // chance is unmeasurable at this scale: nothing here can be believed
            }

            final int[] positions = new int[clsCount[c]];
            int w = 0;
            for (int p = from; p < to; p++) {
                if (clsOf[p - from] == c) {
                    positions[w++] = p;
                }
            }

            IntStream stream = IntStream.range(0, positions.length);
            if (parallel && positions.length >= PARALLEL_SCAN_THRESHOLD) {
                stream = stream.parallel();
            }
            stream.forEach(t -> {
                final int p = positions[t];
                final int j = act[p];
                // Forward keeps priority over reverse, as before: every window is tried
                // forward before any is tried reverse.
                int v = 0;
                if (anyWindowMatches(windows, fI, fV, fP[j], fP[j + 1], fN[j], floor)) {
                    v = posId;
                } else if (anyWindowMatches(windows, rI, rV, rP[j], rP[j + 1], rN[j], floor)) {
                    v = negId;
                }
                out[p - from] = v;
            });
        }

        // Apply assignments single-threaded.
        int matched = 0;
        for (int p = from; p < to; p++) {
            int v = out[p - from];
            if (v != 0) {
                clusterIds[act[p]] = v;
                matched++;
            }
        }
        return matched;
    }

    /**
     * The windows of one seed at one length scale as dense vectors, with what
     * {@link #anyWindowMatches} needs to know of each: its norm, and the norms of the
     * parts from slot {@link #CUT_1} and from slot {@link #CUT_2} on.
     */
    static final class Windows {

        final int[][] dense;
        final double[] norm, tail1, tail2;

        Windows(int[][] dense) {
            final int n = dense.length;
            this.dense = dense;
            this.norm = new double[n];
            this.tail1 = new double[n];
            this.tail2 = new double[n];
            for (int q = 0; q < n; q++) {
                final long s2 = squares(dense[q], CUT_2, dense[q].length);
                final long s1 = s2 + squares(dense[q], CUT_1, CUT_2);
                norm[q] = Math.sqrt((double) (s1 + squares(dense[q], 0, CUT_1)));
                tail1[q] = Math.sqrt((double) s1);
                tail2[q] = Math.sqrt((double) s2);
            }
        }

        private static long squares(int[] v, int from, int to) {
            long acc = 0;
            for (int i = from; i < to; i++) {
                acc += (long) v[i] * v[i];
            }
            return acc;
        }
    }

    /**
     * True when the candidate row {@code idx/val[from..to)} of norm {@code norm} scores
     * above {@code floor} against any window. dot/(norm*norm) reproduces
     * {@link #cosineMerge} exactly, including its "norm &lt;= 0 -&gt; 0" guard.
     *
     * <p>This is where the scan spends its time, and nearly every pair fails by a wide
     * margin. The dot is therefore taken in three parts. After each part the rest can add
     * at most the product of the two remaining norms (Cauchy-Schwarz), and a pair that
     * cannot reach the floor even so is dropped. The palette lists the frequent 4-mers
     * first, so most pairs are decided by the first {@link #CUT_1} of its slots. The
     * bound carries a small slack against rounding: it never decides a close case.
     *
     * <p>For more than a few windows the candidate is spread into a dense vector, as far
     * as it is needed, and scored by plain loops over two arrays, which the JIT compiles
     * to vector instructions. They sum in int: the counts are not negative, so no partial
     * sum exceeds the dot, and the dot never exceeds the product of the norms — a pair
     * for which that bound could leave int takes the long sum.
     */
    static boolean anyWindowMatches(Windows windows, int[] idx, int[] val, int from, int to,
            double norm, double floor) {
        if (to - from < MIN_COSINE_NNZ || !(norm > 0)) {
            return false;
        }
        int cut1 = from;
        while (cut1 < to && idx[cut1] < CUT_1) {
            cut1++;
        }
        int cut2 = cut1;
        while (cut2 < to && idx[cut2] < CUT_2) {
            cut2++;
        }
        long acc = 0;
        for (int k = cut2; k < to; k++) {
            acc += (long) val[k] * val[k];
        }
        final double tail2 = Math.sqrt((double) acc);
        for (int k = cut1; k < cut2; k++) {
            acc += (long) val[k] * val[k];
        }
        final double tail1 = Math.sqrt((double) acc);

        final int nWin = windows.dense.length;
        final int[] spread = (nWin >= DENSE_SCAN_MIN_WINDOWS) ? SCAN_CANDIDATE.get() : null;
        boolean restSpread = false;
        if (spread != null) {
            Arrays.fill(spread, 0, CUT_1, 0);
            for (int k = from; k < cut1; k++) {
                spread[idx[k]] = val[k];
            }
        }
        for (int q = 0; q < nWin; q++) {
            if (!(windows.norm[q] > 0)) {
                continue;
            }
            final int[] w = windows.dense[q];
            final double scale = windows.norm[q] * norm;
            final double needed = floor * scale * (1 - 1e-9);
            final boolean vector = spread != null && scale < DENSE_DOT_LIMIT;

            long dot = vector ? dotDense(w, spread, 0, CUT_1) : dotDenseSparse(w, idx, val, from, cut1);
            if (dot + windows.tail1[q] * tail1 < needed) {
                continue;
            }
            if (vector && !restSpread) {
                Arrays.fill(spread, CUT_1, NUM_KMERS, 0);
                for (int k = cut1; k < to; k++) {
                    spread[idx[k]] = val[k];
                }
                restSpread = true;
            }
            dot += vector ? dotDense(w, spread, CUT_1, CUT_2) : dotDenseSparse(w, idx, val, cut1, cut2);
            if (dot + windows.tail2[q] * tail2 < needed) {
                continue;
            }
            dot += vector ? dotDense(w, spread, CUT_2, NUM_KMERS) : dotDenseSparse(w, idx, val, cut2, to);
            if (dot / scale > floor) {
                return true;
            }
        }
        return false;
    }

    /** Palette slots after which {@link #anyWindowMatches} checks whether the floor is still in reach. */
    private static final int CUT_1 = 64;
    private static final int CUT_2 = 128;

    /** Fewest windows for which spreading the candidate into a dense vector pays off. */
    private static final int DENSE_SCAN_MIN_WINDOWS = 3;

    /** Bound on the product of the norms, and so on the dot, below which {@link #dotDense} cannot overflow. */
    private static final double DENSE_DOT_LIMIT = 2.0e9;

    private static final ThreadLocal<int[]> SCAN_CANDIDATE = ThreadLocal.withInitial(() -> new int[NUM_KMERS]);

    /** Exact dot of two dense vectors whose norms multiply to {@code scale}. */
    private static long denseDot(int[] a, int[] b, double scale) {
        if (scale < DENSE_DOT_LIMIT) {
            return dotDense(a, b, 0, NUM_KMERS);
        }
        long s = 0;
        for (int i = 0; i < NUM_KMERS; i++) {
            s += (long) a[i] * b[i];
        }
        return s;
    }

    private static int dotDense(int[] a, int[] b, int from, int to) {
        int s = 0;
        for (int i = from; i < to; i++) {
            s += a[i] * b[i];
        }
        return s;
    }

    // ── Reference matching ──────────────────────────────────────────────────────
    /** Members of a cluster that vote for its name; of more members, so many spread over all of them. */
    private static final int VOTERS = 1000;
    /** One of so many bases of a cluster must be like a library entry: a few stray members give no name. */
    private static final int NAMED_SHARE = 50;

    /**
     * Names the clusters by a vote. Each member votes for the library entry it is most like, with as
     * many votes as it has bases; the entry with most votes wins, on a tie the one that the longest
     * member votes for. At least 2 % of the cluster must be like some entry. For this share a member
     * counts for no more bases than the winner has: a long tandem array is not like the entry of its unit.
     *
     * @param entry the entry that a block is most like, or -1
     * @return for every cluster the number of its entry, from 1; 0 if it has none
     */
    private int[] vote(int numClusters, IntUnaryOperator entry) {
        final int[] first = new int[numClusters + 1];            // first[c] .. first[c + 1] of members are cluster c, longest first
        for (int id : clusterIds) {
            if (id != 0) {
                first[Math.abs(id) + 1]++;
            }
        }
        for (int c = 0; c < numClusters; c++) {
            first[c + 1] += first[c];
        }
        final int[] members = new int[first[numClusters]], at = first.clone();
        for (int i = 0; i < clusterIds.length; i++) {
            if (clusterIds[i] != 0) {
                members[at[Math.abs(clusterIds[i])]++] = i;
            }
        }
        final int[] from = new int[numClusters + 1];             // the same for the voters
        for (int c = 0; c < numClusters; c++) {
            from[c + 1] = from[c] + Math.min(VOTERS, first[c + 1] - first[c]);
        }
        final int[] voter = new int[from[numClusters]];
        for (int c = 0; c < numClusters; c++) {
            final int n = from[c + 1] - from[c];
            for (int i = 0; i < n; i++) {
                voter[from[c] + i] = members[first[c] + (int) ((long) i * (first[c + 1] - first[c]) / n)];
            }
        }
        final int[] likes = new int[voter.length];
        forEachInTurn(voter.length, i -> likes[i] = entry.applyAsInt(voter[i]));

        final int[] name = new int[numClusters];
        for (int c = 0; c < numClusters; c++) {
            final Map<Integer, Long> votes = new HashMap<>();
            for (int i = from[c]; i < from[c + 1]; i++) {
                if (likes[i] >= 0) {
                    votes.merge(likes[i], sequences[voter[i]][1], Long::sum);
                }
            }
            long most = 0;
            int winner = -1;
            for (int i = from[c]; i < from[c + 1]; i++) {
                if (likes[i] >= 0 && votes.get(likes[i]) > most) {
                    most = votes.get(likes[i]);
                    winner = likes[i];
                }
            }
            if (winner < 0) {
                continue;
            }
            long like = 0, all = 0;
            for (int i = from[c]; i < from[c + 1]; i++) {
                final long bases = Math.min(sequences[voter[i]][1], referenceSeqs[winner].length());
                all += bases;
                like += (likes[i] >= 0) ? bases : 0;
            }
            name[c] = (NAMED_SHARE * like >= all) ? winner + 1 : 0;
        }
        return name;
    }

    /** Names the clusters ({@link #vote}) by the 4-mer composition of their members. */
    private int[] matchClustersToReferences(int numSeqs, int numClusters) {
        if (fwdIdx == null) {
            buildKmerVectors(numSeqs);
            calibrateProfileFloors(numSeqs);
        }
        buildReferenceKmerVectors();

        return vote(numClusters, seq -> {
            final int from = fwdPtr[seq], to = fwdPtr[seq + 1];
            return (to - from < MIN_COSINE_NNZ) ? -1 : findBestReference(seq, from, to);
        });
    }

    /**
     * The reference most similar to a sequence's forward vector (CSR row
     * {@code [seqFrom, seqTo)} of {@code fwd*}) among those that clear the chance
     * floor, in either orientation. On a tie the earlier library entry wins.
     *
     * @return reference index (0-based), or -1 if no match
     */
    private int findBestReference(int seq, int seqFrom, int seqTo) {
        final int seqLen = (int) sequences[seq][1];
        final int[] dense = denseFromSparse(fwdIdx, fwdVal, seqFrom, seqTo);
        int best = -1;
        double bestSimilarity = 0;
        for (int r = 0; r < numReferenceSeqs; r++) {
            // A library entry and a block are rarely the same length, so the floor is taken
            // at the shorter of the two — the noisier side is what sets the chance level.
            int scale = Math.min(seqLen, referenceSeqs[r].length());
            double floor = profileFloor(lengthClass(scale), 1);
            if (floor > 1.0) {
                continue;
            }
            double similarity = Math.max(
                    referenceSimilarity(refFwdIdx, refFwdVal, refFwdPtr, refFwdNorm, r, dense, fwdNorm[seq]),
                    referenceSimilarity(refRevIdx, refRevVal, refRevPtr, refRevNorm, r, dense, fwdNorm[seq]));
            if (similarity > floor && similarity > bestSimilarity) {
                best = r;
                bestSimilarity = similarity;
            }
        }
        return best;
    }

    private static double referenceSimilarity(int[] refIdx, int[] refVal, int[] refPtr, double[] refNorm, int r,
            int[] dense, double norm) {
        int rFrom = refPtr[r], rTo = refPtr[r + 1];
        if ((rTo - rFrom) < MIN_COSINE_NNZ) {
            return 0;   // short/empty ref can't match
        }
        return dotDenseSparse(dense, refIdx, refVal, rFrom, rTo) / (refNorm[r] * norm);   // as cosineMerge
    }

    // ── Containment backend (the -contain mode) ─────────────────────────────────
    /**
     * The k a containment run uses: large enough to be specific for the typical
     * block length, k = log4(L*99), forced odd, clamped to [11,24]. Ported from
     * GeneDistance's containmentK. L is the MEDIAN block length (not the maximum),
     * so a run mixing a few very long blocks with many short ones does not pick a
     * k so large that the short blocks yield no k-mers at all.
     */
    private static int containmentK(int length) {
        int k = (int) Math.ceil(Math.log(Math.max(1, length) * 99.0) / Math.log(4));
        return Math.max(CONTAIN_K_MIN, Math.min(CONTAIN_K_MAX, k | 1));
    }

    /**
     * Smallest containment ratio that counts as evidence rather than coincidence,
     * for a query of {@code nQuery} distinct k-mers tested against a container of
     * {@code nContainer} distinct k-mers.
     *
     * <p>Null model: the container's set covers a fraction {@code p = nContainer /
     * 4^k} of k-mer space, so each of the query's k-mers falls inside it by chance
     * with probability p. The shared count is then Binomial(nQuery, p), and
     * {@code c = shared / nQuery} has mean p and standard deviation
     * {@code sqrt(p(1-p)/nQuery)}. We demand that c clear the null mean by
     * {@link #CHANCE_SIGMA} standard deviations. Note that the query's size sets the
     * VARIANCE, not the mean — a bigger query gives a tighter estimate of the same
     * chance level.
     *
     * <p>This replaces the original {@code c > 10 * chance} with
     * {@code chance = max(nQuery, nContainer) / 4^k}, which was wrong twice over.
     * The mean of the null depends only on the CONTAINER's coverage, so taking a max
     * with the query's size had no meaning. Worse, "10 * p" is not a probability
     * statement and runs off the end of the scale: it exceeds 1 once the container
     * covers more than a tenth of k-mer space (nContainer > 4^k/10, i.e. ~419k
     * distinct 11-mers, reached by roughly 440kb of complex sequence), while
     * {@code c <= 1} by construction. Past that point EVERY candidate was rejected
     * unconditionally, however well it matched. Since {@link #clusterContainment}
     * seeds longest-first, the blocks most able to contain a short fragment were
     * exactly the ones that went inert — the failure landed on this mode's whole
     * reason to exist.
     *
     * <p>A deviation floor degrades gracefully instead. It sits far below
     * MIN_CONTAINMENT for ordinary seeds, so MIN_CONTAINMENT stays the binding
     * constraint and the decisions there are unchanged; it climbs as the container
     * saturates, demanding near-perfect containment from a seed that holds most of
     * k-mer space; and it forbids everything only when the container really does
     * hold every k-mer, where rejection is correct because such a set matches
     * anything.
     *
     * <p>Caveat: the binomial null assumes the query's k-mers are independent draws.
     * Overlapping k-mers share k-1 bases and real DNA is composition-skewed, so the
     * true variance is somewhat larger and the true p somewhat higher than uniform
     * sampling implies. CHANCE_SIGMA absorbs this only crudely; the floor is a sanity
     * bound against coincidence, not a calibrated p-value.
     */
    private static double containmentFloor(int nQuery, int nContainer, double pow4k) {
        final double p = nContainer / pow4k;
        if (p >= 1.0) {
            return 1.0;   // container spans k-mer space: no observation can be evidence
        }
        return p + CHANCE_SIGMA * Math.sqrt(p * (1.0 - p) / nQuery);
    }

    /** Number of k-mers two sorted, de-duplicated sets have in common (linear merge). */
    private static int intersectionCount(long[] a, long[] b) {
        int i = 0, j = 0, n = 0;
        while (i < a.length && j < b.length) {
            long x = a[i], y = b[j];
            if (x < y) {
                i++;
            } else if (x > y) {
                j++;
            } else {
                n++;
                i++;
                j++;
            }
        }
        return n;
    }

    private static long[] sortDedup(long[] buf, int m) {
        if (m == 0) {
            return EMPTY_L;
        }
        long[] r = Arrays.copyOf(buf, m);
        Arrays.sort(r);
        int d = 0;
        for (int i = 0; i < r.length; i++) {
            if (i == 0 || r[i] != r[i - 1]) {
                r[d++] = r[i];
            }
        }
        return (d == r.length) ? r : Arrays.copyOf(r, d);
    }

    /**
     * The distinct forward k-mers of a window, sorted. A match in the SAME
     * orientation is measured against this set; a match in the opposite orientation
     * is measured against {@link #reverseComplementSet} of it. With odd k no k-mer
     * equals its own reverse complement, so the two sets are disjoint and the
     * winning one gives the strand of a match.
     *
     * A non-acgt symbol resets the rolling window (the k-mer is skipped), exactly
     * as the 4-mer accumulator does. Codes are packed 2 bits/base into a long,
     * first base in the high bits. May be empty.
     */
    private static long[] forwardSet(String seq, int offset, int length, int k) {
        return kmerSet(seq, offset, length, k, true);
    }

    /** {@link #forwardSet}, in the order of first occurrence unless {@code sorted}. */
    private static long[] kmerSet(String seq, int offset, int length, int k, boolean sorted) {
        if (length < k) {
            return EMPTY_L;
        }
        final long mask = (1L << (2 * k)) - 1;
        final long[] fbuf = new long[length - k + 1];
        int m = 0;
        long fwd = 0;
        int valid = 0;
        final int end = offset + length;
        for (int p = offset; p < end; p++) {
            final char ch = seq.charAt(p);
            final int b = (ch < 128) ? BASE_CODE[ch] : -1;
            if (b < 0) {
                valid = 0;
                fwd = 0;
                continue;
            }
            fwd = ((fwd << 2) | b) & mask;
            if (valid < k) {
                valid++;
            }
            if (valid == k) {
                fbuf[m] = fwd;
                m++;
            }
        }
        return sorted ? sortDedup(fbuf, m) : hashDedup(fbuf, m);
    }

    /** Up to this many k-mers are told apart with a hash table, which then has 1 MB; more are sorted. */
    static final int MAX_HASHED = 1 << 16;
    private static final ThreadLocal<long[]> HASH = ThreadLocal.withInitial(() -> new long[1 << 10]);

    /** The hash table of this thread, with the first 2^bits slots cleared. */
    private static long[] emptyTable(int bits) {
        long[] table = HASH.get();
        if (table.length < 1 << bits) {
            table = new long[1 << bits];
            HASH.set(table);
        } else {
            Arrays.fill(table, 0, 1 << bits, 0);
        }
        return table;
    }

    /**
     * The distinct values of the first m, in the order of first occurrence. Several times
     * faster than sorting them, for users who do not need the order. Overwrites a.
     */
    static long[] hashDedup(long[] a, int m) {
        if (m > MAX_HASHED) {
            return sortDedup(a, m);
        }
        final int bits = Math.max(4, 33 - Integer.numberOfLeadingZeros(m));      // 2 to 4 slots per value
        final long[] table = emptyTable(bits);
        final int mask = (1 << bits) - 1;
        int d = 0;
        for (int i = 0; i < m; i++) {
            final long stored = a[i] + 1;                        // 0 = free slot
            int slot = (int) (a[i] * 0x9E3779B97F4A7C15L >>> (64 - bits));
            while (table[slot] != 0 && table[slot] != stored) {
                slot = (slot + 1) & mask;
            }
            if (table[slot] == 0) {
                table[slot] = stored;
                a[d++] = a[i];
            }
        }
        return Arrays.copyOf(a, d);
    }

    /**
     * {@link #forwardSet} for a block of the store: resolve the owning segment
     * once and read it with int-local coordinates (the norm — a repeat block lies
     * inside one segment), falling back to per-base global access only for the
     * rare block that spans a boundary. Mirrors {@link #accumulateKmers}.
     */
    private static long[] kmerSetStore(SeqStore store, long offset, int length, int k, boolean sorted) {
        if (length < k) {
            return EMPTY_L;
        }
        int seg = store.segmentOf(offset);
        long segStart = store.segmentStart(seg);
        String s = store.segment(seg);
        long local = offset - segStart;
        if (local + length <= s.length()) {
            return kmerSet(s, (int) local, length, k, sorted);
        }
        return forwardSetSpanning(store, offset, length, k);        // sorted: rare, and allowed in any case
    }

    private static long[] forwardSetSpanning(SeqStore store, long offset, int length, int k) {
        final long mask = (1L << (2 * k)) - 1;
        final long[] fbuf = new long[length - k + 1];
        int m = 0;
        long fwd = 0;
        int valid = 0;
        final long end = offset + length;
        for (long p = offset; p < end; p++) {
            final char ch = store.charAt(p);
            final int b = (ch < 128) ? BASE_CODE[ch] : -1;
            if (b < 0) {
                valid = 0;
                fwd = 0;
                continue;
            }
            fwd = ((fwd << 2) | b) & mask;
            if (valid < k) {
                valid++;
            }
            if (valid == k) {
                fbuf[m] = fwd;
                m++;
            }
        }
        return sortDedup(fbuf, m);
    }

    /** 0..3 for a, c, g, t of either case, -1 for anything else. */
    static int baseCode(char ch) {
        return (ch < 128) ? BASE_CODE[ch] : -1;
    }

    /** Reverse complement of one k-mer packed 2 bits/base, first base in the high bits. */
    private static long reverseComplement(long kmer, int k) {
        return KmerIndex.reverseComplement(kmer, k);
    }

    /**
     * The window's reverse-complement k-mer set, DERIVED from its forward set rather
     * than stored alongside it.
     *
     * <p>The two sets are not independent: the rolling loop that built the forward
     * set emitted, at every position, a k-mer and its reverse complement, and
     * reverse-complementation is a bijection on packed k-mers. So it maps duplicates
     * to duplicates and distinct to distinct, and re-sorting the mapped forward set
     * reproduces the reverse set exactly — this was checked against the previous
     * two-set builder over 400 blocks (complex, tandem, N-gapped and homopolymer, k
     * across [11,23]) with zero mismatches and zero size differences.
     *
     * <p>Keeping both cost 16 bytes per distinct k-mer per block, and the class doc
     * warned a large combined run wants -Xmx for it. Deriving the seed's set on
     * demand halves that to 8, and is not even a time trade: the old builder ran a
     * sortDedup per block for the reverse set, whereas a block pays this sort only
     * on the iteration where it is the seed, and each block is a seed at most once.
     */
    private static long[] reverseComplementSet(long[] fwd, int k) {
        if (fwd.length == 0) {
            return EMPTY_L;
        }
        final long[] r = new long[fwd.length];
        for (int i = 0; i < fwd.length; i++) {
            r[i] = reverseComplement(fwd[i], k);
        }
        Arrays.sort(r);   // already distinct: rc is injective, so no dedup pass is needed
        return r;
    }

    /** Builds cFwd for every block from the store, in parallel. */
    private void buildContainmentSets(int numSeqs) {
        final long[][] tF = new long[numSeqs][];
        final long[][] seqData = sequences;
        final SeqStore st = store;
        final int k = containK;
        IntStream.range(0, numSeqs).parallel().forEach(j -> {
            long offset = seqData[j][0];
            int length = (int) seqData[j][1];   // a repeat block always fits in an int
            tF[j] = kmerSetStore(st, offset, length, k, true);
        });
        cFwd = tF;
    }

    /**
     * Greedy seed-and-absorb clustering by CONTAINMENT. Same skeleton as
     * {@link #cluster} — sequential, deterministic outer loop; seed is the longest
     * remaining block ({@code active[0]}); compact ids from 3; a rejected singleton
     * reuses its id; the returned value is the exclusive upper bound. Only the
     * per-candidate test differs: a candidate joins the seed's cluster when a large
     * enough share of its k-mers occurs in the seed (see {@link #scanSeedContainment}).
     *
     * @param pairwise compare the k-mer sets pair by pair when there are too many for the index
     * @return the exclusive upper bound of the ids, or 0 when there is no index and no
     * {@code pairwise}
     */
    private int clusterContainment(int numSeqs, boolean pairwise) {
        final KmerIndex index = indexBlocks(numSeqs);
        if (index != null) {
            return clusterContainmentIndexed(numSeqs, index);
        }
        if (!pairwise) {
            return 0;
        }
        // Too many k-mers for the index: compare the sets pair by pair instead.
        buildContainmentSets(numSeqs);

        final int[] active = new int[numSeqs];
        for (int j = 0; j < numSeqs; j++) {
            active[j] = j;
        }
        int activeLen = numSeqs;

        final int[] assignBuf = new int[numSeqs];
        int nextCluster = 2;

        while (activeLen > 0) {
            int seed = active[0];

            nextCluster++;
            clusterIds[seed] = nextCluster;

            int matched = scanSeedContainment(seed, active, activeLen, nextCluster, assignBuf);

            if (matched == 0) {
                nextCluster--;
                clusterIds[seed] = 0;
            }

            int w = 0;
            for (int t = 1; t < activeLen; t++) {
                int idx = active[t];
                if (clusterIds[idx] == 0) {
                    active[w++] = idx;
                }
            }
            activeLen = w;
        }
        return nextCluster + 1;
    }

    /** Tests lower this to reach the pairwise path; see {@link #clusterContainment}. */
    static long containmentIndexLimit = KmerIndex.MAX_WORDS;

    /** Seeds that are compared with the other blocks at a time: at most this many, or so many bases. */
    private static final int SEED_BATCH = 256;
    private static final int SEED_BATCH_BASES = 1 << 22;

    /** The index of the k-mers that occur in at least two blocks, or null when it cannot be built. */
    private KmerIndex indexBlocks(int numSeqs) {
        final int k = containK;
        long total = 0;
        for (int j = 0; j < numSeqs; j++) {
            total += Math.max(0, sequences[j][1] - k + 1);
        }
        return (total > containmentIndexLimit) ? null
                : KmerIndex.build(numSeqs, k, 2, total, this::distinctKmersInParts);
    }

    /** The sorted distinct forward k-mers of a block. */
    private long[] blockKmers(int j) {
        return (cFwd != null) ? cFwd[j]
                : kmerSetStore(store, sequences[j][0], (int) sequences[j][1], containK, true);
    }

    /** {@link #blockKmers} in any order, but in the same one every time: what the index needs. */
    private long[] distinctKmers(int j) {
        return (cFwd != null) ? cFwd[j]
                : kmerSetStore(store, sequences[j][0], (int) sequences[j][1], containK, false);
    }

    /** {@link #distinctKmers} with the number of the part where the block has the k-mer, see {@link KmerIndex#build}. */
    private long[] distinctKmersInParts(int j) {
        final int length = (int) sequences[j][1], positions = length - containK + 1;
        final int s = store.segmentOf(sequences[j][0]);
        final int from = (int) (sequences[j][0] - store.segmentStart(s));
        if (positions > MAX_HASHED || length > store.segment(s).length() - from) {
            return distinctKmers(j);                             // without the parts
        }
        return (positions < 1) ? EMPTY_L : inParts(store.segment(s), from, positions, containK);
    }

    /** What a thread needs for {@link #inParts}: a hash table, which is clear between two calls, and the slots taken. */
    private static final class PartTable {

        static final ThreadLocal<PartTable> OWN = ThreadLocal.withInitial(PartTable::new);

        long[] table = new long[0];
        int[] taken = new int[0];
    }

    /** The distinct k-mers of a text, each with the number of the parts where it stands, see {@link KmerIndex#partsUpTo}. */
    @SuppressWarnings("deprecation")                            // getBytes: one byte of every letter, and quick
    static long[] inParts(String text, int from, int positions, int k) {
        final int bits = Math.max(4, 33 - Integer.numberOfLeadingZeros(positions));     // 2 to 4 slots per k-mer
        final PartTable own = PartTable.OWN.get();
        if (own.table.length < 1 << bits) {
            own.table = new long[1 << bits];
            own.taken = new int[1 << bits];
        }
        final long[] table = own.table;
        final int[] taken = own.taken;                          // most slots stay free, so they are not looked through
        final byte[] letters = new byte[positions + k - 1];
        text.getBytes(from, from + letters.length, letters, 0);
        final long mask = (1L << (2 * k)) - 1;
        final int partLength = SharedRuns.partLength(positions), slots = (1 << bits) - 1;
        long code = 0;
        int valid = 0, distinct = 0;
        int end = 0;                                            // of the part
        long part = 0;                                          // its number, from 1
        for (int i = 1 - k; i < positions; i++) {
            final int b = baseCode((char) (letters[i + k - 1] & 0xff));
            valid = (b < 0) ? 0 : valid + 1;
            code = ((code << 2) | (b & 3)) & mask;
            if (i == end) {
                part++;
                end += partLength;
            }
            if (valid < k) {
                continue;
            }
            final long stored = (part << (2 * k) | code) + 1;   // 0 = free slot
            int slot = (int) (code * 0x9E3779B97F4A7C15L >>> (64 - bits));
            long there;
            while ((there = table[slot]) != 0 && ((there - 1) & mask) != code) {
                slot = (slot + 1) & slots;
            }
            if (there == 0) {
                table[slot] = stored;
                taken[distinct++] = slot;
            } else if (there != stored) {
                final int parts = (int) (there - 1 >>> (2 * k));
                table[slot] = ((long) KmerIndex.partsUpTo(parts, (int) part - 1) << (2 * k) | code) + 1;
            }
        }
        final long[] out = new long[distinct];
        for (int n = 0; n < distinct; n++) {
            out[n] = table[taken[n]] - 1;
            table[taken[n]] = 0;
        }
        return out;
    }

    /**
     * The greedy loop of {@link #clusterContainment} on the k-mer index: the seeds, the
     * decisions and the ids are the same, but only the blocks that share a k-mer with the
     * seed are looked at, and several seeds are compared with them at a time.
     *
     * <p>Whether a seed takes a block depends on these two alone; what was clustered before
     * only tells which seed comes first. So the seeds of a batch may be compared in any order
     * as long as every block goes to the first seed that takes it. The batch is first compared
     * with itself: a block that an earlier seed takes is no seed.
     */
    private int clusterContainmentIndexed(int numSeqs, KmerIndex index) {
        final ThreadLocal<KmerIndex.Tally> tallies = ThreadLocal.withInitial(
                () -> new KmerIndex.Tally(Math.min(numSeqs, KmerIndex.STRETCH)));
        final int[] batch = new int[SEED_BATCH];
        int[] blocks = IntStream.range(0, numSeqs).toArray();    // the blocks in the index, longest first
        int nextCluster = 2;
        // Seeds that an earlier one of their batch takes are compared in vain. There are many among
        // the longest blocks, often tandem arrays, so the batches begin small.
        final int fewest = Math.min(threads(), SEED_BATCH);
        int most = fewest;

        while (blocks.length > 0) {
            final int[] block = blocks;
            final int items = block.length;
            // The first seed that takes the item so far, as 2 * seed, + 1 for its reverse complement.
            final int[] length = lengths(block);
            final AtomicIntegerArray taker = free(items);
            final long held = index.sizes();                     // k-mers of the items
            long gone = 0;                                       // and of those done with
            int at = 0;
            while (at < items && gone <= held / 4) {
                int n = 0;
                at = nextFree(taker, at);                        // the last batch may have taken it meanwhile
                for (long bases = 0; at < items && n < most && bases < SEED_BATCH_BASES; at = nextFree(taker, at + 1)) {
                    batch[n++] = at;
                    bases += sequences[block[at]][1];
                    gone += index.size(at);                      // never a candidate again
                }
                final int seeds = n, behind = at;
                final KmerIndex.Located[] located = new KmerIndex.Located[seeds];
                final Container[] container = new Container[seeds];
                final int[][] members = new int[seeds][];
                forEachInTurn(seeds, b -> {
                    if (index.size(batch[b]) >= MIN_SHARED_KMERS) {
                        container[b] = container(block[batch[b]]);
                        located[b] = index.from(index.locate(distinctKmers(block[batch[b]])), batch[b] + 1);
                        members[b] = taken(batch[b], container[b], block, length, index, located[b], batch[b] + 1, behind, tallies, taker);
                    }
                });
                int taken = 0;
                for (int b = 0; b < seeds; b++) {
                    if (taker.get(batch[b]) != FREE) {
                        located[b] = null;
                        taken++;
                    } else if (located[b] != null) {
                        take(members[b], batch[b], taker);
                    }
                }
                if (taken <= seeds / 8) {
                    most = (fewest == 1) ? 1 : Math.min(2 * most, SEED_BATCH);
                } else if (taken > seeds / 4) {
                    most = Math.max(most / 2, fewest);
                }
                // The seeds of a small batch are compared with some stretches of the others at a time: one seed
                // may need as long as all the rest of its batch.
                final int stretches = (items - behind + KmerIndex.STRETCH - 1) / KmerIndex.STRETCH;
                final int shares = (fewest == 1) ? 1 : Math.max(1, Math.min(stretches, SHARES * threads() / seeds));
                final int[][] others = new int[seeds * shares][];
                forEachInTurn(others.length, t -> {
                    final int b = t / shares, share = t % shares;
                    if (located[b] != null) {
                        final int from = behind + (int) ((long) stretches * share / shares) * KmerIndex.STRETCH;
                        final int to = Math.min(items, behind + (int) ((long) stretches * (share + 1) / shares) * KmerIndex.STRETCH);
                        others[t] = taken(batch[b], container[b], block, length, index, index.from(located[b], from), from, to, tallies, taker);
                        take(others[t], batch[b], taker);
                    }
                });

                for (int b = 0; b < seeds; b++) {
                    if (located[b] == null) {
                        continue;
                    }
                    final int id = nextCluster + 1;
                    final long first = assign(members[b], batch[b], id, block, index, taker);
                    long later = 0;
                    for (int t = b * shares; t < (b + 1) * shares; t++) {
                        later += assign(others[t], batch[b], id, block, index, taker);
                    }
                    gone += later;
                    if (first + later > 0) {
                        clusterIds[block[batch[b]]] = ++nextCluster;
                    }
                }
            }
            if (at == items) {
                break;
            }
            final int behind = at;
            blocks = index.keep(item -> item >= behind && taker.get(item) == FREE);
            for (int i = 0; i < blocks.length; i++) {
                blocks[i] = block[blocks[i]];
            }
        }
        return nextCluster + 1;
    }

    // The loops of clusterContainmentIndexed over single blocks are methods of their own. Java
    // compiled it once for every loop that ran long, each time with all that it calls.

    /** The lengths of the blocks side by side: nearly every item that shares k-mers with a seed is asked for its own. */
    private int[] lengths(int[] block) {
        final int[] length = new int[block.length];
        for (int i = 0; i < length.length; i++) {
            length[i] = (int) sequences[block[i]][1];
        }
        return length;
    }

    private static AtomicIntegerArray free(int items) {
        final AtomicIntegerArray taker = new AtomicIntegerArray(items);
        for (int i = 0; i < items; i++) {
            taker.setPlain(i, FREE);
        }
        return taker;
    }

    /** The first free item from {@code at} on, or the number of items. */
    private static int nextFree(AtomicIntegerArray taker, int at) {
        final int items = taker.length();
        while (at < items && taker.get(at) != FREE) {
            at++;
        }
        return at;
    }

    /** Puts the blocks that the seed has taken into its cluster; their k-mers together, more than 0 if there is one. */
    private long assign(int[] found, int seed, int id, int[] block, KmerIndex index, AtomicIntegerArray taker) {
        long kmers = 0;
        for (int member : found) {
            final int item = member >>> 1;
            if (taker.get(item) >>> 1 == seed) {
                clusterIds[block[item]] = (member & 1) == 0 ? id : -id;
                kmers += index.size(item);
            }
        }
        return kmers;
    }

    /** In {@link #clusterContainmentIndexed}: so many shares of the work for every thread, if there are few seeds. */
    private static final int SHARES = 3;
    /** In {@link #clusterContainmentIndexed}: no seed takes the block. */
    private static final int FREE = Integer.MAX_VALUE;
    /** Bases of undecided blocks from which on one seed keeps several threads busy. */
    private static final long PARALLEL_ORDER_BASES = 1 << 19;

    /** Notes a seed as the taker of the items, unless an earlier one takes them. */
    private static void take(int[] members, int seed, AtomicIntegerArray taker) {
        for (int member : members) {
            taker.accumulateAndGet(member >>> 1, 2 * seed | member & 1, Math::min);
        }
    }

    /** Items that belong with a seed, and those that may do so. */
    private static final class Candidates {

        int[] found = new int[16];             // 2 * item, + 1 for a reverse complement
        int n;
        long[] ask = new long[16];             // the same for those whose k-mers must be looked at in order, and the parts that have them
        int asked;
        long bases;                            // of the latter

        void found(int member) {
            found = (n < found.length) ? found : Arrays.copyOf(found, 2 * n);
            found[n++] = member;
        }

        void ask(int member, int parts, int length) {
            ask = (asked < ask.length) ? ask : Arrays.copyOf(ask, 2 * asked);
            ask[asked++] = (long) member << KmerIndex.PARTS | parts;
            bases += length;
        }
    }

    /**
     * The items from .. to - 1 that belong with a seed, as 2 * item, + 1 for a reverse
     * complement. Those that an earlier seed has taken by now may be missing.
     *
     * @param container the sequence of the seed
     * @param block   the block that is an item of the index
     * @param length  its length
     * @param located the k-mers of the seed, whose lists are at the item from, and at the item to afterwards
     */
    private int[] taken(int seed, Container container, int[] block, int[] length, KmerIndex index, KmerIndex.Located located,
            int from, int to, ThreadLocal<KmerIndex.Tally> tallies, AtomicIntegerArray taker) {
        final double pow4k = Math.pow(4, containK);
        final KmerIndex.Tally tally = tallies.get();
        final Candidates candidates = new Candidates();
        for (int lo = from; lo < to; lo += KmerIndex.STRETCH) {
            index.count(located, tally, lo, Math.min(to, lo + KmerIndex.STRETCH));
            judge(seed, lo, length, index, tally, pow4k, taker, candidates);
            tally.clear();
        }
        final int asked = candidates.asked;
        if (asked == 0) {
            return Arrays.copyOf(candidates.found, candidates.n);
        }
        // This thread may turn to another seed while it waits for the others: the tally is clear.
        final long[] undecided = candidates.ask;
        final IntConsumer decide = a -> {
            final int member = (int) (undecided[a] >>> KmerIndex.PARTS), item = member >>> 1;
            if (taker.getPlain(item) < 2 * seed || !inRuns(container, block[item], (member & 1) == 1,
                    (int) undecided[a] & KmerIndex.ALL_PARTS)) {
                undecided[a] = -1;
            }
        };
        if (candidates.bases < PARALLEL_ORDER_BASES) {
            for (int a = 0; a < asked; a++) {
                decide.accept(a);
            }
        } else {
            container.runs();                                    // built once, before the others ask for it
            Arrays.sort(undecided, 0, asked);                    // by item number: by length, descending
            forEachInTurn(asked, decide);
        }
        for (int a = 0; a < asked; a++) {
            if (undecided[a] >= 0) {
                candidates.found((int) (undecided[a] >>> KmerIndex.PARTS));
            }
        }
        return Arrays.copyOf(candidates.found, candidates.n);
    }

    /** Looks at the shares of k-mers of the items in the tally, the first of which is the item {@code lo}. */
    private void judge(int seed, int lo, int[] length, KmerIndex index, KmerIndex.Tally tally, double pow4k,
            AtomicIntegerArray taker, Candidates candidates) {
        final int kmers = index.size(seed), k = containK;
        // Nearly all pairs share too little, whatever the floor is, see byShare. The first look at
        // a block therefore needs nothing but its count and its size.
        final double least = FAR_BELOW * Math.min(MIN_CONTAINMENT, MIN_INTACT + kmers / pow4k);
        for (int t = 0; t < tally.n; t++) {
            final int own = tally.touched[t], item = lo + own;
            final int same = tally.same(own), opposite = tally.opposite(own), most = Math.max(same, opposite);
            if (most < MIN_SHARED_KMERS || most < least * index.size(item) || taker.getPlain(item) < 2 * seed) {
                continue;
            }
            final int v = byShare(most, index.size(item), kmers, pow4k);
            if (v == NO) {
                continue;
            }
            final int member = 2 * item + (same < opposite ? 1 : 0);
            if (v == YES) {
                candidates.found(member);
                continue;
            }
            final int parts = tally.parts(own, same < opposite), bases = length[item];
            if (SharedRuns.possible(parts, bases - k + 1, k, basesNeeded(bases))) {
                candidates.ask(member, parts, bases);
            }
        }
    }

    /** Threads that a parallel stream started here has. */
    private static int threads() {
        final ForkJoinPool pool = ForkJoinTask.getPool();
        return (pool != null) ? pool.getParallelism() : ForkJoinPool.getCommonPoolParallelism() + 1;
    }

    /**
     * Runs {@code step} for 0 .. n - 1 in parallel. The threads take the numbers one by one, in
     * order: a few tandem arrays may need more time than all other blocks together, and must
     * not wait for each other in one thread.
     */
    static void forEachInTurn(int n, IntConsumer step) {
        final AtomicInteger next = new AtomicInteger();
        final int workers = Math.min(n, threads());
        IntStream.range(0, workers).parallel().forEach(w -> {
            for (int i; (i = next.getAndIncrement()) < n;) {
                step.accept(i);
            }
        });
    }

    /** What the share of common k-mers says of a block; ASK_ORDER = it is for their order to decide. */
    private static final int NO = 0, YES = 1, ASK_ORDER = 2;

    /**
     * Whether a query belongs in a container that holds {@code shared} of its k-mers. They
     * must be more than chance puts there ({@link #containmentFloor}, {@link #MIN_INTACT}), and then either half of
     * the query's k-mers or half of its bases must be in the container. The second test,
     * {@code inRuns}, is what a diverged copy passes: few of its k-mers are intact, but they
     * stand in the order of the container all along the copy ({@link SharedRuns}). It needs
     * the sequences, so it is asked last.
     */
    private static boolean isContained(int shared, int nQuery, int nContainer, double pow4k, BooleanSupplier inRuns) {
        final int v = byShare(shared, nQuery, nContainer, pow4k);
        return v == YES || (v == ASK_ORDER && inRuns.getAsBoolean());
    }

    /** Just below 1: leaves the cases on the line to the exact comparison. */
    private static final double FAR_BELOW = 0.999;

    private static int byShare(int shared, int nQuery, int nContainer, double pow4k) {
        if (shared < MIN_SHARED_KMERS) {
            return NO;
        }
        // Nearly all pairs share too little to pass the last line, whatever the floor is.
        if (shared < FAR_BELOW * nQuery * Math.min(MIN_CONTAINMENT, MIN_INTACT + nContainer / pow4k)) {
            return NO;
        }
        final double c = (double) shared / nQuery;
        if (c <= containmentFloor(nQuery, nContainer, pow4k)) {
            return NO;
        }
        return (c >= MIN_CONTAINMENT) ? YES : (c - nContainer / pow4k >= MIN_INTACT) ? ASK_ORDER : NO;
    }

    /** A sequence that others are tested against; its k-mer places are built when first asked for. */
    private static final class Container {

        private final Supplier<String> text;
        private final int k;
        private volatile SharedRuns runs;

        Container(Supplier<String> text, int k) {
            this.text = text;
            this.k = k;
        }

        private SharedRuns runs() {
            final SharedRuns built = runs;
            return (built != null) ? built : build();
        }

        private synchronized SharedRuns build() {
            if (runs == null) {
                runs = new SharedRuns(text.get(), k);
            }
            return runs;
        }

        /** Whether at least MIN_CONTAINMENT of a part of a text, or of its reverse complement, lies in shared runs. */
        boolean holdsRunsOf(String text, int from, int length, boolean reverse, int parts) {
            return runs().covers(text, from, length, reverse, parts, basesNeeded(length));
        }
    }

    /** Bases of a block that must lie in shared runs. */
    private static int basesNeeded(int length) {
        return (int) Math.ceil(MIN_CONTAINMENT * length);
    }

    /** Whether a block, or its reverse complement, stands in the container in the same order. */
    private boolean inRuns(Container container, int block, boolean reverse) {
        return inRuns(container, block, reverse, KmerIndex.ALL_PARTS);
    }

    /** The same for a block that has k-mers of the container only in these of its parts. */
    private boolean inRuns(Container container, int block, boolean reverse, int parts) {
        final long start = sequences[block][0];
        final int length = (int) sequences[block][1];
        final int s = store.segmentOf(start);
        final int from = (int) (start - store.segmentStart(s));
        if (length <= store.segment(s).length() - from) {
            return container.holdsRunsOf(store.segment(s), from, length, reverse, parts);   // no copy of the block
        }
        return container.holdsRunsOf(blockText(block), 0, length, reverse, parts);
    }

    private Container container(int seed) {
        return new Container(() -> blockText(seed), containK);
    }

    private String blockText(int j) {
        return store.substring(sequences[j][0], sequences[j][0] + sequences[j][1]);
    }

    /**
     * Where a block with {@code same} k-mers of the seed in its own orientation and
     * {@code opposite} in the other belongs: 1 = with the seed, -1 = with it as a reverse
     * complement, 0 = not with it.
     */
    private int placement(int item, int nItem, int same, int opposite, Container seed, int nSeed, double pow4k) {
        final boolean reverse = same < opposite;
        if (!isContained(Math.max(same, opposite), nItem, nSeed, pow4k,
                () -> inRuns(seed, item, reverse))) {
            return 0;
        }
        return reverse ? -1 : 1;
    }

    /**
     * Containment scan of one seed against its candidates. For each candidate the
     * share of its forward k-mers found in the seed is measured in both
     * orientations — {@code sff} against the seed's forward set, {@code sfr}
     * against the seed's reverse-complement set — and the larger decides both
     * membership and strand. A candidate is absorbed when {@link #isContained} says so;
     * it is assigned {@code +clusterId} for a forward
     * match and {@code -clusterId} for a reverse one, which is how the strand
     * reaches the report (the caller turns a negative id into a negative length).
     *
     * <p>Deterministic: the scan writes only private assignBuf slots and reads
     * read-only sets, so parallel and single-threaded give the same clusters; the
     * id writes are applied afterwards, in index order.
     */
    private int scanSeedContainment(int seedIdx, int[] active, int activeLen, int clusterId, int[] assignBuf) {
        final int from = 1, to = activeLen;
        if (to <= from) {
            return 0;
        }

        final long[] seedF = cFwd[seedIdx];
        final long[] seedR = reverseComplementSet(seedF, containK);   // derived once per seed
        final int nSeed = seedF.length;
        if (nSeed < MIN_SHARED_KMERS) {
            return 0;   // seed too small: no candidate can reach MIN_SHARED_KMERS
        }

        final Container container = container(seedIdx);
        final int[] act = active;
        final long[][] F = cFwd;
        final double pow4k = Math.pow(4, containK);
        final int[] out = assignBuf;

        IntStream stream = IntStream.range(from, to);
        if ((to - from) >= PARALLEL_SCAN_THRESHOLD) {
            stream = stream.parallel();
        }

        stream.forEach(p -> {
            final int j = act[p];
            final long[] candF = F[j];
            final int nCand = candF.length;
            int v = 0;
            if (nCand >= MIN_SHARED_KMERS) {
                final int sff = intersectionCount(candF, seedF);   // same orientation
                final int sfr = intersectionCount(candF, seedR);   // reverse-complement orientation
                v = clusterId * placement(j, nCand, sff, sfr, container, nSeed, pow4k);
            }
            out[p - from] = v;
        });

        int matched = 0;
        for (int p = from; p < to; p++) {
            int v = out[p - from];
            if (v != 0) {
                clusterIds[act[p]] = v;
                matched++;
            }
        }
        return matched;
    }

    /** Counts the k-mers that a block shares with library entry r, as same << 32 | opposite. */
    private interface SharedWith {
        long count(int r);
    }

    /**
     * The library entry that contains the block ({@link #isContained}) and holds most of its
     * k-mers, or -1; ties go to the shorter, then the earlier entry.
     *
     * @param entries the entries that may share a k-mer with the block
     */
    private int bestReference(int block, int nBlock, IntStream entries, SharedWith shared, IntUnaryOperator size,
            Container[] references, double pow4k) {
        final int[] best = entries.filter(r -> size.applyAsInt(r) >= MIN_SHARED_KMERS && most(shared.count(r)) >= MIN_SHARED_KMERS)
                .boxed()
                .sorted(Comparator.<Integer>comparingInt(r -> -most(shared.count(r)))
                        .thenComparingInt(size::applyAsInt).thenComparingInt(r -> r))
                .mapToInt(Integer::intValue)
                .filter(r -> isContained(most(shared.count(r)), nBlock, size.applyAsInt(r), pow4k,
                        () -> inRuns(references[r], block, (int) (shared.count(r) >>> 32) < (int) shared.count(r))))
                .limit(1).toArray();
        return (best.length == 0) ? -1 : best[0];
    }

    private static int most(long shared) {
        return Math.max((int) (shared >>> 32), (int) shared);
    }

    private static long pack(int same, int opposite) {
        return (long) same << 32 | opposite;
    }

    /**
     * Names the clusters ({@link #vote}) by k-mers. A member is most like the entry that contains it and
     * holds most of its k-mers; on a tie the shorter entry wins, then the earlier one. References become
     * forward/reverse k-mer sets; short ones (length <= MIN_REF_LENGTH) are dropped to empty.
     */
    private int[] matchClustersToReferencesContainment(int numClusters) {
        final int n = numReferenceSeqs;
        final int k = containK;
        final String[] refs = referenceSeqs;
        long total = 0;
        for (String r : refs) {
            total += r.length();
        }
        final KmerIndex index = (total > containmentIndexLimit) ? null : KmerIndex.build(n, k, 1, total,
                r -> (refs[r].length() <= MIN_REF_LENGTH) ? EMPTY_L : forwardSet(refs[r], 0, refs[r].length(), k));
        final long[][] rF = new long[n][];
        final long[][] rR = new long[n][];
        IntStream.range(0, (index != null) ? 0 : n).parallel().forEach(r -> {
            int length = refs[r].length();
            if (length <= MIN_REF_LENGTH) {
                rF[r] = EMPTY_L;
                rR[r] = EMPTY_L;
                return;
            }
            rF[r] = forwardSet(refs[r], 0, length, k);
            rR[r] = reverseComplementSet(rF[r], k);
        });

        final double pow4k = Math.pow(4, k);
        final Container[] references = new Container[n];
        Arrays.setAll(references, r -> new Container(() -> refs[r], k));
        final ThreadLocal<KmerIndex.Tally> tallies = ThreadLocal.withInitial(() -> new KmerIndex.Tally(n));
        return vote(numClusters, seq -> {
            final long[] memF = blockKmers(seq);
            if (memF.length < MIN_SHARED_KMERS) {
                return -1;
            }
            if (index != null) {
                final KmerIndex.Tally tally = tallies.get();
                index.count(index.locate(memF), tally);
                final int best = bestReference(seq, memF.length, Arrays.stream(tally.touched, 0, tally.n),
                        r -> pack(tally.same(r), tally.opposite(r)), index::size, references, pow4k);
                tally.clear();
                return best;
            }
            final long[] shared = new long[n];
            for (int r = 0; r < n; r++) {
                shared[r] = pack(intersectionCount(memF, rF[r]), intersectionCount(memF, rR[r]));
            }
            return bestReference(seq, memF.length, IntStream.range(0, n), r -> shared[r],
                    r -> rF[r].length, references, pow4k);
        });
    }
}