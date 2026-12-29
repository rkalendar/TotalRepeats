import java.io.BufferedWriter;
import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Random;
import java.util.concurrent.atomic.AtomicIntegerArray;
import java.util.function.ObjLongConsumer;
import java.util.stream.IntStream;

/**
 * Pangenome analysis of the repeat families produced by a combined
 * (multi-file) TotalRepeats run.
 *
 * <p>The combined clustering groups homologous repeat instances detected across
 * the whole input set into families (CRP clusters). Every instance is mapped
 * back to the sequence record it came from (via the cumulative record-boundary
 * array {@code seqslen}) and from there to its <b>genome</b>. A genome is, by
 * default, one input file — all records of a multi-record FASTA (chromosomes,
 * contigs, plasmids) count as one genome — or, on request, every record on its
 * own. Each family then has a copy-number profile over the genomes, from which
 * the analysis derives:
 *
 * <ul>
 *   <li>the classic <b>core / accessory / unique</b> split (present in all /
 *       some / exactly one genome) and the four-tier classification used by
 *       bacterial pangenome tools (core ≥ 99 %, soft-core 95–99 %, shell
 *       15–95 %, cloud &lt; 15 % of genomes);</li>
 *   <li>the <b>family frequency spectrum</b> (the pangenome U-curve);</li>
 *   <li><b>rarefaction curves</b> — the expected pangenome and core sizes as
 *       genomes are added — computed <i>exactly</i> over all orderings of the
 *       genomes (no random permutations, so the result is reproducible), and a
 *       <b>Heaps' law</b> fit of the number of new families per added genome,
 *       which tells an open pangenome from a closed one;</li>
 *   <li><b>pairwise genome distances</b> — Jaccard on presence/absence (all
 *       families and accessory-only) and Bray–Curtis on copy numbers — and a
 *       <b>UPGMA tree</b> of the genomes in Newick format, with bootstrap support
 *       of its nodes;</li>
 *   <li><b>presence patterns</b>: which combinations of genomes share which
 *       families (the input of an UpSet plot);</li>
 *   <li><b>copy-number variation</b>: families whose copy number varies most
 *       between genomes, and per-genome family expansions.</li>
 * </ul>
 *
 * <p>The class is self-contained: it needs only the cluster blocks, the record
 * boundaries, the names and (optionally) the record-to-genome map, so every
 * combined run mode can use it. All numbers are formatted with
 * {@link Locale#ROOT}, so the decimal separator is a point whatever the system
 * locale is — the files are meant to be parsed.
 */
public final class PangenomeAnalysis {

    // ── Tier thresholds (fractions of the genome count), Roary/Panaroo convention ──
    static final double CORE_FRACTION = 0.99;
    static final double SOFT_CORE_FRACTION = 0.95;
    static final double SHELL_FRACTION = 0.15;

    /** Rows listed per section in the text report (the TSV files are complete). */
    private static final int TOP_PATTERNS = 50;
    private static final int TOP_CNV = 20;

    /** Families compared at a time by {@link #commonCopies}: bounds its buffer to 16 KB per genome. */
    private static final int FAMILY_BLOCK = 4096;

    /** Bootstrap replicates for up to {@link #FEW_GENOMES} genomes, and for more. */
    private static final int REPLICATES = 1000;
    private static final int REPLICATES_LARGE = 100;
    private static final int FEW_GENOMES = 100;
    private static final long BOOTSTRAP_SEED = 0x546F74616C526570L;

    /** One repeat family (CRP cluster) with its per-genome copy-number profile. */
    public static final class Family {

        public final int clusterId;        // matches the ClusterID column of the GFF report
        public final String refLabel;      // reference annotation, or "-"
        public final int[] count;          // instances per genome
        public final long[] bp;            // covered bp per genome
        public int frequency;              // number of genomes in which it is present
        public int totalMembers;
        public long totalBp;
        public String category;            // core | accessory | unique
        public String tier;                // core | soft-core | shell | cloud
        public String pattern;             // presence string over the genomes, e.g. "1101"
        public int minCopies, maxCopies;   // over all genomes (absent = 0)
        public double meanCopies, cv;      // mean and coefficient of variation over all genomes

        Family(int clusterId, String refLabel, int nGenomes) {
            this.clusterId = clusterId;
            this.refLabel = refLabel;
            this.count = new int[nGenomes];
            this.bp = new long[nGenomes];
        }
    }

    /** A set of genomes sharing exactly the same families: one row of an UpSet plot. */
    public static final class PatternGroup {

        public final String pattern;
        public final int frequency;
        public int families;
        public long bp;

        PatternGroup(String pattern, int frequency) {
            this.pattern = pattern;
            this.frequency = frequency;
        }
    }

    /** A node of the UPGMA genome tree; a leaf has {@code leaf >= 0} and no children. */
    public static final class Node {

        public final int leaf;             // genome index, or -1 for an internal node
        public final Node left, right;
        public final double height;        // distance from the leaves (UPGMA: half the merge distance)
        public final int size;             // leaves below this node
        public int support = -1;           // bootstrap support in %, or -1 (leaves, the root, not computed)

        Node(int leaf) {
            this.leaf = leaf;
            this.left = null;
            this.right = null;
            this.height = 0;
            this.size = 1;
        }

        Node(Node left, Node right, double height) {
            this.leaf = -1;
            this.left = left;
            this.right = right;
            this.height = height;
            this.size = left.size + right.size;
        }
    }

    // ── Input ────────────────────────────────────────────────────────────────
    private final int nGenomes;
    private final String[] names;
    private final long[] seqslen;          // cumulative end coordinates per record (global, long)
    private final int[] recordGenome;      // record index -> genome index
    private final String[] recordNames;
    private final boolean byFile;          // one genome = one input file (else one record)
    private final long[] genomeLength;     // bp per genome (sum of its records)

    // ── Families and aggregates ──────────────────────────────────────────────
    private final List<Family> families = new ArrayList<>();
    private final int[] ucrpCount;         // genome-specific unclustered repeats
    private final long[] ucrpBp;
    private final int[] strCount;          // short tandem repeats
    private final long[] strBp;

    private int coreCount, accessoryCount, uniqueCount;
    private long coreBp, accessoryBp, uniqueBp;
    private final int[] tierCount = new int[4];
    private final long[] tierBp = new long[4];
    private static final String[] TIER_NAMES = {"core", "soft-core", "shell", "cloud"};

    // ── Derived statistics ──────────────────────────────────────────────────
    private int[] specCount;               // families present in exactly k genomes (index k)
    private long[] specBp;
    private double[] expPan, expCore, expNew;   // rarefaction, index n = 1..N (0 unused)
    private double heapsAlpha = Double.NaN, heapsKappa = Double.NaN, heapsGamma = Double.NaN;
    private int[][] shared, union;
    private double[][] jaccard, jaccardAccessory, brayCurtis;
    private Node tree;
    private int replicates;                // bootstrap replicates behind the node support, 0 = none
    private int[] leafOrder;
    private List<PatternGroup> patterns;

    // ── Construction ────────────────────────────────────────────────────────
    /** Every sequence record is its own genome (the original behaviour). */
    public PangenomeAnalysis(ArrayList<long[]> bb, long[] seqslen, String[] names,
                             int[] refclust, String[] refsname) {
        this(bb, seqslen, names, refclust, refsname, null, null);
    }

    /**
     * @param recordGenome genome index of every record, or {@code null} to treat
     *                     every record as its own genome
     * @param genomeNames  one name per genome when {@code recordGenome} is given
     */
    public PangenomeAnalysis(ArrayList<long[]> bb, long[] seqslen, String[] names,
                             int[] refclust, String[] refsname,
                             int[] recordGenome, String[] genomeNames) {
        int nRecords = seqslen.length;
        this.seqslen = seqslen;
        this.recordNames = uniqueNames(names);
        if (recordGenome == null || genomeNames == null) {
            this.recordGenome = new int[nRecords];
            for (int i = 0; i < nRecords; i++) {
                this.recordGenome[i] = i;
            }
            this.names = this.recordNames;
            this.byFile = false;
        } else {
            if (recordGenome.length < nRecords) {
                throw new IllegalArgumentException("recordGenome covers " + recordGenome.length
                        + " records but there are " + nRecords);
            }
            this.recordGenome = recordGenome;
            this.names = uniqueNames(genomeNames);
            this.byFile = true;
        }
        this.nGenomes = this.names.length;

        this.genomeLength = new long[nGenomes];
        long prev = 0;
        for (int i = 0; i < nRecords; i++) {
            genomeLength[this.recordGenome[i]] += seqslen[i] - prev;
            prev = seqslen[i];
        }

        this.ucrpCount = new int[nGenomes];
        this.ucrpBp = new long[nGenomes];
        this.strCount = new int[nGenomes];
        this.strBp = new long[nGenomes];

        // bb index 0 = STR, index 1 = UCRP, index >= 2 = CRP families.
        for (int i = 0; i < bb.size(); i++) {
            long[] z = bb.get(i);
            if (z == null) {
                continue;
            }
            int clusterId = i + 1;       // same numbering as the GFF ClusterID column

            if (i == 0) {                // STR aggregate
                for (int j = 0; j + 1 < z.length; j += 2) {
                    int g = genomeOf(z[j]);
                    strCount[g]++;
                    strBp[g] += Math.abs(z[j + 1]);
                }
                continue;
            }
            if (i == 1) {                // UCRP: unclustered repeats
                for (int j = 0; j + 1 < z.length; j += 2) {
                    int g = genomeOf(z[j]);
                    ucrpCount[g]++;
                    ucrpBp[g] += Math.abs(z[j + 1]);
                }
                continue;
            }

            // CRP homology family
            String refLabel = "-";
            if (refclust != null && clusterId < refclust.length && refclust[clusterId] > 0
                    && refsname != null && refclust[clusterId] - 1 < refsname.length) {
                refLabel = refclust[clusterId] + ":" + refsname[refclust[clusterId] - 1];
            }
            Family f = new Family(clusterId, refLabel, nGenomes);
            for (int j = 0; j + 1 < z.length; j += 2) {
                int g = genomeOf(z[j]);
                f.count[g]++;
                f.bp[g] += Math.abs(z[j + 1]);
            }
            finishFamily(f);
            if (f.frequency == 0) {
                continue;               // defensive: empty family
            }
            classify(f);
            families.add(f);
        }

        computeSpectrum();
        computeRarefaction();
        long[][] presence = presenceBits();
        computeDistances(presence);
        computeTree();
        computeSupport(presence);
        computePatterns();
    }

    /** Appends an index to any name that occurs more than once, so columns stay distinguishable. */
    private static String[] uniqueNames(String[] in) {
        String[] out = new String[in.length];
        Map<String, Integer> seen = new HashMap<>();
        for (String s : in) {
            seen.merge(s == null ? "" : s, 1, Integer::sum);
        }
        for (int i = 0; i < in.length; i++) {
            String key = (in[i] == null) ? "" : in[i];
            String s = key.isEmpty() ? "seq" : key;
            out[i] = (seen.get(key) > 1) ? s + "#" + (i + 1) : s;
        }
        return out;
    }

    /** Maps a global start coordinate to its genome index (binary search over the record ends). */
    private int genomeOf(long start) {
        int lo = 0, hi = seqslen.length - 1;
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (seqslen[mid] > start) {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        return recordGenome[lo];        // lo = first record whose end exceeds start (or the last one)
    }

    private void finishFamily(Family f) {
        StringBuilder pat = new StringBuilder(nGenomes);
        f.minCopies = Integer.MAX_VALUE;
        double sum = 0, sumSq = 0;
        for (int g = 0; g < nGenomes; g++) {
            int c = f.count[g];
            if (c > 0) {
                f.frequency++;
            }
            pat.append(c > 0 ? '1' : '0');
            f.totalMembers += c;
            f.totalBp += f.bp[g];
            f.minCopies = Math.min(f.minCopies, c);
            f.maxCopies = Math.max(f.maxCopies, c);
            sum += c;
            sumSq += (double) c * c;
        }
        f.pattern = pat.toString();
        f.meanCopies = sum / nGenomes;
        double var = sumSq / nGenomes - f.meanCopies * f.meanCopies;
        f.cv = (f.meanCopies > 0 && var > 0) ? Math.sqrt(var) / f.meanCopies : 0.0;
    }

    private void classify(Family f) {
        if (f.frequency == nGenomes) {
            f.category = "core";
            coreCount++;
            coreBp += f.totalBp;
        } else if (f.frequency == 1) {
            f.category = "unique";
            uniqueCount++;
            uniqueBp += f.totalBp;
        } else {
            f.category = "accessory";
            accessoryCount++;
            accessoryBp += f.totalBp;
        }
        int t = tierOf(f.frequency, nGenomes);
        f.tier = TIER_NAMES[t];
        tierCount[t]++;
        tierBp[t] += f.totalBp;
    }

    /** 0 = core, 1 = soft-core, 2 = shell, 3 = cloud. */
    static int tierOf(int frequency, int nGenomes) {
        double frac = (double) frequency / nGenomes;
        if (frac >= CORE_FRACTION) {
            return 0;
        }
        if (frac >= SOFT_CORE_FRACTION) {
            return 1;
        }
        if (frac >= SHELL_FRACTION) {
            return 2;
        }
        return 3;
    }

    // ── Derived statistics ──────────────────────────────────────────────────
    private void computeSpectrum() {
        specCount = new int[nGenomes + 1];
        specBp = new long[nGenomes + 1];
        for (Family f : families) {
            specCount[f.frequency]++;
            specBp[f.frequency] += f.totalBp;
        }
    }

    /**
     * Expected pangenome / core size when {@code n} of the {@code N} genomes are
     * sampled uniformly at random, computed exactly from the frequency spectrum:
     * a family present in {@code f} genomes is missed by a sample of {@code n}
     * with probability C(N−f, n)/C(N, n) and present in every sampled genome
     * with probability C(f, n)/C(N, n). Summing over the spectrum gives the
     * average over all N! orderings without enumerating or sampling them.
     */
    private void computeRarefaction() {
        int N = nGenomes;
        expPan = new double[N + 1];
        expCore = new double[N + 1];
        expNew = new double[N + 1];
        // The two probabilities are products over i = 0..n-1, so each n extends the
        // previous product by one factor: O(N²) in all instead of O(N³).
        double[] pAbsent = new double[N + 1];   // C(N-f, n) / C(N, n)
        double[] pAll = new double[N + 1];      // C(f, n) / C(N, n)
        Arrays.fill(pAbsent, 1.0);
        Arrays.fill(pAll, 1.0);
        for (int n = 1; n <= N; n++) {
            double pan = 0, core = 0;
            int i = n - 1;
            for (int f = 1; f <= N; f++) {
                int cnt = specCount[f];
                if (cnt == 0) {
                    continue;
                }
                if (pAbsent[f] > 0) {
                    pAbsent[f] *= (double) (N - f - i) / (N - i);
                }
                if (pAll[f] > 0) {
                    pAll[f] *= (double) (f - i) / (N - i);
                }
                pan += cnt * (1.0 - pAbsent[f]);
                core += cnt * pAll[f];
            }
            expPan[n] = pan;
            expCore[n] = core;
            expNew[n] = pan - expPan[n - 1];
        }

        // Heaps' law (Tettelin et al. 2008): new(n) = kappa * n^-alpha, fitted on n = 2..N.
        double[] x = new double[N + 1];
        for (int n = 0; n <= N; n++) {
            x[n] = n;
        }
        double[] fitNew = powerFit(x, expNew, 2, N);
        if (fitNew != null) {
            heapsAlpha = -fitNew[0];
            heapsKappa = fitNew[1];
        }
        double[] fitPan = powerFit(x, expPan, 1, N);   // pan(n) = kappa' * n^gamma
        if (fitPan != null) {
            heapsGamma = fitPan[0];
        }
    }

    /** Least-squares fit of y = k·x^e in log–log space over x[from..to]; {e, k}, or null if underdetermined. */
    static double[] powerFit(double[] x, double[] y, int from, int to) {
        int n = 0;
        double sx = 0, sy = 0, sxx = 0, sxy = 0;
        for (int i = from; i <= to; i++) {
            if (y[i] <= 0 || x[i] <= 0) {
                continue;
            }
            double lx = Math.log(x[i]), ly = Math.log(y[i]);
            n++;
            sx += lx;
            sy += ly;
            sxx += lx * lx;
            sxy += lx * ly;
        }
        if (n < 2) {
            return null;
        }
        double den = n * sxx - sx * sx;
        if (den <= 1e-12) {
            return null;
        }
        double slope = (n * sxy - sx * sy) / den;
        double icpt = (sy - slope * sx) / n;
        return new double[]{slope, Math.exp(icpt)};
    }

    /** Which families each genome holds: bit i of row g is set when family i is in genome g. */
    private long[][] presenceBits() {
        int F = families.size();
        long[][] bits = new long[nGenomes][(F + 63) >>> 6];
        for (int i = 0; i < F; i++) {
            int[] count = families.get(i).count;
            for (int g = 0; g < nGenomes; g++) {
                if (count[g] > 0) {
                    bits[g][i >>> 6] |= 1L << i;
                }
            }
        }
        return bits;
    }

    private void computeDistances(long[][] bits) {
        int N = nGenomes;
        int F = families.size();
        int words = (F + 63) >>> 6;
        long[] accessoryMask = new long[words];     // families that are not core
        for (int i = 0; i < F; i++) {
            if (!"core".equals(families.get(i).category)) {
                accessoryMask[i >>> 6] |= 1L << i;
            }
        }

        long[] copies = new long[N];                // copies of all families per genome
        for (Family f : families) {
            for (int g = 0; g < N; g++) {
                copies[g] += f.count[g];
            }
        }
        long[][] common = commonCopies();

        shared = new int[N][N];
        union = new int[N][N];
        jaccard = new double[N][N];
        jaccardAccessory = new double[N][N];
        brayCurtis = new double[N][N];
        // Every pair is written by one task only, and holds integers until the final
        // division, so the result does not depend on the number of threads.
        IntStream.range(0, N).parallel().forEach(a -> {
            jaccard[a][a] = 1.0;
            jaccardAccessory[a][a] = 1.0;
            shared[a][a] = popcount(bits[a]);
            union[a][a] = shared[a][a];
            for (int b = a + 1; b < N; b++) {
                int s = 0, u = 0, sa = 0, ua = 0;
                for (int w = 0; w < words; w++) {
                    long and = bits[a][w] & bits[b][w];
                    long or = bits[a][w] | bits[b][w];
                    s += Long.bitCount(and);
                    u += Long.bitCount(or);
                    sa += Long.bitCount(and & accessoryMask[w]);
                    ua += Long.bitCount(or & accessoryMask[w]);
                }
                shared[a][b] = shared[b][a] = s;
                union[a][b] = union[b][a] = u;
                // Two genomes with no families at all are identical: J = 1, not 0.
                jaccard[a][b] = jaccard[b][a] = (u > 0) ? (double) s / u : 1.0;
                jaccardAccessory[a][b] = jaccardAccessory[b][a] = (ua > 0) ? (double) sa / ua : 1.0;

                // sum|ci - cj| = sum(ci + cj) - 2 * sum min(ci, cj)
                long sum = copies[a] + copies[b];
                long diff = sum - 2 * common[a][b];
                brayCurtis[a][b] = brayCurtis[b][a] = (sum > 0) ? (double) diff / sum : 0.0;
            }
        });
    }

    /**
     * Copies two genomes have in common, {@code sum over families of min(ci, cj)},
     * for a &lt; b. The families are taken in blocks turned to genome-major order:
     * the inner loop then reads two short contiguous arrays, which the JIT turns
     * into vector code, instead of visiting every family object for every pair.
     */
    private long[][] commonCopies() {
        final int N = nGenomes;
        final int F = families.size();
        final long[][] common = new long[N][N];
        final int[][] block = new int[N][Math.min(F, FAMILY_BLOCK)];
        for (int from = 0; from < F; from += FAMILY_BLOCK) {
            final int n = Math.min(FAMILY_BLOCK, F - from);
            for (int i = 0; i < n; i++) {
                int[] c = families.get(from + i).count;
                for (int g = 0; g < N; g++) {
                    block[g][i] = c[g];
                }
            }
            IntStream.range(0, N).parallel().forEach(a -> {
                for (int b = a + 1; b < N; b++) {
                    common[a][b] += sumOfMinima(block[a], block[b], n);
                }
            });
        }
        return common;
    }

    private static int sumOfMinima(int[] x, int[] y, int n) {
        int s = 0;                   // cannot overflow: at most the blocks of one table
        for (int i = 0; i < n; i++) {
            s += Math.min(x[i], y[i]);
        }
        return s;
    }

    private static int popcount(long[] w) {
        int c = 0;
        for (long x : w) {
            c += Long.bitCount(x);
        }
        return c;
    }

    private void computeTree() {
        double[][] d = new double[nGenomes][nGenomes];
        for (int a = 0; a < nGenomes; a++) {
            for (int b = 0; b < nGenomes; b++) {
                d[a][b] = 1.0 - jaccard[a][b];
            }
        }
        tree = upgma(d);
        leafOrder = new int[nGenomes];
        collectLeaves(tree, leafOrder, new int[1]);
    }

    /**
     * UPGMA (average linkage) on a symmetric distance matrix. Ties are broken by
     * the lowest pair of indices, so the tree is deterministic. Node heights are
     * half the merge distance; branch lengths in the Newick output are height
     * differences, so the tree is ultrametric.
     *
     * <p>Every row remembers its nearest neighbour among the later rows, and only
     * the rows a merge touches are searched again, so the work is close to O(N²)
     * where a full search for every merge takes O(N³). The merges are the same.
     */
    static Node upgma(double[][] dist) {
        int n = dist.length;
        if (n == 0) {
            return null;
        }
        Node[] nodes = new Node[n];
        double[][] d = new double[n][];
        for (int i = 0; i < n; i++) {
            nodes[i] = new Node(i);
            d[i] = dist[i].clone();
        }
        boolean[] dead = new boolean[n];
        int[] near = new int[n];             // nearest live j > i (the lowest on ties), or -1
        for (int i = 0; i < n; i++) {
            near[i] = nearestAfter(d[i], i, dead);
        }
        for (int alive = n; alive > 1; alive--) {
            int bi = -1;
            for (int i = 0; i < n; i++) {
                if (!dead[i] && near[i] >= 0 && (bi < 0 || d[i][near[i]] < d[bi][near[bi]])) {
                    bi = i;
                }
            }
            int bj = near[bi];
            Node a = nodes[bi], b = nodes[bj];
            nodes[bi] = new Node(a, b, d[bi][bj] / 2.0);
            dead[bj] = true;
            for (int k = 0; k < n; k++) {
                if (!dead[k] && k != bi) {
                    d[bi][k] = d[k][bi] = (a.size * d[bi][k] + b.size * d[bj][k]) / (a.size + b.size);
                }
            }
            near[bi] = nearestAfter(d[bi], bi, dead);
            for (int k = 0; k < bj; k++) {
                if (dead[k] || k == bi) {
                    continue;
                }
                if (near[k] == bj || near[k] == bi) {
                    near[k] = nearestAfter(d[k], k, dead);
                } else if (k < bi && (d[k][bi] < d[k][near[k]] || (d[k][bi] == d[k][near[k]] && bi < near[k]))) {
                    near[k] = bi;
                }
            }
        }
        return nodes[0];                     // the lower index survives every merge
    }

    private static int nearestAfter(double[] row, int i, boolean[] dead) {
        int best = -1;
        for (int j = i + 1; j < row.length; j++) {
            if (!dead[j] && (best < 0 || row[j] < row[best])) {
                best = j;
            }
        }
        return best;
    }

    /**
     * Bootstrap support of the genome tree. Each replicate draws as many families as
     * there are, with replacement, rebuilds the Jaccard distances and the UPGMA tree
     * from them, and votes for the groups of genomes that tree contains; the support of
     * a node is the percentage of replicates that contain exactly its genomes.
     *
     * <p>A tree always joins something, also when the data cannot tell the genomes
     * apart, so two precautions keep arbitrary choices from looking supported: every
     * replicate takes the genomes in its own random order, which breaks ties at random
     * rather than by position, and a group that joins the next one at the same height
     * is not counted. The replicates are seeded one by one, so the result is the same
     * in every run and with any number of threads.
     */
    private void computeSupport(long[][] presence) {
        final int N = nGenomes, F = families.size();
        if (N < 3 || F == 0) {
            return;
        }
        replicates = (N <= FEW_GENOMES) ? REPLICATES : REPLICATES_LARGE;

        // A group is identified by the XOR of random 64-bit labels of its genomes.
        final Random labels = new Random(BOOTSTRAP_SEED);
        final long[] label = new long[N];
        for (int g = 0; g < N; g++) {
            label[g] = labels.nextLong();
        }
        final List<Node> nodes = new ArrayList<>();
        final Map<Long, Integer> nodeOf = new HashMap<>();
        collectGroups(tree, label, Double.NaN, (node, key) -> {
            nodeOf.put(key, nodes.size());
            nodes.add(node);
        });

        final AtomicIntegerArray votes = new AtomicIntegerArray(nodes.size());
        IntStream.range(0, replicates).parallel().forEach(r -> {
            final Random rnd = new Random(mix(BOOTSTRAP_SEED + r));
            final int[] order = new int[N];              // position in this replicate -> genome
            for (int i = 0; i < N; i++) {
                int j = rnd.nextInt(i + 1);
                order[i] = order[j];
                order[j] = i;
            }
            final double[][] d = resampledDistances(presence, order, F, rnd);
            final long[] shuffled = new long[N];
            for (int i = 0; i < N; i++) {
                shuffled[i] = label[order[i]];
            }
            Node t = upgma(d);
            collectGroups(t, shuffled, t.height, (node, key) -> {
                Integer at = nodeOf.get(key);
                if (at != null) {
                    votes.incrementAndGet(at);
                }
            });
        });
        for (int i = 0; i < nodes.size(); i++) {
            nodes.get(i).support = (int) Math.round(100.0 * votes.get(i) / replicates);
        }
    }

    /**
     * Jaccard distances over a random sample of the families, drawn with replacement.
     * How often each family was drawn is held as bit planes (bit p of all counts in
     * plane p), so weighted intersections are population counts over whole words.
     */
    private static double[][] resampledDistances(long[][] presence, int[] order, int F, Random rnd) {
        final int N = order.length, words = presence[0].length;
        final int[] drawn = new int[F];
        int max = 0;
        for (int i = 0; i < F; i++) {
            max = Math.max(max, ++drawn[rnd.nextInt(F)]);
        }
        final int planes = 32 - Integer.numberOfLeadingZeros(max);
        final long[][] plane = new long[planes][words];
        for (int i = 0; i < F; i++) {
            for (int p = 0; p < planes; p++) {
                plane[p][i >>> 6] |= (long) (drawn[i] >>> p & 1) << i;
            }
        }
        final int[] size = new int[N];
        for (int i = 0; i < N; i++) {
            size[i] = weight(presence[order[i]], presence[order[i]], plane);
        }
        final double[][] d = new double[N][N];
        for (int i = 0; i < N; i++) {
            for (int j = i + 1; j < N; j++) {
                int s = weight(presence[order[i]], presence[order[j]], plane);
                int u = size[i] + size[j] - s;
                d[i][j] = d[j][i] = (u > 0) ? 1.0 - (double) s / u : 0.0;
            }
        }
        return d;
    }

    private static int weight(long[] a, long[] b, long[][] plane) {
        int sum = 0;
        for (int p = 0; p < plane.length; p++) {
            long[] w = plane[p];
            int c = 0;
            for (int k = 0; k < w.length; k++) {
                c += Long.bitCount(a[k] & b[k] & w[k]);
            }
            sum += c << p;
        }
        return sum;
    }

    /**
     * Visits the inner nodes below the root with the label of their genome set and
     * returns the label of {@code t}. With a parent height given, a node of the same
     * height as its parent is skipped: that group is not resolved.
     */
    private static long collectGroups(Node t, long[] label, double parentHeight, ObjLongConsumer<Node> visitor) {
        if (t.leaf >= 0) {
            return label[t.leaf];
        }
        double below = Double.isNaN(parentHeight) ? Double.NaN : t.height;
        long key = collectGroups(t.left, label, below, visitor) ^ collectGroups(t.right, label, below, visitor);
        if (t.size < label.length && !(parentHeight - t.height < 1e-12)) {
            visitor.accept(t, key);
        }
        return key;
    }

    /** Scrambles consecutive numbers into unrelated seeds (the SplitMix64 finaliser). */
    private static long mix(long z) {
        z = (z ^ (z >>> 30)) * 0xBF58476D1CE4E5B9L;
        z = (z ^ (z >>> 27)) * 0x94D049BB133111EBL;
        return z ^ (z >>> 31);
    }

    private static void collectLeaves(Node t, int[] out, int[] pos) {
        if (t == null) {
            return;
        }
        if (t.leaf >= 0) {
            out[pos[0]++] = t.leaf;
            return;
        }
        collectLeaves(t.left, out, pos);
        collectLeaves(t.right, out, pos);
    }

    /**
     * Newick serialisation with branch lengths; names are made Newick-safe. An inner
     * node carries its bootstrap support, when known, as its label.
     */
    static String newick(Node t, String[] names) {
        StringBuilder sb = new StringBuilder();
        appendNewick(t, names, sb);
        return sb.append(';').toString();
    }

    private static void appendNewick(Node t, String[] names, StringBuilder sb) {
        if (t.leaf >= 0) {
            sb.append(newickSafe(names[t.leaf]));
            return;
        }
        sb.append('(');
        appendNewick(t.left, names, sb);
        sb.append(':').append(f6(t.height - t.left.height)).append(',');
        appendNewick(t.right, names, sb);
        sb.append(':').append(f6(t.height - t.right.height)).append(')');
        if (t.support >= 0) {
            sb.append(t.support);
        }
    }

    private static String newickSafe(String s) {
        StringBuilder b = new StringBuilder(s.length());
        for (int i = 0; i < s.length(); i++) {
            char c = s.charAt(i);
            b.append((Character.isWhitespace(c) || c == '(' || c == ')' || c == ':' || c == ';'
                    || c == ',' || c == '\'' || c == '[' || c == ']') ? '_' : c);
        }
        return b.toString();
    }

    private void computePatterns() {
        Map<String, PatternGroup> map = new HashMap<>();
        for (Family f : families) {
            PatternGroup p = map.computeIfAbsent(f.pattern, k -> new PatternGroup(k, f.frequency));
            p.families++;
            p.bp += f.totalBp;
        }
        patterns = new ArrayList<>(map.values());
        patterns.sort(Comparator.comparingInt((PatternGroup p) -> -p.families)
                .thenComparingInt(p -> -p.frequency)
                .thenComparing(p -> p.pattern, Comparator.reverseOrder()));
    }

    // ── Accessors (used by the figure and the tests) ─────────────────────────
    public int genomeCount() {
        return nGenomes;
    }

    public String[] genomeNames() {
        return names.clone();
    }

    public long[] genomeLengths() {
        return genomeLength.clone();
    }

    public List<Family> families() {
        return Collections.unmodifiableList(families);
    }

    public int coreCount() {
        return coreCount;
    }

    public int accessoryCount() {
        return accessoryCount;
    }

    public int uniqueCount() {
        return uniqueCount;
    }

    /** Families present in exactly k genomes, index k = 1..N (index 0 unused). */
    public int[] spectrum() {
        return specCount.clone();
    }

    /** Expected pangenome size after sampling n genomes, index n = 1..N. */
    public double[] expectedPan() {
        return expPan.clone();
    }

    /** Expected core size after sampling n genomes, index n = 1..N. */
    public double[] expectedCore() {
        return expCore.clone();
    }

    /** Expected number of new families contributed by the n-th genome, index n = 1..N. */
    public double[] expectedNew() {
        return expNew.clone();
    }

    /** Heaps' law exponent (NaN when fewer than two usable points, i.e. N &lt; 3). */
    public double heapsAlpha() {
        return heapsAlpha;
    }

    public double heapsGamma() {
        return heapsGamma;
    }

    /**
     * Genomic fluidity (Kislyuk et al. 2011): over all pairs of genomes, the mean
     * share of families that only one of the two has, {@code (Ua + Ub) / (Ma + Mb)}.
     * 0 = identical family sets, 1 = nothing in common. Unlike the pangenome size it
     * does not grow with the number of genomes. NaN for fewer than two genomes.
     */
    public double fluidity() {
        double sum = 0;
        int pairs = 0;
        for (int a = 0; a < nGenomes; a++) {
            for (int b = a + 1; b < nGenomes; b++) {
                int members = union[a][b] + shared[a][b];
                sum += (members > 0) ? (double) (union[a][b] - shared[a][b]) / members : 0.0;
                pairs++;
            }
        }
        return (pairs > 0) ? sum / pairs : Double.NaN;
    }

    /**
     * Chao2 lower bound on the number of families in the whole population, from the
     * families seen in exactly one (Q1) and exactly two (Q2) of the N genomes:
     * {@code S + (N-1)/N * Q1^2 / (2 Q2)}, or {@code S + (N-1)/N * Q1 (Q1-1) / 2} when
     * Q2 = 0. NaN for fewer than three genomes, where Q2 is the core itself.
     */
    public double chao2() {
        if (nGenomes < 3) {
            return Double.NaN;
        }
        double q1 = specCount[1], q2 = specCount[2];
        double unseen = (q2 > 0) ? q1 * q1 / (2 * q2) : q1 * (q1 - 1) / 2;
        return families.size() + (double) (nGenomes - 1) / nGenomes * unseen;
    }

    public double[][] jaccard() {
        return copy(jaccard);
    }

    public double[][] brayCurtis() {
        return copy(brayCurtis);
    }

    public Node tree() {
        return tree;
    }

    /** Bootstrap replicates behind {@link Node#support}; 0 when support was not computed. */
    public int replicates() {
        return replicates;
    }

    /** Genome indices in the left-to-right order of the UPGMA tree. */
    public int[] leafOrder() {
        return leafOrder.clone();
    }

    public String newick() {
        return newick(tree, names);
    }

    public List<PatternGroup> patterns() {
        return Collections.unmodifiableList(patterns);
    }

    /** Per genome: {families present, core, accessory, unique} counts. */
    public int[][] genomeCategoryCounts() {
        int[][] r = new int[nGenomes][4];
        for (Family f : families) {
            int c = switch (f.category) {
                case "core" -> 1;
                case "accessory" -> 2;
                default -> 3;
            };
            for (int g = 0; g < nGenomes; g++) {
                if (f.count[g] > 0) {
                    r[g][0]++;
                    r[g][c]++;
                }
            }
        }
        return r;
    }

    /** Per genome: covered bp of {all families present, core, accessory, unique}. */
    private long[][] genomeCategoryBp() {
        long[][] r = new long[nGenomes][4];
        for (Family f : families) {
            int c = switch (f.category) {
                case "core" -> 1;
                case "accessory" -> 2;
                default -> 3;
            };
            for (int g = 0; g < nGenomes; g++) {
                r[g][0] += f.bp[g];
                r[g][c] += f.bp[g];
            }
        }
        return r;
    }

    private static double[][] copy(double[][] m) {
        double[][] r = new double[m.length][];
        for (int i = 0; i < m.length; i++) {
            r[i] = m[i].clone();
        }
        return r;
    }

    // ── Formatting ──────────────────────────────────────────────────────────
    private static String pct(long part, long whole) {
        return (whole > 0) ? f2(100.0 * part / whole) + "%" : "0.00%";
    }

    static String f2(double v) {
        return fixed(v, 2);
    }

    static String f4(double v) {
        return fixed(v, 4);
    }

    static String f6(double v) {
        return fixed(v, 6);
    }

    /**
     * {@code v} with exactly {@code digits} decimals (at most 9) and a decimal point:
     * the same text as {@code String.format(Locale.ROOT, "%.<digits>f", v)}, which
     * dominated the writing of large matrices. Values too close to a rounding tie to
     * be decided in floating point, negative or large ones are left to the formatter.
     */
    static String fixed(double v, int digits) {
        long unit = 1;
        for (int i = 0; i < digits; i++) {
            unit *= 10;
        }
        double scaled = v * unit;
        long whole = (long) scaled;
        double frac = scaled - whole;
        if (!(v > 0 && scaled < 1e9) || Math.abs(frac - 0.5) < 1e-6) {
            return String.format(Locale.ROOT, "%." + digits + "f", v);
        }
        long q = (frac > 0.5) ? whole + 1 : whole;
        StringBuilder sb = new StringBuilder(16).append(q / unit);
        if (digits > 0) {
            sb.append('.');
            long rest = q % unit;
            for (long p = unit / 10; p > 0; p /= 10) {
                sb.append((char) ('0' + rest / p % 10));
            }
        }
        return sb.toString();
    }

    private static String heapsVerdict(double alpha) {
        if (Double.isNaN(alpha)) {
            return "n/a";
        }
        return (alpha > 1.0) ? "closed" : "open";
    }

    /** Lists the genomes of a presence pattern, abbreviated after {@code max} names. */
    private String genomesOf(String pattern, int max) {
        StringBuilder sb = new StringBuilder();
        int listed = 0, total = 0;
        for (int g = 0; g < pattern.length(); g++) {
            if (pattern.charAt(g) == '1') {
                total++;
                if (listed < max) {
                    if (listed > 0) {
                        sb.append(',');
                    }
                    sb.append(names[g]);
                    listed++;
                }
            }
        }
        if (total > listed) {
            sb.append(",...(+").append(total - listed).append(')');
        }
        return sb.toString();
    }

    // ── Output ──────────────────────────────────────────────────────────────
    /**
     * Writes the whole report set next to {@code base}:
     * {@code _pangenome.txt} (summary), {@code _pangenome.tsv} (copy-number
     * matrix), {@code _pangenome_bp.tsv} (bp matrix),
     * {@code _pangenome_distance.tsv} (Jaccard distance matrix),
     * {@code _pangenome.nwk} (UPGMA tree) and {@code _pangenome.svg} (figure).
     */
    public void write(String base) throws IOException {
        writeSummary(base + "_pangenome.txt", base);
        writeMatrix(base + "_pangenome.tsv");
        writeBpMatrix(base + "_pangenome_bp.tsv");
        writeDistanceMatrix(base + "_pangenome_distance.tsv");
        writeNewick(base + "_pangenome.nwk");
        new PangenomeFigure(this).write(base + "_pangenome.svg");
    }

    private void writeSummary(String file, String base) throws IOException {
        int total = families.size();
        int N = nGenomes;
        try (BufferedWriter w = new BufferedWriter(new FileWriter(file))) {
            System.out.println("Saving pangenome report: " + file);

            w.write("#TotalRepeats " + TotalRepeats.VERSION + " pangenome analysis\n");
            w.write("#Genomes (N=" + N + "), one genome = one " + (byFile
                    ? "input file (all records of a file count as one genome; -pangroup=record treats every record separately)"
                    : "sequence record (-pangroup=file groups the records of a file into one genome)") + ":\n");
            int[] records = new int[N];
            StringBuilder[] recordList = new StringBuilder[N];
            for (int r = 0; r < seqslen.length; r++) {
                int g = recordGenome[r];
                int n = records[g]++;
                if (n == 0) {
                    recordList[g] = new StringBuilder(recordNames[r]);
                } else if (n < 8) {
                    recordList[g].append(", ").append(recordNames[r]);
                } else if (n == 8) {
                    recordList[g].append(", ...");
                }
            }
            for (int g = 0; g < N; g++) {
                w.write("#  " + (g + 1) + "\t" + names[g] + "\tlength=" + genomeLength[g]
                        + "\trecords=" + records[g]
                        + (byFile ? ": " + (records[g] > 0 ? recordList[g] : "") : "") + "\n");
            }
            w.write("#\n");
            w.write("#Definitions:\n");
            w.write("#  Family (CRP) = cluster of homologous repeat instances across the analysed genomes; ClusterID matches the .gff report.\n");
            w.write("#  Present in a genome = the family has >= 1 instance located in that genome.\n");
            String accRange = (N > 2) ? "present in 2.." + (N - 1) : "not possible with " + N + " genome" + (N == 1 ? "" : "s");
            w.write("#  core = present in all " + N + " genomes; accessory = " + accRange
                    + "; unique = present in exactly 1.\n");
            w.write("#  Tier = the four-level classification used by bacterial pangenome tools: core >= 99% of genomes, soft-core 95-99%, shell 15-95%, cloud < 15%.\n");
            w.write("#  Rarefaction = expected pangenome / core size when n genomes are sampled, averaged exactly over all orderings of the genomes.\n");
            w.write("#  Heaps' law (Tettelin et al. 2008): new families per added genome n(N) = kappa * N^-alpha; alpha <= 1 marks an open pangenome, alpha > 1 a closed one.\n");
            w.write("#  Jaccard = shared / union of families (1 = identical sets); jaccard_accessory excludes the core families; bray_curtis = sum|ci-cj| / sum(ci+cj) over copy numbers (0 = identical).\n");
            w.write("#  Genomic fluidity (Kislyuk et al. 2011) = mean over genome pairs of the share of families only one of the two has (0 = identical, 1 = disjoint).\n");
            w.write("#  Chao2 = estimate from below of all families in the population, from those seen in exactly one and exactly two genomes.\n");
            w.write("#  Bootstrap support = percentage of random resamplings of the families (with replacement) whose tree contains the same group of genomes.\n");
            w.write("#  A repeat is detected only where it has >= 2 copies in the search space (per record in -collate/-combinemask, the whole set in -joint),\n");
            w.write("#  so single-copy sequence shared between genomes does not form a family and is not counted here.\n");
            w.write("#  Decimal separator is '.' regardless of the system locale.\n#\n");

            // ── Summary ──
            w.write("== Summary ==\n");
            w.write("Genomes: " + N + "\n");
            w.write("Repeat families (CRP clusters): " + total + "\n");
            w.write("  core      (in " + N + " genomes): " + coreCount
                    + "\t(" + pct(coreCount, total) + ")\tbp=" + coreBp + "\n");
            w.write("  accessory (" + ((N > 2) ? "in 2.." + (N - 1) : "n/a") + "):       " + accessoryCount
                    + "\t(" + pct(accessoryCount, total) + ")\tbp=" + accessoryBp + "\n");
            w.write("  unique    (in 1 genome):       " + uniqueCount
                    + "\t(" + pct(uniqueCount, total) + ")\tbp=" + uniqueBp + "\n");
            w.write("Tiers:");
            String[] tierRange = {">=99%", "95-99%", "15-95%", "<15%"};
            for (int t = 0; t < 4; t++) {
                w.write("  " + TIER_NAMES[t] + " (" + tierRange[t] + ")=" + tierCount[t]
                        + " (" + pct(tierCount[t], total) + ", bp=" + tierBp[t] + ")");
            }
            w.write("\n");
            double avgGenome = expPan[1];
            w.write("Pangenome size (families): " + total + "\tAverage genome (families): " + f2(avgGenome)
                    + "\tCore share of an average genome: " + (avgGenome > 0 ? f2(100.0 * coreCount / avgGenome) + "%" : "n/a") + "\n");
            if (Double.isNaN(heapsAlpha)) {
                w.write("Openness (Heaps' law): n/a (needs >= 3 genomes and new families after the second genome)\n");
            } else {
                w.write("Openness (Heaps' law): alpha=" + f4(heapsAlpha) + "\tkappa=" + f2(heapsKappa)
                        + "\t-> " + heapsVerdict(heapsAlpha) + " pangenome"
                        + (N < 5 ? " (estimate from only " + N + " genomes)" : "")
                        + "\tpan(n) ~ n^gamma, gamma=" + (Double.isNaN(heapsGamma) ? "n/a" : f4(heapsGamma)) + "\n");
            }
            double chao = chao2();
            w.write("Genomic fluidity: " + (N < 2 ? "n/a (needs >= 2 genomes)" : f4(fluidity()))
                    + "\tFamilies in the population (Chao2 lower bound): "
                    + (Double.isNaN(chao) ? "n/a (needs >= 3 genomes)" : f2(chao)) + "\n");
            w.write("\n");

            // ── Spectrum ──
            w.write("== Family frequency spectrum ==\n");
            w.write("Present_in_genomes\tFamilies\tPct\tBp\tTier\n");
            for (int k = 1; k <= N; k++) {
                w.write(k + "\t" + specCount[k] + "\t" + pct(specCount[k], total) + "\t" + specBp[k]
                        + "\t" + TIER_NAMES[tierOf(k, N)] + "\n");
            }
            w.write("\n");

            // ── Rarefaction ──
            w.write("== Rarefaction (expected over all genome orderings) ==\n");
            w.write("Genomes_sampled\tPan_families\tCore_families\tNew_families\n");
            for (int n = 1; n <= N; n++) {
                w.write(n + "\t" + f2(expPan[n]) + "\t" + f2(expCore[n]) + "\t" + f2(expNew[n]) + "\n");
            }
            w.write("\n");

            // ── Per-genome summary ──
            w.write("== Per-genome summary ==\n");
            w.write("Genome\tLength_bp\tFamilies_present\tCore\tAccessory\tUnique_to_this"
                    + "\tCore_bp\tAccessory_bp\tUnique_bp\tCRP_bp\tCRP_pct\tUCRP_n\tUCRP_bp\tUCRP_pct\tSTR_n\tSTR_bp\tSTR_pct\n");
            int[][] n = genomeCategoryCounts();       // {present, core, accessory, unique}
            long[][] bp = genomeCategoryBp();
            for (int g = 0; g < N; g++) {
                long crpBp = bp[g][0];
                long L = genomeLength[g];
                w.write(names[g] + "\t" + L + "\t" + n[g][0] + "\t" + n[g][1] + "\t" + n[g][2] + "\t" + n[g][3]
                        + "\t" + bp[g][1] + "\t" + bp[g][2] + "\t" + bp[g][3]
                        + "\t" + crpBp + "\t" + pct(crpBp, L)
                        + "\t" + ucrpCount[g] + "\t" + ucrpBp[g] + "\t" + pct(ucrpBp[g], L)
                        + "\t" + strCount[g] + "\t" + strBp[g] + "\t" + pct(strBp[g], L) + "\n");
            }
            w.write("\n");

            // ── Pairwise ──
            w.write("== Pairwise genome comparison ==\n");
            w.write("genome_i\tgenome_j\tshared\tunion\tjaccard\tjaccard_accessory\tbray_curtis\n");
            for (int a = 0; a < N; a++) {
                for (int b = a + 1; b < N; b++) {
                    w.write(names[a] + "\t" + names[b] + "\t" + shared[a][b] + "\t" + union[a][b]
                            + "\t" + f4(jaccard[a][b]) + "\t" + f4(jaccardAccessory[a][b])
                            + "\t" + f4(brayCurtis[a][b]) + "\n");
                }
            }
            w.write("\n");

            // ── Tree ──
            w.write("== Genome clustering (UPGMA on Jaccard distance = 1 - jaccard) ==\n");
            w.write(newick() + "\n");
            w.write("(also written to " + new File(base + "_pangenome.nwk").getName()
                    + "; the full distance matrix is in " + new File(base + "_pangenome_distance.tsv").getName() + ")\n\n");

            if (replicates > 0) {
                w.write("[bootstrap support of every group of genomes, % of " + replicates
                        + " resamplings of the families; also the node labels in the tree above]\n");
                w.write("Support\tHeight\tGenomes\tGenome_names\n");
                writeSupport(w, tree);
                w.write("\n");
            }

            // ── Patterns ──
            w.write("== Presence patterns (top " + Math.min(TOP_PATTERNS, patterns.size()) + " of "
                    + patterns.size() + "; 1 = present, genome order as listed in the header) ==\n");
            w.write("Pattern\tGenomes\tFamilies\tBp\tGenome_names\n");
            int shown = 0;
            for (PatternGroup p : patterns) {
                if (shown++ >= TOP_PATTERNS) {
                    break;
                }
                w.write(p.pattern + "\t" + p.frequency + "\t" + p.families + "\t" + p.bp
                        + "\t" + genomesOf(p.pattern, 6) + "\n");
            }
            w.write("\n");

            // ── Copy-number variation ──
            w.write("== Copy-number variation ==\n");
            w.write("[core families with the most variable copy number (top " + TOP_CNV + " by CV)]\n");
            w.write("ClusterID\tRefLabel\tMinCopies\tMaxCopies\tMeanCopies\tCV\tFold\n");
            List<Family> cores = new ArrayList<>();
            for (Family f : families) {
                if ("core".equals(f.category)) {
                    cores.add(f);
                }
            }
            cores.sort(Comparator.comparingDouble((Family f) -> -f.cv).thenComparingInt(f -> f.clusterId));
            shown = 0;
            for (Family f : cores) {
                if (shown++ >= TOP_CNV) {
                    break;
                }
                w.write(f.clusterId + "\t" + f.refLabel + "\t" + f.minCopies + "\t" + f.maxCopies
                        + "\t" + f2(f.meanCopies) + "\t" + f4(f.cv)
                        + "\t" + f2((double) f.maxCopies / Math.max(1, f.minCopies)) + "\n");
            }
            w.write("\n[per-genome expansions: >= 2x the mean copy number of the other genomes and >= 3 extra copies; families present in >= 2 genomes]\n");
            w.write("Genome\tClusterID\tRefLabel\tCopies_here\tMean_others\tFold\tExtra_copies\n");
            List<List<double[]>> expansions = new ArrayList<>();   // per genome: {familyIndex, copies, meanOthers}
            for (int g = 0; g < N; g++) {
                expansions.add(new ArrayList<>());
            }
            for (int i = 0; i < families.size(); i++) {
                Family f = families.get(i);
                if (f.frequency < 2 || N < 2) {
                    continue;
                }
                for (int g = 0; g < N; g++) {
                    double others = (double) (f.totalMembers - f.count[g]) / (N - 1);
                    if (f.count[g] >= 2.0 * others && f.count[g] - others >= 3.0) {
                        expansions.get(g).add(new double[]{i, f.count[g], others});
                    }
                }
            }
            for (int g = 0; g < N; g++) {
                List<double[]> exp = expansions.get(g);
                exp.sort((p, q) -> Double.compare((q[1] - q[2]), (p[1] - p[2])));
                shown = 0;
                for (double[] e : exp) {
                    if (shown++ >= TOP_CNV) {
                        break;
                    }
                    Family f = families.get((int) e[0]);
                    String fold = (e[2] > 0) ? f2(e[1] / e[2]) : "inf";
                    w.write(names[g] + "\t" + f.clusterId + "\t" + f.refLabel + "\t" + (int) e[1]
                            + "\t" + f2(e[2]) + "\t" + fold + "\t" + f2(e[1] - e[2]) + "\n");
                }
            }
            w.write("\n");

            // ── Core families ──
            w.write("== Core families (common to all genomes; by bp) ==\n");
            w.write("ClusterID\tRefLabel\tMembers\tBp\tMinCopies\tMaxCopies\tCV\n");
            cores.sort(Comparator.comparingLong((Family f) -> -f.totalBp).thenComparingInt(f -> f.clusterId));
            for (Family f : cores) {
                w.write(f.clusterId + "\t" + f.refLabel + "\t" + f.totalMembers + "\t" + f.totalBp
                        + "\t" + f.minCopies + "\t" + f.maxCopies + "\t" + f4(f.cv) + "\n");
            }
            w.write("\n");

            // ── Unique families ──
            w.write("== Genome-specific (unique) families (by bp) ==\n");
            List<List<Family>> uniques = new ArrayList<>();
            for (int g = 0; g < N; g++) {
                uniques.add(new ArrayList<>());
            }
            for (Family f : families) {
                if ("unique".equals(f.category)) {
                    int g = 0;
                    while (f.count[g] == 0) {
                        g++;
                    }
                    uniques.get(g).add(f);
                }
            }
            for (int g = 0; g < N; g++) {
                final int gg = g;
                w.write("[" + names[g] + "]\n");
                w.write("ClusterID\tRefLabel\tMembers\tBp\n");
                List<Family> u = uniques.get(g);
                u.sort(Comparator.comparingLong((Family f) -> -f.bp[gg]).thenComparingInt(f -> f.clusterId));
                for (Family f : u) {
                    w.write(f.clusterId + "\t" + f.refLabel + "\t" + f.count[g] + "\t" + f.bp[g] + "\n");
                }
                w.write("\n");
            }
        }
    }

    /** One row per inner node below the root, from the root downwards. */
    private void writeSupport(BufferedWriter w, Node t) throws IOException {
        if (t.leaf >= 0) {
            return;
        }
        if (t.support >= 0) {
            char[] members = new char[nGenomes];
            Arrays.fill(members, '0');
            int[] leaves = new int[t.size];
            collectLeaves(t, leaves, new int[1]);
            for (int g : leaves) {
                members[g] = '1';
            }
            w.write(t.support + "\t" + f6(t.height) + "\t" + t.size + "\t" + genomesOf(new String(members), 12) + "\n");
        }
        writeSupport(w, t.left);
        writeSupport(w, t.right);
    }

    /**
     * Machine-readable copy-number matrix: one row per CRP family (plus the STR
     * and UCRP aggregates) and one column per genome. The first columns keep
     * the layout of earlier releases; the new ones are appended at the end.
     */
    private void writeMatrix(String file) throws IOException {
        try (BufferedWriter w = new BufferedWriter(new FileWriter(file))) {
            System.out.println("Saving pangenome matrix: " + file);
            StringBuilder header = new StringBuilder("ClusterID\tType\tCategory\tFrequency\tRefLabel");
            for (int g = 0; g < nGenomes; g++) {
                header.append("\t").append(names[g]);
            }
            header.append("\tTotalMembers\tTotalBp\tTier\tPattern\tMinCopies\tMaxCopies\tMeanCopies\tCV\n");
            w.write(header.toString());

            writeAggregateRow(w, 1, "STR", strCount, strBp);
            writeAggregateRow(w, 2, "UCRP", ucrpCount, ucrpBp);
            for (Family f : families) {
                StringBuilder row = new StringBuilder();
                row.append(f.clusterId).append("\tCRP\t").append(f.category)
                        .append("\t").append(f.frequency).append("\t").append(f.refLabel);
                for (int g = 0; g < nGenomes; g++) {
                    row.append("\t").append(f.count[g]);
                }
                row.append("\t").append(f.totalMembers).append("\t").append(f.totalBp)
                        .append("\t").append(f.tier).append("\t").append(f.pattern)
                        .append("\t").append(f.minCopies).append("\t").append(f.maxCopies)
                        .append("\t").append(f2(f.meanCopies)).append("\t").append(f4(f.cv)).append("\n");
                w.write(row.toString());
            }
        }
    }

    private void writeAggregateRow(BufferedWriter w, int id, String type, int[] cnt, long[] bp) throws IOException {
        StringBuilder row = new StringBuilder();
        StringBuilder pat = new StringBuilder();
        int freq = 0, members = 0, min = Integer.MAX_VALUE, max = 0;
        long total = 0;
        for (int g = 0; g < nGenomes; g++) {
            if (cnt[g] > 0) {
                freq++;
            }
            pat.append(cnt[g] > 0 ? '1' : '0');
            members += cnt[g];
            total += bp[g];
            min = Math.min(min, cnt[g]);
            max = Math.max(max, cnt[g]);
        }
        row.append(id).append("\t").append(type).append("\taggregate\t").append(freq).append("\t-");
        for (int g = 0; g < nGenomes; g++) {
            row.append("\t").append(cnt[g]);
        }
        row.append("\t").append(members).append("\t").append(total).append("\t-\t").append(pat)
                .append("\t").append(min).append("\t").append(max)
                .append("\t").append(f2((double) members / nGenomes)).append("\t-\n");
        w.write(row.toString());
    }

    /** Covered bp per family and genome, same row layout as the copy-number matrix. */
    private void writeBpMatrix(String file) throws IOException {
        try (BufferedWriter w = new BufferedWriter(new FileWriter(file))) {
            System.out.println("Saving pangenome bp matrix: " + file);
            StringBuilder header = new StringBuilder("ClusterID\tType\tCategory\tFrequency\tRefLabel");
            for (int g = 0; g < nGenomes; g++) {
                header.append("\t").append(names[g]);
            }
            header.append("\tTotalBp\n");
            w.write(header.toString());
            writeAggregateBpRow(w, 1, "STR", strCount, strBp);
            writeAggregateBpRow(w, 2, "UCRP", ucrpCount, ucrpBp);
            for (Family f : families) {
                StringBuilder row = new StringBuilder();
                row.append(f.clusterId).append("\tCRP\t").append(f.category)
                        .append("\t").append(f.frequency).append("\t").append(f.refLabel);
                for (int g = 0; g < nGenomes; g++) {
                    row.append("\t").append(f.bp[g]);
                }
                row.append("\t").append(f.totalBp).append("\n");
                w.write(row.toString());
            }
        }
    }

    private void writeAggregateBpRow(BufferedWriter w, int id, String type, int[] cnt, long[] bp) throws IOException {
        StringBuilder row = new StringBuilder();
        int freq = 0;
        long total = 0;
        for (int g = 0; g < nGenomes; g++) {
            if (cnt[g] > 0) {
                freq++;
            }
            total += bp[g];
        }
        row.append(id).append("\t").append(type).append("\taggregate\t").append(freq).append("\t-");
        for (int g = 0; g < nGenomes; g++) {
            row.append("\t").append(bp[g]);
        }
        row.append("\t").append(total).append("\n");
        w.write(row.toString());
    }

    /** Square Jaccard distance matrix (1 - jaccard over all families), genome names on both axes. */
    private void writeDistanceMatrix(String file) throws IOException {
        try (BufferedWriter w = new BufferedWriter(new FileWriter(file))) {
            System.out.println("Saving pangenome distance matrix: " + file);
            StringBuilder sb = new StringBuilder("JaccardDistance");
            for (int g = 0; g < nGenomes; g++) {
                sb.append("\t").append(names[g]);
            }
            sb.append("\n");
            for (int a = 0; a < nGenomes; a++) {
                sb.append(names[a]);
                for (int b = 0; b < nGenomes; b++) {
                    sb.append("\t").append(f4(1.0 - jaccard[a][b]));
                }
                sb.append("\n");
            }
            w.write(sb.toString());
        }
    }

    private void writeNewick(String file) throws IOException {
        try (BufferedWriter w = new BufferedWriter(new FileWriter(file))) {
            System.out.println("Saving pangenome tree: " + file);
            w.write(newick());
            w.write("\n");
        }
    }
}
