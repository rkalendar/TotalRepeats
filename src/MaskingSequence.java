import java.util.Arrays;
import java.util.concurrent.atomic.LongAdder;
import java.util.function.Supplier;
import java.util.stream.IntStream;

/**
 * Repeat masker using k-mer frequency analysis.
 *
 * Algorithm: 1. Mark the windows whose canonical k-mer (a k-mer and its reverse
 * complement are one key) occurs at least twice; the forward strand answers for
 * both. 2. Take per-base coverage by these repeated k-mers. 3. Extract contiguous
 * blocks with sufficient coverage and length.
 *
 * <p>Counting canonical k-mers on one strand is exactly equivalent to counting
 * plain k-mers on both: x occurs on the two strands together as often as x and
 * its reverse complement occur on one. It needs half the keys and half the scans.
 *
 * <p>The first step is done by {@link RepeatedKmers}. All steps use the threads of
 * the common pool; the blocks do not depend on their number.
 */
public class MaskingSequence implements RepeatMasker {

    private long gapsLen = 0;
    private long repeatsLen = 0;
    private final int[] group;

    /** Bases that one task goes through; a multiple of 64. */
    private static final int STRETCH = 1 << 17;

    /** Bases of it that are looked at by one call of a method, which is soon compiled then. */
    private static final int BATCH = 1 << 10;

    // ── Public API ──────────────────────────────────────────────────────────
    public MaskingSequence() {
        this(null);
    }

    /**
     * @param group the group of every sequence of {@link #maskCombined}, numbered from 0; only
     * k-mers that occur in two groups make a block. Null: any two occurrences do
     */
    MaskingSequence(int[] group) {
        this.group = group;
    }

    /**
     * Mask repeat regions in a single sequence.
     *
     * @param seq DNA sequence (a/c/g/t/n; lower case, as FastaReader delivers it)
     * @param str short tandem repeats, [start, length, ...], ascending; their bases are
     * excluded from coverage marking
     * @param kmer k-mer length
     * @param minLenSeq minimum repeat-block length to report
     * @param gap largest number of uncovered bases bridged between two runs
     * @return flat array of [start₀, len₀, start₁, len₁, …]
     */
    @Override
    public int[] mask(String seq, int[] str, int kmer, int minLenSeq, int gap) {
        return mask(seq, () -> str, kmer, minLenSeq, gap);
    }

    /** The same; {@code str} is asked once the k-mers are counted. */
    @Override
    public int[] mask(String seq, Supplier<int[]> str, int kmer, int minLenSeq, int gap) {
        return blocks(new String[]{seq}, () -> new int[][]{str.get()}, kmer, minLenSeq, gap)[0];
    }

    /**
     * Combined / multi-chunk masker.
     *
     * Counts k-mers across ALL chunks together, so a k-mer shared between different
     * chunks (i.e. different input sequences) is a repeat in every chunk it occurs
     * in — cross-sequence repeats are detected, which {@link #mask} called per
     * sequence cannot do.
     *
     * No k-mer window ever crosses a chunk boundary, so no repeat can span a
     * sequence junction. Blocks are returned in GLOBAL long coordinates. No chunk
     * is ever concatenated, so the total length may exceed the ~2.1 Gb
     * single-String / single-array limit.
     *
     * Provably equivalent to: concatenate every sequence into one, block the
     * junctions, and call {@link #mask} once — without building the merged
     * sequence.
     *
     * @param seqs      individual sequences (chunks); each &lt; 2.1 Gb
     * @param str       the short tandem repeats of every chunk, in its own coordinates
     * @param kmer      k-mer length
     * @param minLenSeq minimum repeat-block length to report
     * @param gap       largest number of uncovered bases bridged between two runs
     * @return flat GLOBAL array [start0, len0, start1, len1, …] (long)
     */
    @Override
    public long[] maskCombined(String[] seqs, int[][] str, int kmer, int minLenSeq, int gap) {
        final int[][] local = blocks(seqs, () -> str, kmer, minLenSeq, gap);
        final long[] result = new long[Arrays.stream(local).mapToInt(u -> u.length).sum()];
        int p = 0;
        long off = 0;
        for (int c = 0; c < seqs.length; c++) {
            for (int j = 0; j + 1 < local[c].length; j += 2) {
                result[p++] = off + local[c][j];   // local start → global start
                result[p++] = local[c][j + 1];     // length (kept as-is)
            }
            off += seqs[c].length();
        }
        return result;
    }

    @Override
    public long gapsLength() {
        return gapsLen;
    }

    @Override
    public long repeatLength() {
        return repeatsLen;
    }

    /** The blocks of every sequence, in its own coordinates. */
    private int[][] blocks(String[] seqs, Supplier<int[][]> strs, int kmer, int minLenSeq, int gap) {
        /*
         * Half-kmer sensitivity: blocks whose internal high-coverage span exceeds
         * kmer/2-1 are kept. This prevents very-short spurious repeats at the
         * boundary of real repeats.
         */
        final int top = kmer / 2 - 1;
        final long[][] windows = RepeatedKmers.windows(seqs, group, kmer);
        final int[][] str = strs.get();
        final LongAdder gaps = new LongAdder();
        final int[][] result = new int[seqs.length][];
        IntStream.range(0, seqs.length).parallel().forEach(c
                -> {
            gaps.add(gaps(seqs[c]));
            result[c] = buildBlocks(windows[c], str[c], seqs[c].length(), kmer, minLenSeq, top, gap);
        });
        gapsLen = gaps.sum();
        repeatsLen = 0;
        for (int[] u : result) {
            for (int j = 1; j < u.length; j += 2) {
                repeatsLen += u[j];
            }
        }
        return result;
    }

    /** Number of gaps and ambiguous bases. */
    @SuppressWarnings("deprecation")               // getBytes: one byte of every letter, and quick
    private static long gaps(String seq) {
        final int len = seq.length();
        return IntStream.range(0, (len + STRETCH - 1) / STRETCH).parallel().mapToLong(t -> {
            final byte[] letters = new byte[BATCH];
            long n = 0;
            for (int i = t * STRETCH, to = (int) Math.min(len, (t + 1L) * STRETCH); i < to; i += BATCH) {
                final int many = Math.min(BATCH, to - i);
                seq.getBytes(i, i + many, letters, 0);
                n += gaps(letters, many);
            }
            return n;
        }).sum();
    }

    private static int gaps(byte[] letters, int many) {
        int n = 0;
        for (int i = 0; i < many; i++) {
            n += Tables.dx2[letters[i]] >>> 2;     // 4 for a gap, and 0 to 3 for the bases
        }
        return n;
    }

    // ── Block building ─────────────────────────────────────────────
    /**
     * Converts the repeated windows into a list of repeat blocks.
     *
     * The coverage of a base is 2 for every repeated window over it, one for the
     * k-mer on each strand; SSR-masked bases have none. A run of covered positions is
     * a candidate. The
     * run is retained only when at least 2 positions exceed {@code top} (the
     * half-kmer threshold), which guards against very short spurious signals.
     * Coverage reaches the last base of the last repeated k-mer, so a run ends
     * exactly where the repeat does. Retained runs separated by at most
     * {@code gap} bases are merged into one block. The runs are found in many
     * stretches of the sequence at once, and the one over a border is joined.
     */
    private static int[] buildBlocks(long[] windows, int[] str, int len, int kmer, int minLenSeq, int top, int gap) {
        final int parts = (len + STRETCH - 1) / STRETCH;
        final int[] firstStr = new int[parts];     // the STR at or after the first base of every stretch
        for (int t = 0, s = 0; t < parts; t++) {
            while (s < str.length && str[s] + str[s + 1] <= t * STRETCH) {
                s += 2;
            }
            firstStr[t] = s;
        }
        final int[][] runs = new int[parts][];
        IntStream.range(0, parts).parallel().forEach(t -> runs[t] = runs(windows, str, firstStr[t], kmer, top,
                t * STRETCH, (int) Math.min(len, (t + 1L) * STRETCH)));

        int[] blocks = new int[64];                // first and last base of every block
        int n = 0;
        int start = 0, end = -1, high = 0;         // the run at hand, until it is known that the next one does not continue it
        for (int t = 0; t <= parts; t++) {
            final int[] r = (t < parts) ? runs[t] : new int[]{len + 1, len + 1, 0};
            for (int j = 0; j < r.length; j += 3) {
                if (r[j] == end) {                 // cut where two stretches meet
                    end = r[j + 1];
                    high += r[j + 2];
                    continue;
                }
                // Require at least 2 positions with "high" coverage to confirm.
                if (high > 1) {
                    if (n > 0 && start - blocks[n - 1] - 1 <= gap) {
                        blocks[n - 1] = end - 1;   // Merge with the previous block.
                    } else {
                        if (n == blocks.length) {
                            blocks = Arrays.copyOf(blocks, 2 * n);
                        }
                        blocks[n++] = start;
                        blocks[n++] = end - 1;
                    }
                }
                start = r[j];
                end = r[j + 1];
                high = r[j + 2];
            }
        }

        // Keep the long ones, as start and length.
        int kept = 0;
        for (int b = 0; b < n; b += 2) {
            final int length = blocks[b + 1] - blocks[b] + 1;
            if (length > minLenSeq) {
                blocks[kept++] = blocks[b];
                blocks[kept++] = length;
            }
        }
        return Arrays.copyOf(blocks, kept);
    }

    /**
     * The candidate runs within the bases {@code from .. to - 1}: first base, base behind the last
     * one, and number of positions above {@code top}, 2 standing for any more. {@code from} is a multiple of 64.
     * The bases are taken 64 at a time, a bit for each.
     *
     * @param s the STR at or after {@code from} is {@code str[s] .. str[s] + str[s + 1] - 1}
     */
    private static int[] runs(long[] windows, int[] str, int s, int kmer, int top, int from, int to) {
        int[] runs = new int[96];
        int n = 0;
        int start = -1;                            // of the run at hand
        long before = (from > 0) ? windows[(from >>> 6) - 1] : 0;
        for (int i = from; i < to; i += 64) {
            final long here = windows[i >>> 6];
            long covered = ((before | here) == 0) ? 0 : covered(before, here, kmer);
            before = here;
            for (; s < str.length && str[s] - i < 64; s += 2) {
                final int first = Math.max(0, str[s] - i), behind = str[s] + str[s + 1] - i;
                if (behind > first) {
                    covered &= ~(-1L << first & -1L >>> Math.max(0, 64 - behind));
                }
                if (behind > 64) {
                    break;                         // it goes on in the next word
                }
            }
            // from one end of a run to the next, in the order of the bases
            for (long ends = covered ^ (covered << 1 | (start >= 0 ? 1 : 0)); ends != 0; ends &= ends - 1) {
                final int at = i + Long.numberOfTrailingZeros(ends);
                if (start < 0) {
                    start = at;
                    continue;
                }
                n = add(runs, n, start, at, high(windows, start, at, kmer, top));
                start = -1;
                if (n == runs.length) {
                    runs = Arrays.copyOf(runs, 2 * n);
                }
            }
        }
        if (start >= 0) {
            n = add(runs, n, start, to, high(windows, start, to, kmer, top));
        }
        return Arrays.copyOf(runs, n);
    }

    private static int add(int[] runs, int n, int start, int end, int high) {
        runs[n] = start;
        runs[n + 1] = end;
        runs[n + 2] = high;
        return n + 3;
    }

    /** The bases of a word that lie in a window of k bases that starts in it or in the word before. */
    private static long covered(long before, long here, int k) {
        int reach = 1;                             // a bit stands for the bases behind its window start, so many
        while (reach < k) {
            final int step = Math.min(reach, k - reach);
            here |= here << step | before >>> 64 - step;
            before |= before << step;
            reach += step;
        }
        return here;
    }

    /** How many bases {@code from .. to - 1} have a coverage above {@code top}: 0, 1, or 2 for any more. */
    private static int high(long[] windows, int from, int to, int k, int top) {
        long recent = 0;                           // bit j: the window that starts j bases back is repeated
        for (int i = Math.max(0, from - k + 1); i < from; i++) {
            recent = (recent << 1) | (windows[i >>> 6] >>> i & 1);
        }
        int high = 0;
        for (int i = from; i < to && high < 2; i++) {
            recent = ((recent << 1) | (windows[i >>> 6] >>> i & 1)) & (1L << k) - 1;
            high += (2 * Long.bitCount(recent) > top) ? 1 : 0;
        }
        return high;
    }
}
