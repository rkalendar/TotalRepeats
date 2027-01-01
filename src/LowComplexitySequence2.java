import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.stream.IntStream;

/**
 * Detects and masks low-complexity / simple-sequence-repeat (SSR) regions
 * in a nucleotide sequence using a sliding di/trinucleotide diversity score.
 *
 * Sentinel values used in the working byte array:
 *   0–3  = ACGT (after dx2 remapping)
 *   4    = ambiguous / N base
 *   5    = masked (SSR) position
 */
public class LowComplexitySequence2 {

    // -----------------------------------------------------------------------
    // Constants
    // -----------------------------------------------------------------------

    /** Window length for the diversity score calculation. */
    private static final int WINDOW = 17;

    /** Minimum run length (bp) before a candidate region is masked. */
    private static final int SSR_MIN_RUN = 30;

    /** Minimum block length (bp) kept in the final SSR block list. */
    private static final int MIN_BLOCK_LEN = 50;

    /** Sentinel value written into the working array for masked bases. */
    private static final byte MASKED = 5;

    /** Sentinel value used for ambiguous (N) bases in the dx2 encoding. */
    private static final byte AMBIGUOUS = 4;

    /** Windows that one task counts; a multiple of 64, so that no two tasks write one word. */
    private static final int STRETCH = 1 << 16;

    /** Windows that one call of a method looks at, a multiple of 64. */
    private static final int BATCH = 1 << 11;

    // -----------------------------------------------------------------------
    // State
    // -----------------------------------------------------------------------

    private int    length = 0;
    private int[]  ibloks = new int[0];
    private int    totalssr = 0;

    // -----------------------------------------------------------------------
    // Public API
    // -----------------------------------------------------------------------

    /**
     * Scans {@code seq} for SSR / low-complexity blocks and populates the
     * internal state (block list, total length).
     *
     * @param seq          nucleotide sequence string
     * @param telomer      diversity threshold / gap-bridging length;
     *                     set to 0 to skip SSR detection
     * @param ssrDetection {@code false} forces telomer=0 (no masking)
     */
    public void FindAllSSRs(String seq, int telomer, boolean ssrDetection) {
        if (!ssrDetection) {
            telomer = 0;
        }

        length = seq.length();
        final int[] runs = (telomer > 0 && length >= WINDOW + 3) ? lowRuns(seq, telomer) : new int[0];
        final ArrayList<Integer> blocks = new ArrayList<>(128);
        for (int r = 0; r < runs.length;) {
            final int start = runs[r];
            int end = runs[r + 1];
            r += 2;
            // Bridge short gaps between the runs (up to telomer bases); so many bases are added at the end, too.
            while (r < runs.length && runs[r] - end <= telomer) {
                end = Math.max(end, runs[r + 1]);
                r += 2;
            }
            final int len = (int) Math.min(length, (long) end + telomer) - start;
            if (len >= MIN_BLOCK_LEN) {
                blocks.add(start);
                blocks.add(len);
            }
        }

        // Store block pairs.
        ibloks = new int[blocks.size()];
        for (int k = 0; k < blocks.size(); k++) {
            ibloks[k] = blocks.get(k);
        }

        totalssr = 0;
        for (int k = 0; k + 1 < ibloks.length; k += 2) {
            totalssr += ibloks[k + 1];
        }
    }

    /** Returns the SSR blocks as a single-element list containing the flat int array. */
    public List<int[]> blocks() {
        return Collections.singletonList(ibloks.clone());
    }

    /** Returns a new byte map of the sequence (4 = SSR region, 0 = normal). */
    public byte[] MapBytes() {
        final byte[] map = new byte[length];
        for (int k = 0; k + 1 < ibloks.length; k += 2) {
            Arrays.fill(map, ibloks[k], ibloks[k] + ibloks[k + 1], AMBIGUOUS);
        }
        return map;
    }

    /** Returns the flat array of (start, length) pairs for each SSR block. */
    public int[] IntBlocks() {
        return ibloks.clone();
    }

    /** Returns the total number of bases covered by detected SSR blocks. */
    public int GetTotalRepeats() {
        return totalssr;
    }

    // -----------------------------------------------------------------------
    // Internal masking logic
    // -----------------------------------------------------------------------

    /**
     * The low-complexity runs of {@code seq}, whose di/trinucleotide diversity score
     * falls below {@code threshold}: first base and the base behind the last one of each.
     *
     * <p>A run begins at a window with a low score and goes on until {@link #WINDOW} windows
     * with a high one, or with an ambiguous base in front, have been passed over. The scores are
     * counted by all threads, each in its own stretches; what remains of them is two bits for a window.
     */
    @SuppressWarnings("deprecation")                 // getBytes: one byte of every letter, and quick
    private static int[] lowRuns(String seq, int threshold) {
        final int l = seq.length(), windows = l - WINDOW;
        final long[] low = new long[(windows + 63) >>> 6], stop = new long[low.length];
        IntStream.range(0, (windows + STRETCH - 1) / STRETCH).parallel().forEach(t -> {
            final int from = t * STRETCH, n = Math.min(STRETCH, windows - from);
            final byte[] b = new byte[BATCH + WINDOW];
            for (int i = 0; i < n; i += BATCH) {
                final int many = Math.min(BATCH, n - i);
                seq.getBytes(from + i, from + i + many + WINDOW, b, 0);
                judge(b, many, threshold, low, stop, (from + i) >>> 6);
            }
        });

        int[] runs = new int[64];
        int n = 0;
        for (int x = next(low, 0, windows); x < windows;) {
            int e = next(stop, x + 1, windows);
            for (int u = 0; u < WINDOW && e < windows; u++) {
                e = next(stop, e + 1, windows);
            }
            int after = e;
            if (e - x > SSR_MIN_RUN) {
                after = Math.min(e + WINDOW, l);
                if (n == runs.length) {
                    runs = Arrays.copyOf(runs, 2 * n);
                }
                runs[n++] = Math.max(0, x - 1);
                runs[n++] = after;
            }
            x = next(low, after, windows);
        }
        return Arrays.copyOf(runs, n);
    }

    /** The first bit from {@code from} on that is set, or {@code end} when there is none before it. */
    private static int next(long[] bits, int from, int end) {
        if (from >= end) {
            return end;
        }
        int w = from >>> 6;
        long left = bits[w] & -1L << from;
        while (left == 0) {
            if (++w == bits.length) {
                return end;
            }
            left = bits[w];
        }
        return (w << 6) + Long.numberOfTrailingZeros(left);
    }

    // Each loop is a method of its own: short ones are compiled soon, which counts when the sequence is short, too.

    /**
     * Sets the bits of the first {@code n} windows of the letters {@code b}, which become codes. In {@code low}
     * is a bit for a window with fewer than {@code threshold} distinct di- and trinucleotides, in {@code stop}
     * for one with more, or with an ambiguous base in front.
     *
     * @param word the word of the first 64 windows
     */
    static void judge(byte[] b, int n, int threshold, long[] low, long[] stop, int word) {
        final int gaps = codes(b, n + WINDOW);
        if (gaps == 0) {
            plain(b, n, threshold, low, stop, word);
            return;
        }
        final byte[] k2 = new byte[n];
        if (gaps < n + WINDOW) {                     // all of them: many a sequence has millions in a row
            count(b, k2, 0, n);
        }
        for (int i = 0; i < n; i += 64) {
            long lows = 0, stops = 0;
            for (int j = Math.min(n, i + 64) - 1; j >= i; j--) {
                final int gap = b[j] >>> 2;          // 1 for an ambiguous base
                lows = lows << 1 | ((k2[j] - threshold) >>> 31) & ~gap;
                stops = stops << 1 | ((threshold - k2[j]) >>> 31) | gap;
            }
            low[word + (i >>> 6)] = lows;
            stop[word + (i >>> 6)] = stops;
        }
    }

    /** Makes codes of {@code n} letters; the number of ambiguous bases among them. */
    private static int codes(byte[] b, int n) {
        int gaps = 0;
        for (int i = 0; i < n; i++) {
            b[i] = Tables.dx2[b[i]];
            gaps += b[i] >>> 2;
        }
        return gaps;
    }

    /**
     * The same for windows without ambiguous bases, four at a time. Four windows in a row have 12 di- and
     * trinucleotides in common, and these alone are more than the threshold in most of a genome.
     * A bit stands for each of the 16 dinucleotides and the 64 trinucleotides.
     */
    private static void plain(byte[] b, int n, int threshold, long[] low, long[] stop, int word) {
        int code = b[4] << 2 | b[5];                 // the last three bases
        int two1 = 0, two2 = 0;                      // of the first and the second four of those 12
        long three1 = 0, three2 = 0;
        long lows = 0, stops = 0;
        for (int i = -8; i < n; i += 4) {
            int two = 0;
            long three = 0;                          // of the last four, which begin 12 bases behind the first window
            code = code << 8 | b[i + 14] << 6 | b[i + 15] << 4 | b[i + 16] << 2 | b[i + 17];
            two = 1 << (code >>> 8 & 15) | 1 << (code >>> 6 & 15) | 1 << (code >>> 4 & 15) | 1 << (code >>> 2 & 15);
            three = 1L << (code >>> 6) | 1L << (code >>> 4) | 1L << (code >>> 2) | 1L << code;
            if (i >= 0) {
                if (Integer.bitCount(two1 | two2 | two) + Long.bitCount(three1 | three2 | three) > threshold) {
                    stops |= 15L << i;
                } else {
                    int known = 0;                   // the next window lacks at most two of them, so many more are above it
                    for (int j = i; j < i + 4 && j < n; j++, known--) {
                        if (known <= 0) {
                            final int over = distinct(b, j) - threshold;
                            lows |= (long) (over >>> 31) << j;
                            known = (over + 1) >> 1;
                        }
                        stops |= (known > 0 ? 1L : 0) << j;
                    }
                }
                if ((i & 63) == 60 || i + 4 >= n) {
                    low[word + (i >>> 6)] = lows;
                    stop[word + (i >>> 6)] = (i + 4 >= n) ? stops & -1L >>> -n : stops;
                    lows = 0;
                    stops = 0;
                }
            }
            two1 = two2;
            three1 = three2;
            two2 = two;
            three2 = three;
        }
    }

    /** The number of distinct di- and trinucleotides of the window at {@code i}; it has one dinucleotide more. */
    private static int distinct(byte[] b, int i) {
        int code = b[i] << 2 | b[i + 1], two = 0;
        long three = 0;
        for (int j = i + 2; j <= i + WINDOW; j++) {
            two |= 1 << (code & 15);
            code = (code << 2 | b[j]) & 63;
            three |= 1L << code;
        }
        return Integer.bitCount(two | 1 << (code & 15)) + Long.bitCount(three);
    }

    /** The numbers of any windows, from one to the next. */
    private static void count(byte[] b, byte[] k2, int from, int to) {
        final int[] v2 = new int[25], v3 = new int[125];
        int distinct = 0;
        for (int i = from; i < from + WINDOW; i++) {
            distinct += (v2[5 * b[i] + b[i + 1]]++ == 0) ? 1 : 0;
        }
        for (int i = from; i < from + WINDOW - 1; i++) {
            distinct += (v3[25 * b[i] + 5 * b[i + 1] + b[i + 2]]++ == 0) ? 1 : 0;
        }
        k2[from] = (byte) distinct;

        for (int i = from + 1; i < to; i++) {
            // Remove the leftmost di- and trinucleotide, add the rightmost ones.
            distinct -= (--v2[5 * b[i - 1] + b[i]] == 0) ? 1 : 0;
            distinct -= (--v3[25 * b[i - 1] + 5 * b[i] + b[i + 1]] == 0) ? 1 : 0;
            distinct += (v2[5 * b[i + WINDOW - 1] + b[i + WINDOW]]++ == 0) ? 1 : 0;
            distinct += (v3[25 * b[i + WINDOW - 2] + 5 * b[i + WINDOW - 1] + b[i + WINDOW]]++ == 0) ? 1 : 0;
            k2[i] = (byte) distinct;
        }
    }
}
