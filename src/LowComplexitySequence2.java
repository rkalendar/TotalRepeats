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

    /** Windows that one task counts. */
    private static final int STRETCH = 1 << 17;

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

        final byte[] b = simpleRepeatsMasking(seq.getBytes(StandardCharsets.US_ASCII), telomer);

        final int n = b.length;
        length = n;
        final ArrayList<Integer> blocks = new ArrayList<>(128);

        int i = 0;
        while (i < n) {
            if (b[i] != MASKED) {
                i++;
                continue;
            }

            final int start = i;
            int e   = i + 1;
            int gap = 0;

            // Bridge short gaps between masked runs (up to telomer non-masked bases).
            while (e < n) {
                if (b[e] == MASKED) {
                    gap = 0;
                    e++;
                } else if (gap < telomer) {
                    gap++;
                    e++;
                } else {
                    break;
                }
            }

            final int len = e - start;
            if (len >= MIN_BLOCK_LEN) {
                blocks.add(start);
                blocks.add(len);
            }

            i = e;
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
     * Masks low-complexity positions in {@code b} by writing {@link #MASKED}
     * into runs whose di/trinucleotide diversity score falls below
     * {@code threshold}.
     *
     * <p>The method modifies {@code b} in-place and returns it for convenience.
     *
     * @param b         working byte array (will be modified)
     * @param threshold minimum accepted diversity count (Kmax)
     * @return the same array {@code b}, with low-complexity bases set to 5
     */
    private byte[] simpleRepeatsMasking(byte[] b, int threshold) {
        final int l = b.length;
        if (l < WINDOW + 3) {
            return b;
        }

        // Remap raw ASCII bytes to 0-4 encoding via lookup table.
        for (int i = 0; i < l; i++) {
            b[i] = Tables.dx2[b[i]];
        }
        if (threshold <= 0) {
            return b;                      // no window has a lower diversity
        }

        // k2[i] = number of distinct di+trinucleotides in the window at i. Every task
        // seeds its own first window, so the stretches do not depend on each other.
        final byte[] k2 = new byte[l - WINDOW];
        final int tasks = (k2.length + STRETCH - 1) / STRETCH;
        IntStream.range(0, tasks).parallel().forEach(t
                -> diversity(b, k2, t * STRETCH, Math.min(k2.length, (t + 1) * STRETCH)));

        // ---- Identify and mask low-diversity runs -------------------------
        for (int i = 0; i < l - WINDOW; i++) {
            if (k2[i] < threshold && b[i] < AMBIGUOUS) {
                final int x = i;
                int u = 0;
                int e = i + 1;

                while (e < l - WINDOW) {
                    if (k2[e] > threshold || b[e] == AMBIGUOUS) {
                        if (++u > WINDOW) break;
                    }
                    e++;
                }

                i = e - 1;   // advance outer loop past this candidate

                if (e - x > SSR_MIN_RUN) {
                    final int fillStart = x > 0 ? x - 1 : x;
                    // Guard against overflow at the end of the array.
                    final int fillEnd   = Math.min(e + WINDOW, l);
                    Arrays.fill(b, fillStart, fillEnd, MASKED);
                }
            }
        }

        return b;
    }

    /** Writes the number of distinct di- and trinucleotides of the windows from .. to into k2. */
    static void diversity(byte[] b, byte[] k2, int from, int to) {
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
