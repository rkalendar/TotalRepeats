import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

public class MaskResult {

    private int gapslen;
    private int repeatslen;

    public MaskResult() {
    }

    public int getGaps() {
        return gapslen;
    }

    /** The length of the blocks read, without the STRs beside them: what the maskers call the repeat length. */
    public int getRepeatsLen() {
        return repeatslen;
    }

    /**
     * The repeat blocks of a soft-masked sequence as [start, length, ...]. STR positions
     * ({@code ssrmsk != 0}) belong to no block, and runs separated by at most {@code gap}
     * bases are merged: the rules of {@link MaskingSequence}, so that a mask written by a
     * run is read back as the blocks of that run.
     */
    public int[] ReadMask(String seq, int gap, int minLenSeq, byte[] ssrmsk) {
        byte[] b = seq.getBytes(StandardCharsets.US_ASCII);
        List<int[]> runs = new ArrayList<>();   // {first, last}, already merged
        int seqIdx = -1;                        // increases only when we see letters
        int runStart = -1;                      // -1 = outside a repeat

        for (byte c : b) {
            boolean isUpper = (c >= 'A' && c <= 'Z');
            boolean isLower = (c >= 'a' && c <= 'z');
            if (!isUpper && !isLower) {
                continue;
            }
            if (c == 'N' || c == 'n') {
                gapslen++;
            }
            seqIdx++;
            if (isLower && ssrmsk[seqIdx] == 0) {
                if (runStart < 0) {
                    runStart = seqIdx;
                }
            } else if (runStart >= 0) {
                addRun(runs, runStart, seqIdx - 1, gap);
                runStart = -1;
            }
        }
        if (runStart >= 0) {
            addRun(runs, runStart, seqIdx, gap);
        }

        int[] out = blocks(runs, minLenSeq);
        for (int j = 1; j < out.length; j += 2) {
            repeatslen += out[j];
        }
        return out;
    }

    private static void addRun(List<int[]> runs, int start, int end, int gap) {
        int[] last = runs.isEmpty() ? null : runs.get(runs.size() - 1);
        if (last != null && start - last[1] - 1 <= gap) {
            last[1] = end;
        } else {
            runs.add(new int[]{start, end});
        }
    }

    /**
     * The unmasked (upper-case) stretches of a soft-masked sequence as [start, length, ...].
     * Gaps (N) are unknown sequence and end a stretch like masked bases do; stretches
     * separated by at most {@code gap} bases of either kind are merged.
     */
    public int[] ReadUpperMask(String seq, int gap, int minLenSeq) {
        List<int[]> runs = new ArrayList<>();   // {first, last}, already merged
        int seqIdx = -1;                        // increases only when we see letters
        int runStart = -1;                      // -1 = outside a stretch

        for (byte c : seq.getBytes(StandardCharsets.US_ASCII)) {
            boolean isUpper = (c >= 'A' && c <= 'Z');
            if (!isUpper && !(c >= 'a' && c <= 'z')) {
                continue;
            }
            seqIdx++;
            if (isUpper && c != 'N') {
                if (runStart < 0) {
                    runStart = seqIdx;
                }
            } else if (runStart >= 0) {
                addRun(runs, runStart, seqIdx - 1, gap);
                runStart = -1;
            }
        }
        if (runStart >= 0) {
            addRun(runs, runStart, seqIdx, gap);
        }
        return blocks(runs, minLenSeq);
    }

    /** The runs of at least {@code minLenSeq} bases as [start, length, ...]. */
    private static int[] blocks(List<int[]> runs, int minLenSeq) {
        int[] out = new int[runs.size() * 2];
        int w = 0;
        for (int[] run : runs) {
            int len = run[1] - run[0] + 1;
            if (len >= minLenSeq) {
                out[w++] = run[0];
                out[w++] = len;
            }
        }
        return Arrays.copyOf(out, w);
    }
}
