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
            if (isLower) {
                repeatslen++;
            }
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

    private static void addRun(List<int[]> runs, int start, int end, int gap) {
        int[] last = runs.isEmpty() ? null : runs.get(runs.size() - 1);
        if (last != null && start - last[1] - 1 <= gap) {
            last[1] = end;
        } else {
            runs.add(new int[]{start, end});
        }
    }

    public int[] ReadUpperMask(String seq, int gap, int minLenSeq) {
        byte[] b = seq.getBytes(StandardCharsets.US_ASCII);
        int n = b.length;

        List<Integer> runs = new ArrayList<>();
        int seqIdx = -1;          // increases only when we see letters
        boolean inUpper = false;
        int runStart = -1;

        for (int i = 0; i < n; i++) {
            byte c = b[i];
            boolean isUpper = (c >= 65 && c <= 90);   // A–Z
            boolean isLower = (c >= 97 && c <= 122);  // a–z

            if (isUpper || isLower) {
                seqIdx++;
                if (isUpper) { // now uppercase = repeats           
                    if (!inUpper) {
                        inUpper = true;
                        runStart = seqIdx;
                    }

                } else { // lowercase
                    if (inUpper) {
                        if (runs.size() > 1) {
                            int e = runs.get(runs.size() - 1);
                            if (e + gap > seqIdx - 1) {
                                runs.set(runs.size() - 1, seqIdx - 1);
                            } else {
                                runs.add(runStart);
                                runs.add(seqIdx - 1);
                            }
                        } else {
                            runs.add(runStart);
                            runs.add(seqIdx - 1);
                        }
                        inUpper = false;
                    }
                }
            }
        }
        if (inUpper) { // tail run
            runs.add(runStart);
            runs.add(seqIdx);
        }

        if (runs.isEmpty()) {
            return new int[0];
        }

        // Merge runs if the gap (number of lowercase letters between them) is <= gap
        List<Integer> merged = new ArrayList<>(runs.size());
        int curS = runs.get(0);
        int curE = runs.get(1);
        for (int p = 2; p < runs.size(); p += 2) {
            int s = runs.get(p);
            int e = runs.get(p + 1);
            if (curE + gap > s) {
                curE = e;
            } else {
                merged.add(curS);
                merged.add(curE);
                curS = s;
                curE = e;
            }
        }
        merged.add(curS);
        merged.add(curE);

        // Filter by min length and emit result
        int[] out = new int[merged.size()];
        int w = 0;
        for (int p = 0; p < merged.size(); p += 2) {
            int s = merged.get(p);
            int e = merged.get(p + 1);
            int len = 1 + e - s;
            if (len >= minLenSeq) {
                out[w++] = s;
                out[w++] = len;
            }
        }
        return Arrays.copyOf(out, w);
    }

}
