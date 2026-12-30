import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.TreeSet;
import java.util.stream.IntStream;

/**
 * The {@code -split} step: cuts repeat blocks that hold two different elements side by side.
 *
 * <p>A family gathers around its longest block. When that block is an Alu next to an L1, copies of
 * both come into one family. Two elements rarely have the same number of copies, though, so the
 * abundance of the k-mers changes abruptly where one ends and the other begins. Every block is cut
 * where the abundance of the k-mers in the {@value #WINDOW} bases to the left and to the right
 * differs at least {@code 2^}{@value #JUMP} times. The abundance of a window is the level that a tenth
 * of its k-mers reach: most k-mers of an old copy bear mutations and are rare, however many copies
 * there are. The pieces are clustered like blocks, and those of one block that come into the same
 * family are joined again.
 */
final class BlockSplitter {

    static final int WINDOW = 100;
    private static final int JUMP = 4;                  // binary logarithm of the ratio
    private static final int STEPS = 8;                 // levels of abundance for one doubling
    private static final int LEVELS = 32 * STEPS;
    private static final int FAR = 3 * STEPS;           // one k-mer counts no more than this when a cut is placed
    private static final int INTACT = 5;                // and an abundant one as much as so many rare ones

    private final SeqStore store;
    private final int minPiece;
    private final boolean parallel;

    private int k;
    private int[] count;
    private long[] cuts = new long[0];                  // where a piece begins that is not the first of its block

    /** @param minBlock shortest repeat block; no piece is shorter */
    BlockSplitter(SeqStore store, int minBlock, boolean parallel) {
        this.store = store;
        this.minPiece = Math.max(WINDOW, minBlock);
        this.parallel = parallel;
    }

    /** The blocks (start, length, start ...) with those cut that hold different elements. */
    long[] cut(long[] blocks) {
        final int n = blocks.length / 2;
        count(blocks);
        final int[][] at = new int[n][];
        final IntStream all = IntStream.range(0, n);
        (parallel ? all.parallel() : all).forEach(i -> at[i] = places(codes(blocks, i)));
        count = null;

        int more = 0;
        for (int[] a : at) {
            more += a.length;
        }
        cuts = new long[more];
        final long[] pieces = new long[blocks.length + 2 * more];
        int p = 0;
        int c = 0;
        for (int i = 0; i < n; i++) {
            long start = blocks[2 * i];
            for (int x : at[i]) {
                final long next = blocks[2 * i] + x;
                pieces[p++] = start;
                pieces[p++] = next - start;
                cuts[c++] = next;
                start = next;
            }
            pieces[p++] = start;
            pieces[p++] = blocks[2 * i] + blocks[2 * i + 1] - start;
        }
        Arrays.sort(cuts);
        return pieces;
    }

    /**
     * Joins neighbouring pieces of a block that are in the same row and on the same strand; the
     * strand means nothing in the first row, that of the unclustered blocks. The longest block of a
     * row comes first, and the strands are relative to it.
     */
    long[][] join(long[][] rows) {
        final long[][] joined = new long[rows.length][];
        for (int r = 0; r < rows.length; r++) {
            joined[r] = join(rows[r], r == 0);
        }
        return joined;
    }

    private long[] join(long[] z, boolean unclustered) {
        final List<long[]> blocks = new ArrayList<>();
        for (int j = 0; j < z.length; j += 2) {
            blocks.add(new long[]{z[j], z[j + 1]});
        }
        blocks.sort(Comparator.comparingLong(b -> b[0]));
        final List<long[]> whole = new ArrayList<>();
        long[] last = null;
        for (long[] b : blocks) {
            if (last != null && last[0] + Math.abs(last[1]) == b[0] && (unclustered || (last[1] < 0) == (b[1] < 0))
                    && Arrays.binarySearch(cuts, b[0]) >= 0) {
                last[1] += (last[1] < 0) ? -Math.abs(b[1]) : Math.abs(b[1]);
            } else {
                last = b;
                whole.add(b);
            }
        }
        whole.sort(Comparator.comparingLong((long[] b) -> -Math.abs(b[1])).thenComparingLong(b -> b[0]));
        final boolean flip = !whole.isEmpty() && whole.get(0)[1] < 0;
        final long[] out = new long[2 * whole.size()];
        for (int i = 0; i < whole.size(); i++) {
            out[2 * i] = whole.get(i)[0];
            out[2 * i + 1] = flip ? -whole.get(i)[1] : whole.get(i)[1];
        }
        return out;
    }

    // ── Abundance ───────────────────────────────────────────────────────────────

    private byte[] codes(long[] blocks, int i) {
        return FamilyAligner.encode(store.substring(blocks[2 * i], blocks[2 * i] + blocks[2 * i + 1]));
    }

    private void count(long[] blocks) {
        long bases = 0;
        for (int i = 1; i < blocks.length; i += 2) {
            bases += blocks[i];
        }
        k = (bases <= 1L << 25) ? 12 : (bases <= 1L << 27) ? 13 : 14;
        count = new int[1 << 2 * k];
        for (int i = 0; i < blocks.length / 2; i++) {
            for (int x : kmers(codes(blocks, i))) {
                if (x >= 0) {
                    count[x]++;
                }
            }
        }
    }

    /** The k-mers of a text by their first base, each the lesser of its two strands; -1 where a base is unknown. */
    private int[] kmers(byte[] s) {
        final int[] x = new int[Math.max(0, s.length - k + 1)];
        final int mask = (1 << 2 * k) - 1;
        int forward = 0;
        int reverse = 0;
        int known = 0;
        for (int i = 0; i < s.length; i++) {
            if (s[i] > 3) {
                known = 0;
            } else {
                forward = (forward << 2 | s[i]) & mask;
                reverse = reverse >>> 2 | (3 - s[i]) << 2 * (k - 1);
                known++;
            }
            if (i >= k - 1) {
                x[i - k + 1] = (known >= k) ? Math.min(forward, reverse) : -1;
            }
        }
        return x;
    }

    // ── Places of the cuts ──────────────────────────────────────────────────────

    /** Where to cut a block, in ascending order. */
    private int[] places(byte[] block) {
        final int length = block.length;
        if (length < 2 * minPiece) {
            return new int[0];
        }
        final int[] level = kmers(block);
        for (int i = 0; i < level.length; i++) {
            level[i] = (level[i] < 0) ? -1 : (int) Math.round(STEPS * Math.log(count[level[i]]) / Math.log(2));
        }

        // {place, difference}: the k-mers to the left lie in the window before the place, those to the right behind it
        final List<int[]> jumps = new ArrayList<>();
        final int width = WINDOW - k + 1;
        final Window left = new Window();
        final Window right = new Window();
        for (int i = 0; i < width; i++) {
            left.add(level[i]);
            right.add(level[WINDOW + i]);
        }
        for (int x = WINDOW; ; x++) {
            if (x >= minPiece && x <= length - minPiece && 2 * left.size >= width && 2 * right.size >= width) {
                final int d = Math.abs(left.high() - right.high());
                if (d >= JUMP * STEPS) {
                    jumps.add(new int[]{x, d});
                }
            }
            if (x + WINDOW >= length) {
                break;
            }
            left.remove(level[x - WINDOW]);
            left.add(level[x - WINDOW + width]);
            right.remove(level[x]);
            right.add(level[x + width]);
        }
        jumps.sort(Comparator.comparingInt((int[] j) -> -j[1]).thenComparingInt(j -> j[0]));

        final TreeSet<Integer> ends = new TreeSet<>(List.of(0, length));
        for (int[] j : jumps) {
            if (j[0] - ends.floor(j[0]) < minPiece / 2 || ends.ceiling(j[0]) - j[0] < minPiece / 2) {
                continue;                               // the shoulder of a jump that is cut already
            }
            final int x = place(level, j[0], length);
            if (x - ends.floor(x) >= minPiece && ends.ceiling(x) - x >= minPiece) {
                ends.add(x);
            }
        }
        ends.remove(0);
        ends.remove(length);
        return ends.stream().mapToInt(Integer::intValue).toArray();
    }

    /**
     * The exact place of the jump seen at x. The k-mers of the more abundant side end or begin there;
     * it is where the k-mers before it are mostly on one side of the mean level and those behind it on the other.
     */
    private int place(int[] level, int x, int length) {
        final Window before = new Window();
        final Window behind = new Window();
        for (int i = 0; i <= WINDOW - k; i++) {
            before.add(level[x - WINDOW + i]);
            behind.add(level[x + i]);
        }
        final int a = before.high();
        final int b = behind.high();
        final int middle = (a + b) / 2;
        final int from = Math.max(minPiece, x - WINDOW);
        final int to = Math.min(length - minPiece, x + WINDOW);
        long sum = 0;
        long best = Long.MIN_VALUE;
        int at = x;
        for (int i = Math.max(0, from - k); i < Math.min(level.length, to); i++) {
            if (level[i] >= 0) {
                final int d = Math.clamp(level[i] - middle, -FAR, FAR);
                final int e = (d > 0) ? INTACT * d : d;
                sum += (a > b) ? e : -e;
            }
            if (sum > best || (a < b && sum == best)) {
                best = sum;
                at = (a > b) ? i + k : i + 1;
            }
        }
        return Math.clamp(at, from, to);
    }

    /** A sliding window of levels, and the one that a tenth of them reach. */
    private static final class Window {

        private final int[] n = new int[LEVELS];
        private int size;
        private int high;
        private int below;                              // levels less than 'high'

        void add(int level) {
            if (level >= 0) {
                n[level]++;
                size++;
                below += (level < high) ? 1 : 0;
            }
        }

        void remove(int level) {
            if (level >= 0) {
                n[level]--;
                size--;
                below -= (level < high) ? 1 : 0;
            }
        }

        /** The level that nine tenths of the others do not exceed; the window must not be empty. */
        int high() {
            final int rank = 9 * size / 10;
            while (below > rank) {
                below -= n[--high];
            }
            while (below + n[high] <= rank) {
                below += n[high++];
            }
            return high;
        }
    }
}
