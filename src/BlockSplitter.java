import java.lang.invoke.MethodHandles;
import java.lang.invoke.VarHandle;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;
import java.util.function.IntPredicate;
import java.util.stream.IntStream;
import java.util.stream.LongStream;

/**
 * The {@code -split} step: cuts repeat blocks that hold two different elements side by side.
 *
 * <p>A family gathers around its longest block. When that block is an Alu next to an L1, copies of
 * both come into one family. Two elements rarely have the same number of copies, though, so the
 * abundance of the k-mers changes abruptly where one ends and the other begins. Every block is cut
 * where the abundance of the k-mers in the {@value #WINDOW} bases to the left and to the right
 * differs at least {@code 2^}{@value #JUMP} times. The abundance of a window is the level that a tenth
 * of its k-mers reach: most k-mers of an old copy bear mutations and are rare, however many copies
 * there are.
 *
 * <p>The abundance also changes within an old copy, where the mutations happen to lie close together.
 * Therefore some other copies of the abundant side are followed over the cut. Where they stop to be
 * like the block is the exact border, and the cut is moved there. If they go on, the cut is doubtful.
 *
 * <p>The pieces are clustered like blocks. Those of one block that come into the same family are
 * joined again, and so are those on both sides of a doubtful cut. Doubtful cuts are not dropped
 * before the clustering: a few of them are borders after all, and one long composite block is enough
 * to gather a family of its own around it.
 *
 * <p>Two elements of similar abundance show no jump. {@link FamilyBorders} finds such borders in the
 * families, after which the pieces are cut and clustered again.
 */
final class BlockSplitter {

    static final int WINDOW = 100;
    private static final int JUMP = 4;                  // binary logarithm of the ratio
    private static final int STEPS = 8;                 // levels of abundance for one doubling
    private static final int LEVELS = 32 * STEPS;
    private static final int FAR = 3 * STEPS;           // one k-mer counts no more than this when a cut is placed
    private static final int INTACT = 5;                // and an abundant one as much as so many rare ones

    static final int PASSES = 2;                        // cuts by the families; new families can show new borders

    private static final int ANCHORS = 4;               // k-mers whose copies are followed over a cut
    private static final int COPIES = 4;                // copies of each
    private static final int ENOUGH = 4;                // fewer copies tell nothing
    private static final int REACH = 150;               // how far beyond the cut they are followed
    private static final int PAST = 40;                 // copies that go on so far do not end at the cut
    private static final int SPREAD = 60;               // half of the copies end within so many bases at a border
    private static final int BAND = 12;                 // widest shift between a copy and the block
    private static final int DROP = 20;                 // the comparison ends when the score is so much below the best

    private static final VarHandle INTS = MethodHandles.arrayElementVarHandle(int[].class);

    private final SeqStore store;
    private final int minPiece;
    private final boolean parallel;

    private int k;
    private int[] count;
    private long[] cuts = new long[0];                  // where a piece begins that is not the first of its block
    private long[] doubtful = new long[0];              // those of the cuts at which the copies do not end
    private Map<Long, long[]> seen = Map.of();          // the families looked at last, by the start of the longest block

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
        follow(blocks, at);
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
     * Cuts the pieces once more, where the members of the families, clustered from them, show further
     * borders. The result is in ascending order. Families that were looked at before and are still the
     * same have no new border.
     */
    long[] cut(long[] pieces, long[][] rows) {
        final int n = pieces.length / 2;
        final long[][] blocks = new long[n][];
        Arrays.setAll(blocks, i -> new long[]{pieces[2 * i], pieces[2 * i + 1]});
        Arrays.sort(blocks, Comparator.comparingLong(b -> b[0]));
        final long[] places = new FamilyBorders(store, minPiece).find(unseen(rows), parallel);
        final long[] more = new long[places.length];
        final long[] finer = new long[pieces.length + 2 * places.length];
        int p = 0;
        int m = 0;
        int x = 0;
        for (long[] b : blocks) {
            long start = b[0];
            final long end = b[0] + b[1];
            for (; x < places.length && places[x] < end; x++) {
                if (places[x] - start >= minPiece && end - places[x] >= minPiece) {
                    finer[p++] = start;
                    finer[p++] = places[x] - start;
                    start = places[x];
                    more[m++] = start;
                }
            }
            finer[p++] = start;
            finer[p++] = end - start;
        }
        cuts = LongStream.concat(Arrays.stream(cuts), Arrays.stream(more, 0, m)).sorted().toArray();
        return Arrays.copyOf(finer, p);
    }

    /** The rows with an empty one in place of each family that was the same the last time. */
    private long[][] unseen(long[][] rows) {
        final Map<Long, long[]> now = new HashMap<>();
        final long[][] unseen = rows.clone();
        for (int r = 1; r < rows.length; r++) {
            if (rows[r].length > 0) {
                now.put(rows[r][0], rows[r]);
                if (Arrays.equals(rows[r], seen.get(rows[r][0]))) {
                    unseen[r] = new long[0];
                }
            }
        }
        seen = now;
        return unseen;
    }

    /**
     * Joins neighbouring pieces of a block that are in the same row and on the same strand; the
     * strand means nothing in the first row, that of the unclustered blocks. The pieces at a doubtful
     * cut come into one row first. The longest block of a row comes first, and the strands are
     * relative to it. A family that keeps only one block becomes an unclustered block, unless it is named.
     */
    long[][] join(long[][] rows, IntPredicate named) {
        final long[][] mended = (doubtful.length == 0) ? rows.clone() : mend(rows);
        final long[][] joined = new long[rows.length][];
        final List<long[]> single = new ArrayList<>();
        for (int r = 1; r < rows.length; r++) {
            joined[r] = join(mended[r], false);
            if (joined[r].length == 2 && rows[r].length > 2 && !named.test(r)) {
                single.add(new long[]{joined[r][0], Math.abs(joined[r][1])});
                joined[r] = new long[0];
            }
        }
        if (rows.length > 0) {
            if (!single.isEmpty()) {
                final long[] first = Arrays.copyOf(mended[0], mended[0].length + 2 * single.size());
                int n = mended[0].length;
                for (long[] b : single) {
                    first[n++] = b[0];
                    first[n++] = b[1];
                }
                mended[0] = first;
            }
            joined[0] = join(mended[0], true);
        }
        return joined;
    }

    /** The pieces at doubtful cuts are given to the largest of their families, if that has a longer block. */
    private long[][] mend(long[][] rows) {
        final List<long[]> all = new ArrayList<>();     // {start, signed length, row}
        final long[] longest = new long[rows.length];
        for (int r = 0; r < rows.length; r++) {
            for (int j = 0; j < rows[r].length; j += 2) {
                all.add(new long[]{rows[r][j], rows[r][j + 1], r});
                longest[r] = Math.max(longest[r], Math.abs(rows[r][j + 1]));
            }
        }
        all.sort(Comparator.comparingLong(b -> b[0]));
        for (int i = 0; i < all.size(); ) {
            int j = i + 1;
            while (j < all.size() && all.get(j - 1)[0] + Math.abs(all.get(j - 1)[1]) == all.get(j)[0]
                    && Arrays.binarySearch(doubtful, all.get(j)[0]) >= 0) {
                j++;
            }
            if (j > i + 1) {
                mend(all.subList(i, j), rows, longest);
            }
            i = j;
        }

        final int[] size = new int[rows.length];
        for (long[] b : all) {
            size[(int) b[2]] += 2;
        }
        final long[][] mended = new long[rows.length][];
        Arrays.setAll(mended, r -> new long[size[r]]);
        Arrays.fill(size, 0);
        for (long[] b : all) {
            final int r = (int) b[2];
            mended[r][size[r]++] = b[0];
            mended[r][size[r]++] = b[1];
        }
        return mended;
    }

    private static void mend(List<long[]> pieces, long[][] rows, long[] longest) {
        long length = 0;
        long[] to = null;
        for (long[] b : pieces) {
            length += Math.abs(b[1]);
            if (b[2] == 0) {
                continue;
            }
            final int more = (to == null) ? 1 : Integer.compare(rows[(int) b[2]].length, rows[(int) to[2]].length);
            if (more > 0 || (more == 0 && Math.abs(b[1]) > Math.abs(to[1]))) {
                to = b;
            }
        }
        if (to == null || length > longest[(int) to[2]]) {
            return;                                     // a block in doubt must not become the longest one, which stands for the family
        }
        final boolean minus = to[1] < 0;
        for (long[] b : pieces) {
            b[1] = minus ? -Math.abs(b[1]) : Math.abs(b[1]);
            b[2] = to[2];
        }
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
        final IntStream all = IntStream.range(0, blocks.length / 2);
        (parallel ? all.parallel() : all).forEach(i -> {
            for (int x : kmers(codes(blocks, i))) {
                if (x >= 0) {
                    INTS.getAndAdd(count, x, 1);
                }
            }
        });
    }

    /** The binary logarithm of the abundance of a k-mer in steps; -1 for none. */
    private int level(int x) {
        return (x < 0) ? -1 : (int) Math.round(STEPS * Math.log(count[x]) / Math.log(2));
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
            level[i] = level(level[i]);
        }

        // The high level of the window that begins at each place; -1 where too few k-mers are known.
        final int width = WINDOW - k + 1;
        final Window window = new Window();
        final int[] high = new int[length - WINDOW + 1];
        for (int i = 0; i < width - 1; i++) {
            window.add(level[i]);
        }
        for (int x = 0; x < high.length; x++) {
            window.add(level[x + width - 1]);
            high[x] = (2 * window.size >= width) ? window.high() : -1;
            window.remove(level[x]);
        }
        // {place, difference}: the k-mers to the left lie in the window before the place, those to the right behind it
        final List<int[]> jumps = new ArrayList<>();
        for (int x = minPiece; x <= length - minPiece; x++) {
            final int a = high[x - WINDOW];
            final int b = high[x];
            if (a >= 0 && b >= 0 && Math.abs(a - b) >= JUMP * STEPS) {
                jumps.add(new int[]{x, Math.abs(a - b)});
            }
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

    // ── Other copies at the cuts ────────────────────────────────────────────────

    /** A cut: number j of block i. The anchors are abundant k-mers next to it, on the abundant side. */
    private record Cut(int i, int j, boolean left, int[] anchors, int[] kmers) {
    }

    /** Moves the cuts to where other copies of the abundant side end, and finds those at which they do not end. */
    private void follow(long[] blocks, int[][] at) {
        final IntStream all = IntStream.range(0, at.length).filter(i -> at[i].length > 0);
        final List<Cut> list = (parallel ? all.parallel() : all).boxed().flatMap(i -> {
            final byte[] s = codes(blocks, i);
            final int[] x = kmers(s);
            return IntStream.range(0, at[i].length).mapToObj(j -> anchors(i, j, s, x, at[i][j]));
        }).toList();
        final Copies copies = new Copies(blocks, list);

        final int[][] moved = new int[at.length][];
        Arrays.setAll(moved, i -> at[i].clone());
        final boolean[] on = new boolean[list.size()];
        final IntStream each = IntStream.range(0, list.size());
        (parallel ? each.parallel() : each).forEach(c -> {
            final Cut cut = list.get(c);
            final int[] ends = ends(blocks, cut, at[cut.i][cut.j], copies);
            if (ends.length < ENOUGH) {
                return;
            }
            final int beyond = ends[(ends.length - 1) / 2];
            final int x = at[cut.i][cut.j] + (cut.left ? beyond : -beyond);
            final int before = (cut.j == 0) ? 0 : at[cut.i][cut.j - 1];
            final int next = (cut.j + 1 < at[cut.i].length) ? at[cut.i][cut.j + 1] : (int) blocks[2 * cut.i + 1];
            if (ends[3 * ends.length / 4] - ends[ends.length / 4] <= SPREAD && x - before >= minPiece && next - x >= minPiece) {
                moved[cut.i][cut.j] = x;
            } else {
                on[c] = beyond >= PAST;
            }
        });

        for (int i = 0; i < at.length; i++) {
            boolean apart = true;
            for (int j = 1; j < moved[i].length; j++) {
                apart &= moved[i][j] - moved[i][j - 1] >= minPiece;
            }
            at[i] = apart ? moved[i] : at[i];
        }
        doubtful = IntStream.range(0, on.length).filter(c -> on[c])
                .mapToLong(c -> blocks[2 * list.get(c).i] + at[list.get(c).i][list.get(c).j]).sorted().toArray();
    }

    /** The anchors of a cut at x: abundant k-mers of varied sequence, those nearest to the cut first. */
    private Cut anchors(int i, int j, byte[] s, int[] kmer, int x) {
        final Window before = new Window();
        final Window behind = new Window();
        for (int y = 0; y <= WINDOW - k; y++) {
            before.add(level(kmer[x - WINDOW + y]));
            behind.add(level(kmer[x + y]));
        }
        final boolean left = before.high() > behind.high();
        final int middle = (before.high() + behind.high()) / 2;
        final int[] found = new int[ANCHORS];
        int n = 0;
        int d = 0;
        while (d <= WINDOW - k && n < ANCHORS) {
            final int y = left ? x - k - d : x + d;
            if (level(kmer[y]) >= middle && varied(s, y)) {
                found[n++] = y;
                d += 8;
            } else {
                d++;
            }
        }
        final int[] at = Arrays.copyOf(found, n);
        return new Cut(i, j, left, at, Arrays.stream(at).map(y -> kmer[y]).toArray());
    }

    /** Whether the k-mer at y is not of a poly(A) or another simple sequence. */
    private boolean varied(byte[] s, int y) {
        long triplets = 0;
        for (int i = y; i <= y + k - 3; i++) {
            triplets |= 1L << (s[i] << 4 | s[i + 1] << 2 | s[i + 2]);
        }
        return Long.bitCount(triplets) >= 7;
    }

    /** Where in the blocks the anchors occur: up to COPIES places of each, spread over all of them. */
    private final class Copies {

        private static final int PORTION = 1 << 14;     // blocks read at a time

        private final int[] kmer;                       // ascending
        private final long[][] place;

        Copies(long[] blocks, List<Cut> cuts) {
            kmer = cuts.stream().flatMapToInt(c -> Arrays.stream(c.kmers)).sorted().distinct().toArray();
            place = new long[kmer.length][];
            final BitSet wanted = new BitSet(count.length);
            for (int j = 0; j < kmer.length; j++) {
                wanted.set(kmer[j]);
                place[j] = new long[Math.min(COPIES, count[kmer[j]])];
            }
            final int[] met = new int[kmer.length];
            final int[] taken = new int[kmer.length];
            final int n = (kmer.length == 0) ? 0 : blocks.length / 2;
            for (int from = 0; from < n; from += PORTION) {
                final IntStream some = IntStream.range(from, Math.min(n, from + PORTION));
                final int[][] found = (parallel ? some.parallel() : some).mapToObj(i -> find(kmers(codes(blocks, i)), wanted)).toArray(int[][]::new);
                for (int i = 0; i < found.length; i++) {
                    for (int f = 0; f < found[i].length; f += 2) {
                        final int j = found[i][f + 1];
                        if (taken[j] < place[j].length && met[j]++ == (long) taken[j] * count[kmer[j]] / place[j].length) {
                            place[j][taken[j]++] = blocks[2 * (from + i)] + found[i][f];
                        }
                    }
                }
            }
        }

        /** The wanted k-mers of a block: place, number, place ... */
        private int[] find(int[] x, BitSet wanted) {
            int[] found = new int[16];
            int n = 0;
            for (int y = 0; y < x.length; y++) {
                if (x[y] >= 0 && wanted.get(x[y])) {
                    if (n == found.length) {
                        found = Arrays.copyOf(found, 2 * n);
                    }
                    found[n++] = y;
                    found[n++] = Arrays.binarySearch(kmer, x[y]);
                }
            }
            return Arrays.copyOf(found, n);
        }

        long[] of(int x) {
            return place[Arrays.binarySearch(kmer, x)];
        }
    }

    /** How far beyond the cut at x other copies are like the block, in ascending order; less than 0 if they end before it. */
    private int[] ends(long[] blocks, Cut cut, int x, Copies copies) {
        // the bases around the cut, the abundant side first
        final long start = blocks[2 * cut.i];
        final int length = (int) blocks[2 * cut.i + 1];
        final int first = Math.max(0, x - (cut.left ? WINDOW : REACH));
        final int last = Math.min(length, x + (cut.left ? REACH : WINDOW));
        final byte[] s = FamilyAligner.encode(store.substring(start + first, start + last));
        final byte[] q = cut.left ? s : FamilyAligner.reverseComplement(s);
        final int border = cut.left ? x - first : last - x;
        final int[] end = new int[ANCHORS * COPIES];
        int n = 0;
        for (int a = 0; a < cut.anchors.length; a++) {
            final int y = cut.anchors[a];
            final int from = cut.left ? y - first : last - y - k;
            final int size = q.length - from + BAND;
            for (long z : copies.of(cut.kmers[a])) {
                if (z == start + y) {
                    continue;                           // the block itself
                }
                final boolean plus = Arrays.equals(FamilyAligner.encode(store.substring(z, z + k)), 0, k, q, from, from + k);
                final byte[] copy = FamilyAligner.encode(plus
                        ? store.substring(z, Math.min(store.length(), z + size))
                        : store.substring(Math.max(0, z + k - size), z + k));
                end[n++] = extend(q, from, plus ? copy : FamilyAligner.reverseComplement(copy), 0) - border;
            }
        }
        final int[] ends = Arrays.copyOf(end, n);
        Arrays.sort(ends);
        return ends;
    }

    /** Where the likeness of q from "from" on and of a copy from "at" on ends: match 1, mismatch -1, gap -2 per base. */
    static int extend(byte[] q, int from, byte[] copy, int at) {
        final int none = -1_000_000;
        int[] last = new int[2 * BAND + 3];             // by the shift of the copy, with a margin at both sides
        int[] now = new int[last.length];
        Arrays.fill(last, none);
        Arrays.fill(now, none);
        for (int d = 0; d <= BAND; d++) {
            last[BAND + 1 + d] = -2 * d;
        }
        int best = 0;
        int end = from;
        for (int i = from; i < q.length; i++) {
            final int base = (q[i] < 4) ? q[i] : -1;
            final int shift = at + i - from - BAND - 1;
            final int low = Math.max(1, -shift);
            final int high = Math.min(2 * BAND + 1, copy.length - 1 - shift);
            for (int d = 1; d <= 2 * BAND + 1; d++) {
                now[d] = last[d + 1] - 2;
            }
            for (int d = low; d <= high; d++) {
                now[d] = Math.max(now[d], last[d] + ((copy[d + shift] == base) ? 1 : -1));
            }
            int top = none;
            for (int d = 1; d <= 2 * BAND + 1; d++) {
                now[d] = Math.max(now[d], now[d - 1] - 2);
                top = Math.max(top, now[d]);
            }
            final int[] t = last;
            last = now;
            now = t;
            if (top > best) {
                best = top;
                end = i + 1;
            } else if (top < best - DROP) {
                break;
            }
        }
        return end;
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
