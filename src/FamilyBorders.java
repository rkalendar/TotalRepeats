import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.TreeSet;
import java.util.stream.IntStream;

/**
 * The second part of {@code -split}: finds composite blocks in which both elements are about equally
 * abundant, so that {@link BlockSplitter} sees no jump.
 *
 * <p>Only the longest block of a family matters much, because the family gathers around it. The other
 * members are laid on it. Where members end or begin and hardly any goes over, one element ends and
 * another begins. Near-identical long members are duplicates of the whole place, borders included, so they
 * are no evidence; but they are cut at the same border as the longest block.
 *
 * <p>A member is laid on the block by the k-mers they share: from the richest diagonal the likeness is
 * followed to both sides, also beyond the ends of the member, since a repeat block may end before its element.
 */
final class FamilyBorders {

    private static final int K = 11;
    private static final int LONGEST = 50_000;          // longer blocks are arrays and large duplications
    private static final int LONGEST_MEMBER = 20_000;
    private static final int MEMBERS = 100;             // so many of a family are looked at
    private static final int FLANK = 250;               // followed so far beyond the ends of a member
    private static final int SHORTEST = 60;             // a shorter likeness is no evidence
    private static final int NEAR = 25;                 // members end at one place if within so many bases of it
    private static final int BOTH = 2;                  // evidence: so many end and so many begin,
    private static final int ONE = 3;                   // or so many do one of them
    private static final int DUPLICATE = 400;           // length of the likeness of a duplicate, and
    private static final double SHARED = 0.28;          // its share of k-mers in common: 0.9 identity to the power of K
    private static final int DIAGONALS = 16;            // width of a band of diagonals
    private static final int ROUNDS = 4;                // parts that a member may be laid on the block in
    private static final int JOIN = 60;                 // bases of the block between two parts,
    private static final int SHIFT = 500;               // and difference of their diagonals
    private static final int FREQUENT = 20;             // places of a k-mer in the block that are looked at

    private final SeqStore store;
    private final int minPiece;

    /** @param minPiece no piece is shorter */
    FamilyBorders(SeqStore store, int minPiece) {
        this.store = store;
        this.minPiece = minPiece;
    }

    /** Where to cut, in ascending order. The rows are the unclustered blocks and the families, the longest block first. */
    long[] find(long[][] rows, boolean parallel) {
        final IntStream all = IntStream.range(1, rows.length);
        return (parallel ? all.parallel() : all).mapToObj(r -> find(rows[r])).flatMapToLong(Arrays::stream).sorted().distinct().toArray();
    }

    /** A member on the longest block: from, to; and the places of common k-mers in both. */
    private record Laid(int from, int to, int[] inBlock, int[] inCopy) {

        boolean duplicate() {
            return to - from >= DUPLICATE && inBlock.length >= SHARED * (to - from);
        }
    }

    /** The text of a member with its flanks, [start, end) of the sequence. */
    private record Copy(long start, long end, boolean minus, long block, int length) {
    }

    private long[] find(long[] z) {
        final int n = z.length / 2;
        if (n <= Math.min(2 * BOTH, ONE)) {
            return new long[0];
        }
        final int length = (int) Math.min(Integer.MAX_VALUE, Math.abs(z[1]));
        if (length < 2 * minPiece || length > LONGEST) {
            return new long[0];
        }
        final boolean minus = z[1] < 0;
        final Longest block = new Longest(text(z[0], z[0] + length, minus));
        final List<Laid> laid = new ArrayList<>();
        final List<Copy> copies = new ArrayList<>();
        final List<int[]> evidence = new ArrayList<>();
        final int step = (n - 2 + MEMBERS) / MEMBERS;
        for (int i = 1; i < n; i += step) {
            final long size = Math.abs(z[2 * i + 1]);
            if (size > LONGEST_MEMBER) {
                continue;
            }
            final Copy c = new Copy(Math.max(0, z[2 * i] - FLANK), Math.min(store.length(), z[2 * i] + size + FLANK),
                    z[2 * i + 1] < 0, z[2 * i], (int) size);
            final int from = (int) (c.minus ? c.end - c.block - size : c.block - c.start);
            final Laid a = block.lay(text(c.start, c.end, c.minus), from, from + c.length);
            if (a != null && a.to - a.from >= SHORTEST) {
                laid.add(a);
                copies.add(c);
                if (!a.duplicate()) {
                    evidence.add(new int[]{a.from, a.to});
                }
            }
        }
        final int[] borders = borders(evidence, length, minPiece);
        final List<Long> cuts = new ArrayList<>();
        for (int x : borders) {
            cuts.add(minus ? z[0] + length - x : z[0] + x);
            for (int i = 0; i < laid.size(); i++) {
                final long y = same(laid.get(i), copies.get(i), x);
                if (y >= 0) {
                    cuts.add(y);
                }
            }
        }
        return cuts.stream().mapToLong(Long::longValue).toArray();
    }

    private byte[] text(long start, long end, boolean minus) {
        final byte[] s = FamilyAligner.encode(store.substring(start, end));
        return minus ? FamilyAligner.reverseComplement(s) : s;
    }

    /** The place in the sequence that corresponds to x of the block in a member that goes over it; -1 if none. */
    private long same(Laid a, Copy c, int x) {
        if (x <= a.from + NEAR || x >= a.to - NEAR) {
            return -1;
        }
        int nearest = minPiece;
        int at = -1;
        for (int i = 0; i < a.inBlock.length; i++) {
            final int d = Math.abs(a.inBlock[i] + K / 2 - x);
            if (d < nearest) {
                nearest = d;
                at = a.inCopy[i] + x - a.inBlock[i];
            }
        }
        final long y = c.minus ? c.end - at : c.start + at;
        return (at >= 0 && y - c.block >= minPiece && c.block + c.length - y >= minPiece) ? y : -1;
    }

    /** The places at which intervals {from, to} end or begin and hardly any goes over, in ascending order. */
    static int[] borders(List<int[]> intervals, int length, int minPiece) {
        final int[] over = new int[length + 2];
        final int[] begin = new int[length + 2];        // so many begin before the place
        final int[] end = new int[length + 2];
        for (int[] a : intervals) {
            if (a[1] - a[0] > 2 * NEAR) {
                over[a[0] + NEAR]++;
                over[a[1] - NEAR + 1]--;
            }
            begin[a[0] + 1]++;
            end[a[1] + 1]++;
        }
        for (int i = 1; i < over.length; i++) {
            over[i] += over[i - 1];
            begin[i] += begin[i - 1];
            end[i] += end[i - 1];
        }
        final List<int[]> found = new ArrayList<>();    // {place, evidence}
        for (int x = minPiece; x <= length - minPiece; x++) {
            final int b = begin[x + NEAR + 1] - begin[x - NEAR];
            final int e = end[x + NEAR + 1] - end[x - NEAR];
            final boolean both = Math.min(b, e) >= BOTH && 5 * over[x] <= Math.min(b, e);
            if (both || (Math.max(b, e) >= ONE && 10 * over[x] <= Math.max(b, e))) {
                found.add(new int[]{x, (both ? 1000 : 0) + b + e - 2 * over[x]});
            }
        }
        found.sort(Comparator.comparingInt((int[] f) -> -f[1]).thenComparingInt(f -> f[0]));

        final TreeSet<Integer> cuts = new TreeSet<>(List.of(0, length));
        for (int[] f : found) {
            if (apart(cuts, f[0], minPiece)) {
                final int[] near = intervals.stream().flatMapToInt(Arrays::stream).filter(y -> Math.abs(y - f[0]) <= NEAR).sorted().toArray();
                if (apart(cuts, near[near.length / 2], minPiece)) {
                    cuts.add(near[near.length / 2]);
                }
            }
        }
        cuts.remove(0);
        cuts.remove(length);
        return cuts.stream().mapToInt(Integer::intValue).toArray();
    }

    private static boolean apart(TreeSet<Integer> cuts, int x, int least) {
        return x - cuts.floor(x) >= least && cuts.ceiling(x) - x >= least;
    }

    /** The longest block of a family with the places of its k-mers. */
    private static final class Longest {

        private final byte[] s;
        private final byte[] reversed;
        private final int[] kmer;
        private final int[] head;                       // by the hash of a k-mer: its first place + 1
        private final int[] next;

        Longest(byte[] s) {
            this.s = s;
            reversed = reversed(s);
            kmer = kmers(s);
            head = new int[2 * Integer.highestOneBit(2 * s.length)];
            next = new int[s.length];
            for (int i = kmer.length - 1; i >= 0; i--) {
                if (kmer[i] >= 0) {
                    final int h = slot(kmer[i]);
                    next[i] = head[h];
                    head[h] = i + 1;
                }
            }
        }

        private int slot(int x) {
            final int h = x * 0x9E3779B1;
            return (h ^ h >>> 15) & head.length - 1;
        }

        /** Lays the member [begin, end) of a text on the block; null if they have no k-mer in common. */
        Laid lay(byte[] text, int begin, int end) {
            final long[] hits = hits(text, begin, end);
            final boolean[] used = new boolean[hits.length];
            final int[] inBlock = new int[hits.length];
            final int[] inCopy = new int[hits.length];
            byte[] back = null;
            final List<int[]> parts = new ArrayList<>();    // {from, to, diagonal}
            int n = 0;
            for (int round = 0; round < ROUNDS; round++) {
                final int[] band = richest(hits, used);
                if (band.length == 0 || (round > 0 && band.length < 2)) {
                    break;
                }
                // the hit in the middle of the band is the anchor
                final int anchor = IntStream.of(band).mapToLong(i -> (hits[i] & 0xFFFFFFFFL) << 32 | i).sorted()
                        .mapToInt(v -> (int) v).skip(band.length / 2).findFirst().getAsInt();
                final int diagonal = (int) (hits[anchor] >>> 32);
                final int c = (int) hits[anchor];
                final int b = diagonal - text.length + c;
                if (back == null) {
                    back = reversed(text);
                }
                final int to = BlockSplitter.extend(s, b, text, c);
                final int from = s.length - BlockSplitter.extend(reversed, s.length - b - K, back, text.length - c - K);
                boolean joins = parts.isEmpty();
                for (int[] p : parts) {
                    joins |= Math.max(from - p[1], p[0] - to) <= JOIN && Math.abs(diagonal - p[2]) <= SHIFT;
                }
                for (int i : band) {
                    used[i] = true;
                    final int y = (int) hits[i];
                    final int x = (int) (hits[i] >>> 32) - text.length + y;
                    if (joins && x >= from && x + K <= to) {
                        inBlock[n] = x;
                        inCopy[n++] = y;
                    }
                }
                if (joins) {
                    parts.add(new int[]{from, to, diagonal});
                }
            }
            if (parts.isEmpty()) {
                return null;
            }
            int from = s.length;
            int to = 0;
            for (int[] p : parts) {
                from = Math.min(from, p[0]);
                to = Math.max(to, p[1]);
            }
            return new Laid(from, to, Arrays.copyOf(inBlock, n), Arrays.copyOf(inCopy, n));
        }

        /** The common k-mers in ascending order, each as diagonal (place in the block - place in the text + its length) and place in the text. */
        private long[] hits(byte[] text, int begin, int end) {
            final int[] x = kmers(text);
            long[] hits = new long[64];
            int n = 0;
            for (int j = begin; j + K <= end; j++) {
                int left = FREQUENT;
                for (int i = (x[j] < 0) ? 0 : head[slot(x[j])]; i > 0 && left > 0; i = next[i - 1]) {
                    if (kmer[i - 1] == x[j]) {
                        if (n == hits.length) {
                            hits = Arrays.copyOf(hits, 2 * n);
                        }
                        hits[n++] = (long) (i - 1 - j + text.length) << 32 | j;
                        left--;
                    }
                }
            }
            hits = Arrays.copyOf(hits, n);
            Arrays.sort(hits);
            return hits;
        }

        /** The unused hits in the band of diagonals that has most of them. */
        private static int[] richest(long[] hits, boolean[] used) {
            int first = 0;
            int most = 0;
            int count = 0;
            for (int i = 0, e = 0; i < hits.length; i++) {
                if (used[i]) {
                    continue;
                }
                for (; e < hits.length && (hits[e] >>> 32) - (hits[i] >>> 32) <= DIAGONALS; e++) {
                    count += used[e] ? 0 : 1;
                }
                if (count > most) {
                    most = count;
                    first = i;
                }
                count--;
            }
            final int[] band = new int[most];
            for (int i = first, n = 0; n < most; i++) {
                if (!used[i]) {
                    band[n++] = i;
                }
            }
            return band;
        }

        private static byte[] reversed(byte[] s) {
            final byte[] r = new byte[s.length];
            for (int i = 0; i < r.length; i++) {
                r[i] = s[s.length - 1 - i];
            }
            return r;
        }

        /** The k-mers by their first base; -1 where a base is unknown. */
        private static int[] kmers(byte[] s) {
            final int[] x = new int[Math.max(0, s.length - K + 1)];
            int code = 0;
            int known = 0;
            for (int i = 0; i < s.length; i++) {
                if (s[i] > 3) {
                    known = 0;
                } else {
                    code = (code << 2 | s[i]) & (1 << 2 * K) - 1;
                    known++;
                }
                if (i >= K - 1) {
                    x[i - K + 1] = (known >= K) ? code : -1;
                }
            }
            return x;
        }
    }
}
