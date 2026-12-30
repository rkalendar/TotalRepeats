import java.util.Arrays;

/**
 * The {@code -amask} masker: seed-and-extend pairwise comparison instead of k-mer
 * coverage. Every k-mer that occurs more than once, on either strand, is a seed. A pair of
 * its occurrences is extended without gaps in both directions, and when the matching
 * stretch is longer than the minimum block length it is masked on both copies. Diverged
 * copies, which share only scattered k-mers, are therefore masked in full, where
 * {@link MaskingSequence} sees the shared k-mers alone.
 *
 * <p>An extension ends at the fourth mismatch that is not separated from the previous ones
 * by two matches in a row, or at the end of the sequence. It is then cut back to where the
 * score (match +1, mismatch -2) was highest, so that a block does not run on into bases
 * that agree by chance.
 *
 * <p>An occurrence is compared with the others until one of them masks it, so the work
 * depends on the number of occurrences still unmasked rather than on all their pairs. It
 * remains quadratic for a k-mer whose copies match over less than the minimum length.
 */
public class MaskingPairwiseAlignmentSequence implements RepeatMasker {

    /** Codes of {@link Tables#dx2}: 0..3 are bases and {@code b ^ 1} is the complement of b. */
    private static final byte GAP = 4;
    /** Stands before, between and after the sequences; no extension passes it. */
    private static final byte EDGE = 5;
    private static final int MISMATCHES = 3;
    private static final int MISMATCH_COST = 2;

    private long gapsLen = 0;
    private long repeatsLen = 0;
    private final int[] group;

    public MaskingPairwiseAlignmentSequence() {
        this(null);
    }

    /**
     * @param group the group of every sequence of {@link #maskCombined}, numbered from 0 in ascending
     * order; only copies in two groups are compared. Null: any two copies are
     */
    MaskingPairwiseAlignmentSequence(int[] group) {
        this.group = group;
    }

    /** Whether {@link #maskCombined} can take sequences of this total length: they share one array. */
    static boolean fits(long totalLength, int sequences) {
        return totalLength + sequences + 1 <= Integer.MAX_VALUE - 8;
    }

    @Override
    public int[] mask(String seq, int[] strBlocks, int kmer, int minLenSeq, int gap) {
        long[] blocks = maskCombined(new String[]{seq}, new int[][]{strBlocks}, kmer, minLenSeq, gap);
        int[] out = new int[blocks.length];
        for (int i = 0; i < out.length; i++) {
            out[i] = (int) blocks[i];
        }
        return out;
    }

    @Override
    public long[] maskCombined(String[] seqs, int[][] strBlocks, int kmer, int minLenSeq, int gap) {
        if (kmer < 1 || kmer > LongCountSet.MAX_KMER) {
            throw new IllegalArgumentException("-amask requires a k-mer of 1 to " + LongCountSet.MAX_KMER);
        }
        long total = 0;
        for (String s : seqs) {
            total += s.length();
        }
        if (!fits(total, seqs.length)) {
            throw new IllegalArgumentException("-amask cannot compare more than 2.1 Gb at once");
        }

        // EDGE seq0 EDGE seq1 EDGE ...; str marks the STR bases in the same coordinates
        final byte[] b = new byte[(int) total + seqs.length + 1];
        final boolean[] str = new boolean[b.length];
        final int[] begin = new int[seqs.length];
        b[0] = EDGE;
        gapsLen = 0;
        int at = 1;
        for (int c = 0; c < seqs.length; c++) {
            begin[c] = at;
            for (int s = 0; s < strBlocks[c].length; s += 2) {
                Arrays.fill(str, at + strBlocks[c][s], at + strBlocks[c][s] + strBlocks[c][s + 1], true);
            }
            for (int i = 0, n = seqs[c].length(); i < n; i++, at++) {
                b[at] = Tables.dx2[seqs[c].charAt(i)];
                if (b[at] == GAP) {
                    gapsLen++;
                }
            }
            b[at++] = EDGE;
        }

        final boolean[] masked = new boolean[b.length];
        maskPairs(b, str, masked, kmer, minLenSeq, begin, group);

        repeatsLen = 0;
        Blocks blocks = new Blocks();
        at = 1;
        long offset = 0;
        for (String s : seqs) {
            addBlocks(blocks, masked, str, at, s.length(), offset, minLenSeq, gap);
            at += s.length() + 1;
            offset += s.length();
        }
        return Arrays.copyOf(blocks.data, blocks.size);
    }

    @Override
    public long gapsLength() {
        return gapsLen;
    }

    @Override
    public long repeatLength() {
        return repeatsLen;
    }

    // ── Seeds ───────────────────────────────────────────────────────────────

    /** Receives every gap-free k-mer: its first base, its canonical code and its strand. */
    private interface Site {

        /** strand: 1 = the canonical code is the k-mer itself, -1 = its reverse complement, 0 = both. */
        void at(int start, long code, int strand);
    }

    private static void scan(byte[] b, int kmer, Site site) {
        final long mask = (1L << (2 * kmer)) - 1;
        final int top = 2 * (kmer - 1);
        long f = 0, r = 0;
        int valid = 0;
        for (int i = 0; i < b.length; i++) {
            if (b[i] >= GAP) {
                valid = 0;
                continue;
            }
            f = ((f << 2) | b[i]) & mask;
            r = (r >>> 2) | ((long) (b[i] ^ 1) << top);
            if (++valid >= kmer) {
                site.at(i - kmer + 1, Math.min(f, r), Long.compare(r, f));
            }
        }
    }

    /** Masks every pair of similar stretches around the occurrences of a repeated k-mer. */
    private static void maskPairs(byte[] b, boolean[] str, boolean[] masked, int kmer, int minLen, int[] begin, int[] group) {
        LongCountSet counts = LongCountSet.withExpectedKeys(Math.min(b.length, 1L << (2 * kmer)));
        // an occurrence within an STR is no seed: its bases belong to no block
        scan(b, kmer, (p, code, strand) -> {
            if (!(str[p] && str[p + kmer - 1])) {
                counts.incrementCapped(code, 2);
                if (strand == 0) {
                    counts.incrementCapped(code, 2);    // a palindrome pairs with itself
                }
            }
        });
        counts.retainAtLeast(2);
        if (counts.isEmpty()) {
            return;
        }

        // Occurrences grouped by k-mer, the k-mers numbered from 1 in order of appearance:
        // those of k-mer id are site[first[id] .. first[id + 1]), a reverse one as ~start.
        final LongIntHashMap ids = LongIntHashMap.withExpectedKeys(counts.size());
        final int[] first = new int[counts.size() + 2];
        scan(b, kmer, (p, code, strand) -> {
            if (!(str[p] && str[p + kmer - 1]) && counts.get(code) >= 2) {
                int id = ids.get(code);
                if (id == LongIntHashMap.NO_VALUE) {
                    id = ids.size() + 1;
                    ids.put(code, id);
                }
                first[id + 1]++;
            }
        });
        for (int id = 1; id < first.length; id++) {
            first[id] += first[id - 1];
        }
        final int[] site = new int[first[first.length - 1]];
        final int[] next = first.clone();
        scan(b, kmer, (p, code, strand) -> {
            if (!(str[p] && str[p + kmer - 1]) && counts.get(code) >= 2) {
                site[next[ids.get(code)]++] = strand < 0 ? ~p : p;
            }
        });

        Pairs pairs = new Pairs(b, masked, kmer, minLen, begin, group);
        for (int id = 1; id + 1 < first.length; id++) {
            pairs.compare(site, first[id], first[id + 1]);
        }
    }

    // ── Extension ───────────────────────────────────────────────────────────

    private static final class Pairs {

        private final byte[] b;
        private final boolean[] masked;
        private final int kmer;
        private final int minLen;
        private final int[] begin;              // of every sequence, for its group
        private final int[] group;

        Pairs(byte[] b, boolean[] masked, int kmer, int minLen, int[] begin, int[] group) {
            this.b = b;
            this.masked = masked;
            this.kmer = kmer;
            this.minLen = minLen;
            this.begin = begin;
            this.group = group;
        }

        private int groupOf(int site) {
            final int c = Arrays.binarySearch(begin, start(site));
            return group[c < 0 ? -c - 2 : c];
        }

        /** Compares every occurrence of one k-mer with the others, or those of other groups, until one of them masks it. */
        void compare(int[] site, int from, int to) {
            if (group != null && groupOf(site[from]) == groupOf(site[to - 1])) {
                return;                             // the sites ascend, and so do the groups
            }
            boolean palindrome = isPalindrome(start(site[from]));
            int own = from, ownEnd = from;          // the sites in the group of site i, which are skipped
            for (int i = from; i < to; i++) {
                if (group != null && i == ownEnd) {
                    own = i;
                    final int g = groupOf(site[i]);
                    while (ownEnd < to && groupOf(site[ownEnd]) == g) {
                        ownEnd++;
                    }
                }
                int p = start(site[i]);
                if (isMasked(p)) {
                    continue;
                }
                boolean done = palindrome && group == null && maskPair(p, p, true);
                for (int n = 1; n < to - from && !done; n++) {
                    int j = i + n < to ? i + n : i + n - (to - from);
                    if (j >= own && j < ownEnd) {
                        n += ownEnd - 1 - j;        // to the first one after them
                        continue;
                    }
                    int q = start(site[j]);
                    if (j < i && !isMasked(q)) {
                        continue;                   // was compared with this one, without success
                    }
                    done = maskPair(p, q, (site[i] ^ site[j]) < 0) || (palindrome && maskPair(p, q, true));
                }
            }
        }

        private static int start(int site) {
            return site < 0 ? ~site : site;
        }

        private boolean isMasked(int p) {
            return masked[p] && masked[p + kmer - 1];
        }

        private boolean isPalindrome(int p) {
            for (int i = 0; i < kmer; i++) {
                if (b[p + i] != (b[p + kmer - 1 - i] ^ 1)) {
                    return false;
                }
            }
            return true;
        }

        /** Extends the k-mers at p and q both ways; masks both stretches when they are long enough. */
        private boolean maskPair(int p, int q, boolean reverse) {
            int right = reverse ? extend(p + kmer, 1, q - 1, -1) : extend(p + kmer, 1, q + kmer, 1);
            int left = reverse ? extend(p - 1, -1, q + kmer, 1) : extend(p - 1, -1, q - 1, -1);
            if (left + kmer + right <= minLen) {
                return false;
            }
            Arrays.fill(masked, p - left, p + kmer + right, true);
            if (reverse) {
                Arrays.fill(masked, q - right, q + kmer + left, true);
            } else {
                Arrays.fill(masked, q - left, q + kmer + right, true);
            }
            return true;
        }

        /** How many bases from x and y on, read in directions dx and dy, belong to the match. */
        private int extend(int x, int dx, int y, int dy) {
            final int complement = dx == dy ? 0 : 1;
            int mismatches = 0, matches = 2;        // the k-mer itself has just matched
            int score = 0, best = 0, length = 0;
            for (int n = 1;; n++, x += dx, y += dy) {
                byte c = b[x], d = b[y];
                if (c == EDGE || d == EDGE) {
                    return length;
                }
                if (c < GAP && d < GAP && c == (d ^ complement)) {
                    if (matches > 0) {
                        mismatches = 0;
                    }
                    matches++;
                    if (++score > best) {
                        best = score;
                        length = n;
                    }
                } else {
                    if (mismatches == MISMATCHES) {
                        return length;
                    }
                    mismatches++;
                    matches = 0;
                    score -= MISMATCH_COST;
                }
            }
        }
    }

    // ── Blocks ──────────────────────────────────────────────────────────────

    private static final class Blocks {

        long[] data = new long[64];
        int size = 0;

        void add(long start, long length) {
            if (size == data.length) {
                data = Arrays.copyOf(data, size * 2);
            }
            data[size++] = start;
            data[size++] = length;
        }
    }

    /** Adds the blocks of the sequence that starts at {@code from}: the rules of {@link RepeatMasker}. */
    private void addBlocks(Blocks out, boolean[] masked, boolean[] str, int from, int length,
            long offset, int minLen, int gap) {
        int start = -1, end = -1;               // the current block, its last base included
        for (int i = 0; i < length; i++) {
            if (!masked[from + i] || str[from + i]) {
                continue;
            }
            if (start >= 0 && i - end - 1 > gap) {
                addBlock(out, offset + start, end - start + 1, minLen);
                start = -1;
            }
            if (start < 0) {
                start = i;
            }
            end = i;
        }
        if (start >= 0) {
            addBlock(out, offset + start, end - start + 1, minLen);
        }
    }

    private void addBlock(Blocks out, long start, int length, int minLen) {
        if (length > minLen) {
            out.add(start, length);
            repeatsLen += length;
        }
    }
}
