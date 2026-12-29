import java.util.ArrayList;
import java.util.List;

/**
 * Single-sequence repeat masker using k-mer frequency analysis.
 *
 * Algorithm: 1. Count canonical k-mers (a k-mer and its reverse complement are
 * one key) in a single pass over the forward strand. 2. Retain k-mers observed
 * ≥ MIN_COUNT times (= repeated). 3. Mark per-base coverage by repeated k-mers.
 * 4. Extract contiguous blocks with sufficient coverage and length.
 *
 * <p>Counting canonical k-mers on one strand is exactly equivalent to counting
 * plain k-mers on both: x occurs on the two strands together as often as x and
 * its reverse complement occur on one. It needs half the keys and half the scans.
 *
 * The k-mer table is a {@link LongCountSet}: an open-addressing set of k-mer
 * codes (2 bits per base) that packs the only count the masker needs — "seen at
 * least twice" — into one spare bit of the key, so there is no value array at all.
 * Unique k-mers are dropped before the coverage pass, so the read phase runs
 * against a small, cache-resident table.
 *
 * <p>The pass is a single streaming scan (no threads); the work that
 * is parallelised in TotalRepeats is the clustering and library annotation.
 */
public class MaskingSequence implements RepeatMasker {

    private long gapsLen = 0;
    private long repeatsLen = 0;

    /**
     * A k-mer must appear at least this many times (across both strands) to be
     * considered a repeat.
     */
    private static final int MIN_COUNT = 2;

    /**
     * A position must be covered by more than this many repeated k-mers before
     * it is counted as a "high-coverage" base that anchors a repeat block. (set
     * to 1 so that coverage > 1 means ≥ 2 overlapping k-mers)
     */
    private static final int HIGH_COV_THRESHOLD = 1;

    // ── Public API ──────────────────────────────────────────────────────────
    /**
     * Mask repeat regions in a single sequence.
     *
     * @param seq DNA sequence (a/c/g/t/n; lower case, as FastaReader delivers it)
     * @param ssrmsk per-base SSR mask; positions where ssrmsk[i] != 0 are
     * excluded from coverage marking
     * @param kmer k-mer length
     * @param minLenSeq minimum repeat-block length to report
     * @param gap largest number of uncovered bases bridged between two runs
     * @return flat array of [start₀, len₀, start₁, len₁, …]
     */
    @Override
    public int[] mask(String seq, byte[] ssrmsk, int kmer, int minLenSeq, int gap) {
        if (kmer > LongCountSet.MAX_KMER) {
            throw new IllegalArgumentException(
                "LongCountSet requires kmer <= " + LongCountSet.MAX_KMER
              + " (it packs the count into a spare high bit of the key). "
              + "For longer k-mers use the byte/int map.");
        }
        /*
         * sens=true selects half-kmer sensitivity: blocks whose internal
         * high-coverage span exceeds kmer/2-1 are kept.  This prevents
         * very-short spurious repeats at the boundary of real repeats.
         */
        final boolean sens = true;
        final int top = sens ? (kmer / 2 - 1) : (kmer - 1);

        // Normalise once: 0..3 for a/t/c/g, 4 for a gap or an ambiguous base.
        final byte[] fwd = normalise(seq);
        gapsLen = countGaps(fwd);

        // Phase 1 – count canonical k-mers, i.e. k-mers of both strands.
        LongCountSet kmerMap = LongCountSet.withExpectedKeys(expectedKeys(fwd.length, kmer));
        countKmers(kmerMap, fwd, kmer);

        // Drop unique k-mers before the read phase (smaller, cache-resident table).
        kmerMap.retainAtLeast(MIN_COUNT);

        // Phase 2 – per-base coverage by repeated k-mers.
        int[] coverage = computeCoverage(kmerMap, fwd, ssrmsk, kmer);

        // Phase 3 – build repeat blocks and apply length filter.
        return buildBlocks(coverage, minLenSeq, top, gap);
    }

    /**
     * Combined / multi-chunk masker.
     *
     * Counts k-mers across ALL chunks into ONE shared map, so a k-mer shared
     * between different chunks (i.e. different input sequences) reaches
     * MIN_COUNT and is masked in every chunk it occurs in — cross-sequence
     * repeats are detected, which {@link #mask} called per sequence cannot do.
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
     * @param ssrmsk    per-chunk SSR mask (ssrmsk[c].length == seqs[c].length())
     * @param kmer      k-mer length
     * @param minLenSeq minimum repeat-block length to report
     * @param gap       largest number of uncovered bases bridged between two runs
     * @return flat GLOBAL array [start0, len0, start1, len1, …] (long)
     */
    @Override
    public long[] maskCombined(String[] seqs, byte[][] ssrmsk, int kmer, int minLenSeq, int gap) {
        if (kmer > LongCountSet.MAX_KMER) {
            throw new IllegalArgumentException(
                "LongCountSet requires kmer <= " + LongCountSet.MAX_KMER
              + " (it packs the count into a spare high bit of the key). "
              + "For longer k-mers use the byte/int map.");
        }
        final boolean sens = true;
        final int top = sens ? (kmer / 2 - 1) : (kmer - 1);

        // ── Phase 1: ONE shared k-mer map over every chunk, both strands. ──
        long expected = 0L;
        for (String s : seqs) {
            expected += expectedKeys(s.length(), kmer);
        }
        expected = Math.min(expected, 1L << (2 * kmer));

        LongCountSet map = LongCountSet.withExpectedKeys(expected);
        for (String s : seqs) {
            countKmers(map, normalise(s), kmer);
        }

        // Counting is finished — drop unique k-mers once. The table shrinks
        // many-fold, so the per-base marking below hits a small, cache-resident
        // table and most of the memory is freed. Lossless: a count-1 entry here
        // is genuinely unique. (Must come AFTER all chunks are counted, because a
        // k-mer in the last chunk can confirm a repeat in the first one.)
        map.retainAtLeast(MIN_COUNT);

        // ── Phase 2: coverage + blocks per chunk against the SHARED map. ──
        ArrayList<long[]> parts = new ArrayList<>(seqs.length);
        long totalRep = 0L, totalGap = 0L, off = 0L;

        for (int c = 0; c < seqs.length; c++) {
            final byte[] fwd = normalise(seqs[c]);
            final int len = fwd.length;
            totalGap += countGaps(fwd);

            int[] coverage = computeCoverage(map, fwd, ssrmsk[c], kmer);

            int[] local = buildBlocks(coverage, minLenSeq, top, gap); // sets repeatsLen for THIS chunk
            totalRep += repeatsLen;

            long[] g = new long[local.length];
            for (int j = 0; j + 1 < local.length; j += 2) {
                g[j] = off + local[j];   // local start → global start
                g[j + 1] = local[j + 1]; // length (kept as-is)
            }
            parts.add(g);
            off += len;
        }

        repeatsLen = totalRep;
        gapsLen = totalGap;

        // Flatten the per-chunk global arrays into one result (single allocation).
        int total = 0;
        for (long[] g : parts) {
            total += g.length;
        }
        long[] result = new long[total];
        int p = 0;
        for (long[] g : parts) {
            System.arraycopy(g, 0, result, p, g.length);
            p += g.length;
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

    private static long countGaps(byte[] bases) {
        long n = 0;
        for (byte b : bases) {
            if (b == 4) {
                n++;
            }
        }
        return n;
    }

    // ── Phase 1: k-mer counting ─────────────────────────────────────────────
    /**
     * Upper bound on the number of distinct canonical k-mers of a sequence: its
     * k-mer windows, but never more than the 4^k possible gap-free k-mers. The
     * table is pre-sized with it, so it does not resize while filling.
     */
    private static long expectedKeys(int seqLen, int kmer) {
        return Math.min(Math.max(0L, (long) seqLen - kmer + 1), 1L << (2 * kmer));
    }

    /**
     * Counts every gap-free k-mer of {@code bases} under its canonical code, the
     * smaller of the k-mer's own code and its reverse complement's; both are
     * rolled along in O(1) per base. {@code Tables.dx2} codes a=0, t=1, c=2, g=3,
     * so the complement of a base is {@code b ^ 1}. A palindromic k-mer (even k
     * only) stands on both strands at the same place and so counts twice.
     */
    private static void countKmers(LongCountSet map, byte[] bases, int kmer) {
        final long mask = (1L << (2 * kmer)) - 1;
        final int top = 2 * (kmer - 1);
        long f = 0, r = 0;
        int valid = 0;              // gap-free bases ending here, capped at kmer
        for (byte b : bases) {
            if (b == 4) {
                valid = 0;
                continue;
            }
            f = ((f << 2) | b) & mask;
            r = (r >>> 2) | ((long) (b ^ 1) << top);
            if (valid < kmer && ++valid < kmer) {
                continue;
            }
            map.incrementCapped(Math.min(f, r), MIN_COUNT);
            if (f == r) {
                map.incrementCapped(f, MIN_COUNT);
            }
        }
    }

    // ── Phase 2: coverage ───────────────────────────────────────────────────
    /**
     * Per-base coverage: for every gap-free window whose k-mer is repeated, each
     * base it spans gains 2 — one for the k-mer on each strand. SSR-masked bases
     * stay 0. The windows are added as differences and summed in one final pass,
     * so the cost does not depend on k or on how repetitive the sequence is.
     */
    private static int[] computeCoverage(LongCountSet kmerMap, byte[] bases, byte[] ssrmsk, int kmer) {
        final int len = bases.length;
        final int[] coverage = new int[len];
        final long mask = (1L << (2 * kmer)) - 1;
        final int top = 2 * (kmer - 1);
        long f = 0, r = 0;
        int valid = 0;
        for (int i = 0; i < len; i++) {
            final byte b = bases[i];
            if (b == 4) {
                valid = 0;
                continue;
            }
            f = ((f << 2) | b) & mask;
            r = (r >>> 2) | ((long) (b ^ 1) << top);
            if (valid < kmer && ++valid < kmer) {
                continue;
            }
            if (kmerMap.get(Math.min(f, r)) >= MIN_COUNT) {
                coverage[i - kmer + 1] += 2;
                if (i + 1 < len) {
                    coverage[i + 1] -= 2;
                }
            }
        }
        int run = 0;
        for (int i = 0; i < len; i++) {
            run += coverage[i];
            coverage[i] = (ssrmsk[i] == 0) ? run : 0;
        }
        return coverage;
    }

    // ── Phase 3: block building ─────────────────────────────────────────────
    /**
     * Converts the per-base coverage array into a list of repeat blocks.
     *
     * A run of positions is candidate if coverage[i] > HIGH_COV_THRESHOLD (i.e.
     * covered by at least 2 overlapping repeated k-mers). Within that run, the
     * block is retained only when at least 2 positions exceed {@code top} (the
     * half-kmer or full-kmer threshold), which guards against very short
     * spurious signals. Coverage already reaches the last base of the last
     * repeated k-mer, so a run ends exactly where the repeat does. Retained runs
     * separated by at most {@code gap} bases are merged into one block.
     */
    private int[] buildBlocks(int[] coverage, int minLenSeq, int top, int gap) {
        final int n = coverage.length;
        List<int[]> blocks = new ArrayList<>();
        int i = 0;

        while (i < n) {
            if (coverage[i] > HIGH_COV_THRESHOLD) {
                int start = i;
                int end = i;
                int highCount = 0;

                while (i < n && coverage[i] > HIGH_COV_THRESHOLD) {
                    if (coverage[i] > top) {
                        highCount++;
                    }
                    end = i++;
                }

                // Require at least 2 positions with "high" coverage to confirm.
                if (highCount > 1) {
                    if (!blocks.isEmpty()
                            && start - blocks.get(blocks.size() - 1)[1] - 1 <= gap) {
                        // Merge with the previous block.
                        blocks.get(blocks.size() - 1)[1] = end;
                    } else {
                        blocks.add(new int[]{start, end});
                    }
                }
            } else {
                i++;
            }
        }

        // Filter by minimum length and accumulate total repeat length.
        long totalLen = 0L;
        List<int[]> filtered = new ArrayList<>();
        for (int[] bnd : blocks) {
            int length = bnd[1] - bnd[0] + 1;
            if (length > minLenSeq) {
                filtered.add(new int[]{bnd[0], length});
                totalLen += length;
            }
        }
        repeatsLen = totalLen;

        // Pack into a flat [start, len, start, len, ...] result array.
        int[] result = new int[filtered.size() * 2];
        int p = 0;
        for (int[] bl : filtered) {
            result[p++] = bl[0];
            result[p++] = bl[1];
        }
        return result;
    }

    // ── Encoding ────────────────────────────────────────────────────────────
    /**
     * Converts a DNA string to a byte array using the dx2 lookup table
     * (a=0, t=1, c=2, g=3, anything ambiguous=4).
     */
    private static byte[] normalise(String seq) {
        byte[] raw = seq.getBytes();
        for (int i = 0; i < raw.length; i++) {
            raw[i] = Tables.dx2[raw[i]];
        }
        return raw;
    }
}
