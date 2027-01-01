import java.util.Arrays;

/**
 * How much of a sequence stands in a container in the same order: the bases that lie in
 * runs of k-mers which both sequences hold at the same spacing.
 *
 * <p>Substitutions destroy most k-mers of a diverged copy (at 14 % difference four 11-mers
 * of five), so the share of its k-mers that occur in the container says little. Those that
 * remain still stand along the whole copy, on one diagonal, or on a few when bases were
 * inserted or lost. K-mers shared by chance do not: they hardly ever meet twice on one
 * diagonal at a short distance.
 *
 * <p>Immutable after construction, so several threads may use one instance.
 */
final class SharedRuns {

    /** Two shared k-mers of one diagonal belong to one run when they start at most this far apart. */
    static final int MAX_GAP = 100;
    /** A k-mer is compared with at most this many of its places in the container. */
    private static final int MAX_PLACES = 64;
    /** Up to so many diagonals, k-mers are put on them as they are found; the table then still fits a processor cache. */
    private static final int MAX_AT_ONCE = 1 << 17;
    /** Letters of a query that are read at a time. */
    private static final int STRETCH = 64;

    private static final long GOLDEN = 0x9E3779B97F4A7C15L;
    /** Codes of the bases, and of the bases opposite to them; -1 = not a base. */
    private static final byte[] FORWARD = new byte[256], REVERSE = new byte[256];

    static {
        Arrays.fill(FORWARD, (byte) -1);
        Arrays.fill(REVERSE, (byte) -1);
        for (char c = 0; c < 128; c++) {
            FORWARD[c] = (byte) SequencesClustering.baseCode(c);
            REVERSE[c] = (byte) SequencesClustering.baseCode(Dna.ComplementDNA(String.valueOf(c)).charAt(0));
        }
    }

    private final int k;
    private final int shift;
    private final long[] filter;           // a bit for every k-mer: most of those looked up are not here
    private final int filterShift;
    private final int[] head;              // first k-mer + 1 of a hash slot, 0 = none
    private final int[] next;              // next k-mer + 1 in the same slot
    private final long[] kmer;             // the distinct k-mers, numbered as they first occur
    private final int[] from;              // from[n] .. from[n + 1] of place belong to k-mer n
    private final int[] place;             // its first MAX_PLACES places in the container
    private final int length;              // k-mer positions of the container

    SharedRuns(String container, int k) {
        this.k = k;
        final long[] code = codes(container, k);
        this.length = code.length;
        final int bits = Math.max(4, Math.min(30, 33 - Integer.numberOfLeadingZeros(length)));
        this.shift = 64 - bits;
        this.head = new int[1 << bits];

        // Number the k-mers and count their places. A tandem array holds the same k-mers
        // thousands of times; the places that are never looked at are not kept.
        final int[] number = new int[length];
        final int[] first = new int[length], chain = new int[length], count = new int[length];
        int kmers = 0, places = 0;
        for (int p = 0; p < length; p++) {
            number[p] = -1;
            if (code[p] < 0) {
                continue;
            }
            final int slot = slot(code[p]);
            int n = head[slot] - 1;
            while (n >= 0 && code[first[n]] != code[p]) {
                n = chain[n] - 1;
            }
            if (n < 0) {
                n = kmers++;
                first[n] = p;
                chain[n] = head[slot];
                head[slot] = n + 1;
            }
            if (count[n] < MAX_PLACES) {
                count[n]++;
                places++;
                number[p] = n;
            }
        }
        this.next = Arrays.copyOf(chain, kmers);
        this.kmer = new long[kmers];
        this.from = new int[kmers + 1];
        for (int n = 0; n < kmers; n++) {
            kmer[n] = code[first[n]];
            from[n + 1] = from[n] + count[n];
        }
        final int filterBits = Math.min(30, 36 - Integer.numberOfLeadingZeros(kmers));
        this.filterShift = 64 - Math.max(6, filterBits);
        this.filter = new long[1 << (58 - filterShift)];
        for (long code1 : kmer) {
            final int bit = (int) (code1 * GOLDEN >>> filterShift);
            filter[bit >>> 6] |= 1L << bit;
        }
        this.place = new int[places];
        final int[] at = Arrays.copyOf(from, kmers);
        for (int p = 0; p < length; p++) {
            if (number[p] >= 0) {
                place[at[number[p]]++] = p;
            }
        }
    }

    private int slot(long code) {
        return (int) (code * GOLDEN >>> shift);
    }

    /** Length of the parts into which a sequence with so many k-mer positions is divided for {@link #possible}. */
    static int partLength(int positions) {
        return (positions + KmerIndex.PARTS - 1) / KmerIndex.PARTS;
    }

    /**
     * Whether k-mers that stand in these parts of a sequence, a bit for each, may cover so many
     * bases of it. They may if they are close enough to each other to be on one diagonal.
     */
    static boolean possible(int parts, int positions, int k, int bases) {
        final int length = partLength(positions);
        int covered = 0, first = -1, last = -1;
        for (int left = parts; left != 0; left &= left - 1) {
            final int part = Integer.numberOfTrailingZeros(left);
            if (first < 0) {
                first = part;
            } else if ((part - last - 1) * length + 1 > MAX_GAP) {
                covered += (last - first + 1) * length - 1 + k;
                first = part;
            }
            last = part;
        }
        return first >= 0 && covered + (last - first + 1) * length - 1 + k >= bases;
    }

    /** Bases of {@code query}, given in the orientation of the container, that lie in shared runs. */
    int covered(String query) {
        return covered(query, 0, query.length(), false, 1, false);
    }

    /** Whether at least {@code bases} of the query lie in shared runs; stops as soon as that is certain. */
    boolean covers(String query, int bases) {
        return covers(query, 0, query.length(), false, bases);
    }

    /** {@link #covers(String, int)} for a part of a text, or for its reverse complement. */
    boolean covers(String text, int from, int length, boolean reverse, int bases) {
        return covered(text, from, length, reverse, bases, true) >= bases;
    }

    /**
     * Most queries share a few k-mers with the container and fail. They are left as soon as the
     * rest of the query is too short, or the k-mers stand too far apart to cover {@code enough}
     * bases even if they all were on one diagonal. For a container with very many diagonals the
     * k-mers are first looked up without their places, which are compared only after that test.
     *
     * @param decide stop once {@code enough} bases are covered, or can no longer be. The bases
     *               returned then are at least, or fewer than, {@code enough} as well.
     */
    @SuppressWarnings("deprecation")                          // getBytes: one byte of every letter, and quick
    private int covered(String text, int offset, int length, boolean reverse, int enough, boolean decide) {
        final int positions = length - k + 1;
        if (positions <= 0) {
            return 0;
        }
        final Scratch scratch = Scratch.OWN.get();
        final byte[] base = reverse ? REVERSE : FORWARD;
        final long[] filter = this.filter;
        final long mask = (1L << (2 * k)) - 1;
        final long[] some = scratch.some;                        // k-mers of a stretch that pass the filter
        final int[] where = scratch.where;
        int[] at = scratch.at, number = scratch.number;          // the k-mers that the container has
        int hits = 0;
        long places = 0;
        final int diagonals = this.length + positions;
        final boolean atOnce = decide && diagonals <= MAX_AT_ONCE;
        final Cover cover = scratch.cover;
        if (atOnce) {
            cover.start(scratch.direct.of(diagonals, false), positions);
        }
        int first = -1, last = -1;                               // of the hits that stand close enough for one run
        int closed = 0;                                          // bases of the earlier groups of such hits
        long code = 0;
        int gap = -1;                                            // the last letter that is no base
        for (int e = 0; e < length;) {
            final int i0 = e - k + 1;
            if (decide && i0 > 0) {
                final int most = (first >= 0 && i0 - last <= MAX_GAP) ? closed + length - first
                        : closed + span(first, last) + length - i0;
                if (most < enough) {
                    return 0;
                }
                if (atOnce && Cover.isDecided(cover.covered, i0, length, enough, k)) {
                    return cover.covered;
                }
            }
            final byte[] letters = scratch.letters;
            final int n = Math.min(STRETCH, length - e);
            final int p = reverse ? offset + length - e - n : offset + e;
            text.getBytes(p, p + n, letters, 0);
            int passed = 0;
            // No branch depends on the sequence here: whether a k-mer passes cannot be predicted.
            for (int j = 0; j < n; j++, e++) {
                final int b = base[letters[reverse ? n - 1 - j : j] & 0xff];
                gap = (b < 0) ? e : gap;
                code = ((code << 2) | (b & 3)) & mask;
                final int bit = (int) (code * GOLDEN >>> filterShift);
                some[passed] = code;
                where[passed] = e - k + 1;
                passed += (int) (filter[bit >>> 6] >>> bit) & ((gap + k - 1 - e) >>> 31);
            }
            if (hits + passed > at.length) {
                at = scratch.at = Arrays.copyOf(at, 2 * at.length);
                number = scratch.number = Arrays.copyOf(number, 2 * number.length);
            }
            for (int s = 0; s < passed; s++) {
                final long found = some[s];
                int m = head[(int) (found * GOLDEN >>> shift)] - 1;
                while (m >= 0 && kmer[m] != found) {
                    m = next[m] - 1;
                }
                if (m < 0) {
                    continue;
                }
                final int i = where[s];
                if (first < 0 || i - last > MAX_GAP) {
                    closed += span(first, last);
                    first = i;
                }
                last = i;
                at[hits] = i;
                number[hits++] = m;
                places += from[m + 1] - from[m];
            }
            if (atOnce) {
                cover.add(this, at, number, hits, length, enough, true);
                hits = 0;
            }
        }
        if (atOnce) {
            return cover.covered;
        }
        if (closed + span(first, last) < enough) {
            return 0;
        }
        return onDiagonals(scratch, hits, places, positions, length, enough, decide);
    }

    /** Bases from the first to the last k-mer of a group; a lone k-mer may be chance. */
    private int span(int first, int last) {
        return (last - first >= k / 2) ? last - first + k : 0;
    }

    /** The bases in shared runs, from the k-mers in {@code scratch} and their places. */
    private int onDiagonals(Scratch scratch, int hits, long places, int positions, int length, int enough, boolean decide) {
        final int[] at = scratch.at, number = scratch.number;
        final Cover cover = scratch.cover;
        cover.start(scratch.diagonals(places, this.length + positions), positions);
        cover.add(this, at, number, hits, length, enough, decide);
        scratch.trim();
        return cover.covered;
    }

    /** The stretches of a query that are in shared runs, from its k-mers one after the other. */
    private static final class Cover {

        private Diagonals diagonals;
        private int zero;
        private int positions;
        private int[] start = new int[16], end = new int[16];    // the stretches, apart from each other
        private int stretches;
        int covered;                                             // bases in them

        /** Begins a query with so many k-mer positions. */
        void start(Diagonals diagonals, int positions) {
            this.diagonals = diagonals;
            this.positions = positions;
            zero = diagonals.advance(positions + MAX_GAP + 1);
            stretches = 0;
            covered = 0;
        }

        /** Whether enough bases are covered, or can no longer be when the next k-mer is at i or later. */
        static boolean isDecided(int covered, int i, int length, int enough, int k) {
            final int reach = MAX_GAP + k / 2;                   // a stretch starts at most this far back
            return covered >= enough || covered + length - Math.max(0, i - reach) < enough;
        }

        /**
         * The next k-mers of the query: they are at these places, and have these numbers in the container.
         * All of them are taken in one loop on local variables; with a call for each it was three times slower.
         */
        void add(SharedRuns runs, int[] at, int[] number, int hits, int length, int enough, boolean decide) {
            final Diagonals diagonals = this.diagonals;
            final int[] from = runs.from, place = runs.place, table = diagonals.runs;
            final int k = runs.k, zero = this.zero, positions = this.positions;
            int[] start = this.start, end = this.end;
            int stretches = this.stretches, covered = this.covered;
            for (int h = 0; h < hits; h++) {
                final int i = at[h], n = number[h];
                if (decide && isDecided(covered, i, length, enough, k)) {
                    break;
                }
                int left = i + k;                                // where the stretch that ends here starts
                for (int t = from[n]; t < from[n + 1]; t++) {
                    final int d = 2 * diagonals.slot(place[t] - i + positions, zero);
                    final int before = table[d] - zero;          // the k-mer before this one on the diagonal
                    table[d] = zero + i;
                    if (before < 0 || i - before > MAX_GAP) {
                        table[d + 1] = i;
                    } else if (i - table[d + 1] >= k / 2) {      // a lone k-mer may be chance
                        left = Math.min(left, before - table[d + 1] >= k / 2 ? before : table[d + 1]);
                    }
                }
                if (left < i + k) {
                    covered += i + k - left;
                    while (stretches > 0 && end[stretches - 1] >= left) {
                        stretches--;
                        covered -= end[stretches] - Math.max(left, start[stretches]);
                        if (start[stretches] < left) {
                            left = start[stretches];
                        }
                    }
                    if (stretches == start.length) {
                        start = this.start = Arrays.copyOf(start, 2 * stretches);
                        end = this.end = Arrays.copyOf(end, 2 * stretches);
                    }
                    start[stretches] = left;
                    end[stretches++] = i + k;
                }
            }
            this.stretches = stretches;
            this.covered = covered;
        }
    }

    /** What a thread needs for a query, kept for its next one. */
    private static final class Scratch {

        static final ThreadLocal<Scratch> OWN = ThreadLocal.withInitial(Scratch::new);
        /** Lists of hits up to this length are kept. */
        private static final int KEPT = 1 << 18;

        int[] at = new int[1 << 10], number = new int[1 << 10];
        final byte[] letters = new byte[STRETCH];
        final long[] some = new long[STRETCH + 1];
        final int[] where = new int[STRETCH + 1];
        final Cover cover = new Cover();
        private final Diagonals direct = new Diagonals(), hashed = new Diagonals();

        /** A table for so many places on so many diagonals. */
        Diagonals diagonals(long places, int diagonals) {
            final long slots = 4 * Long.highestOneBit(Math.max(1, places));      // at most half of them are taken
            if (diagonals <= Diagonals.SMALL || slots >= diagonals) {
                return direct.of(diagonals, false);
            }
            return hashed.of((int) slots, true);
        }

        void trim() {
            cover.diagonals = null;                              // it may be a large one
            if (at.length > KEPT) {
                at = new int[1 << 10];
                number = new int[1 << 10];
            }
        }
    }

    /**
     * The last shared k-mer and the start of the current run on every diagonal, side by side.
     * A tandem array shares k-mers with another one on very many diagonals, so the k-mers are
     * not collected and sorted, and the table is not cleared between queries: each query counts
     * its positions from a number above all that were stored before.
     *
     * <p>There are as many diagonals as both sequences have bases, millions when the container
     * is a satellite array, and a short query meets few of them. Their number then selects the
     * place in a table that is only as large as the query needs.
     */
    private static final class Diagonals {

        /** Tables up to this length are kept for the next query of the thread. */
        private static final int KEPT = 1 << 21;
        /** A table of one place per diagonal is preferred up to this length: it is in the cache anyway. */
        static final int SMALL = 1 << 12;

        int[] runs = new int[2 * SMALL];
        private int[] diagonal;                // which diagonal has the place; null = place number
        private int shift;
        private int free = 1;

        Diagonals of(int slots, boolean hash) {
            if (slots > KEPT) {
                return new Diagonals(slots, hash);
            }
            if (runs.length / 2 < slots) {
                runs = new int[2 * Math.min(KEPT, Math.max(slots, runs.length))];
            }
            if (hash) {
                if (diagonal == null || diagonal.length < runs.length / 2) {
                    diagonal = new int[runs.length / 2];
                }
                shift = Integer.numberOfLeadingZeros(slots) + 1;
            }
            return this;
        }

        Diagonals() {
        }

        private Diagonals(int slots, boolean hash) {
            runs = new int[Math.multiplyExact(2, slots)];
            diagonal = hash ? new int[slots] : null;
            shift = Integer.numberOfLeadingZeros(slots) + 1;
        }

        /** Reserves the next {@code n} numbers and returns the first of them. */
        int advance(int n) {
            if (free > Integer.MAX_VALUE - n) {
                Arrays.fill(runs, 0);
                free = 1;
            }
            final int at = free;
            free += n;
            return at;
        }

        /** The place of diagonal {@code d} for the query that counts from {@code zero}. */
        int slot(int d, int zero) {
            if (diagonal == null) {
                return d;
            }
            int s = d * 0x9E3779B9 >>> shift;
            while (runs[2 * s] >= zero && diagonal[s] != d) {
                s = (s + 1) & (-1 >>> shift);
            }
            diagonal[s] = d;
            return s;
        }
    }

    private static long[] codes(String s, int k) {
        final long mask = (1L << (2 * k)) - 1;
        final long[] out = new long[Math.max(0, s.length() - k + 1)];
        long kmer = 0;
        int valid = 0;
        for (int i = 0; i < s.length(); i++) {
            final int b = SequencesClustering.baseCode(s.charAt(i));
            valid = (b < 0) ? 0 : valid + 1;
            kmer = ((kmer << 2) | (b & 3)) & mask;
            if (i >= k - 1) {
                out[i - k + 1] = (valid >= k) ? kmer : -1;
            }
        }
        return out;
    }
}
