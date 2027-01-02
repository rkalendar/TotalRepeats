import java.lang.invoke.MethodHandles;
import java.lang.invoke.VarHandle;
import java.nio.ByteOrder;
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
 * <p>Nearly all k-mers that a long query shares with a container stand side by side in both. So
 * such a row of them is found by its first one, and the letters behind it are compared 32 at a time.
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
    /** With so many places of each k-mer a tandem array is compared first, see {@link #onDiagonals}. */
    private static final int FEW_PLACES = 4;
    /** Letters of a query that are read at a time. */
    private static final int STRETCH = 64;
    /** So many k-mers one after another are left out together if the container does not have what is common to them. */
    private static final int TOGETHER = 3;
    /** The lowest bits of what is known of a diagonal, see {@link Diagonals}; they hold k / 2 for every k up to 31. */
    private static final int GROWN_BITS = 4;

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

    /** Eight letters of a byte array, the first one in the highest bits. */
    private static final VarHandle EIGHT = MethodHandles.byteArrayViewVarHandle(long[].class, ByteOrder.BIG_ENDIAN);
    /** The same number in each of eight bytes. */
    private static final long ONES = 0x0101010101010101L;

    private final int k;
    private final int length;              // k-mer positions of the container
    private final long[] filter;           // a bit for every k-mer: most of those looked up are not here
    private final int filterShift;
    private final long[] near;             // the same for what TOGETHER k-mers one after another have in common
    private final int nearShift;
    /*
     * Every k-mer is at the first free slot of the table from its own one on: its code is in the upper half, and
     * what is known of its places in the lower one. Most k-mers have one place, and then this is the place + 1.
     * Others have -1 - their number. A slot is free where the lower half is 0.
     */
    private final long[] table;
    private final int shift;
    private final long[] kmer;             // the k-mers with a number, if a code is longer than half a slot; else null
    private final int[] from;              // from[n] .. from[n + 1] of place belong to the k-mer with number n
    private final int[] place;             // its first MAX_PLACES places in the container
    private final long[] letters;          // of the container, 32 in each, the first one in the highest bits; and one more
    /*
     * A bit for every place of the container, the highest one of the first word for the first place. It is set at
     * the first place of a k-mer if the next k-mer stands behind all places of this one, and nowhere else.
     */
    private final long[] goesOn;

    /*
     * Every loop is a method of its own: most containers are short, and Java compiles a short method much sooner.
     */
    SharedRuns(String container, int k) {
        this.k = k;
        this.letters = new long[container.length() / 32 + 2];
        final long[] code = codes(container, k, letters);
        this.length = code.length;
        final int bits = Math.max(4, Math.min(30, 33 - Integer.numberOfLeadingZeros(length + length / 3)));
        this.shift = 64 - bits;
        this.table = new long[1 << bits];
        final int[] number = new int[length], first = new int[length], count = new int[length];
        final int kmers = number(code, table, shift, number, first, count);
        this.goesOn = goesOn(number, first, count, kmers);

        final int filterBits = Math.max(6, Math.min(30, 36 - Integer.numberOfLeadingZeros(kmers)));
        this.filterShift = 64 - filterBits;
        this.filter = new long[1 << filterBits - 6];
        fill(filter, filterShift, code, first, kmers, 0, (1L << 2 * k) - 1);
        final int nearBits = Math.max(6, Math.min(filterBits, 2 * (k - TOGETHER + 1)));
        this.nearShift = 64 - nearBits;
        this.near = new long[1 << nearBits - 6];
        for (int t = 0; t < TOGETHER; t++) {
            fill(near, nearShift, code, first, kmers, 2 * t, (1L << 2 * (k - TOGETHER + 1)) - 1);
        }

        // The k-mers with several places get new numbers; all of them if the table cannot tell one from another.
        final boolean all = 2 * k > Integer.SIZE;
        final int[] known = new int[kmers];
        this.from = several(first, count, all ? 1 : 2, known);
        this.place = places(number, known, from);
        this.kmer = all ? new long[kmers] : null;
        for (int n = 0; all && n < kmers; n++) {
            kmer[n] = code[first[n]];
        }
        tell(table, code, first, known);
    }

    /**
     * Numbers the k-mers as they first occur, and counts their places. A tandem array holds the same k-mers
     * thousands of times; the places that are never looked at are not kept.
     *
     * @param code   the k-mer of every place, or -1
     * @param table  gets the numbers + 1
     * @param number gets the number of the k-mer at every place, -1 = none, or not kept
     * @param first  gets the first place of every k-mer
     * @param count  gets the number of its places
     * @return how many k-mers there are
     */
    private static int number(long[] code, long[] table, int shift, int[] number, int[] first, int[] count) {
        int kmers = 0;
        for (int p = 0; p < code.length; p++) {
            number[p] = -1;
            if (code[p] < 0) {
                continue;
            }
            int s = (int) (code[p] * GOLDEN >>> shift), n;
            while ((n = (int) table[s] - 1) >= 0 && code[first[n]] != code[p]) {
                s = s + 1 & table.length - 1;
            }
            if (n < 0) {
                n = kmers++;
                first[n] = p;
                table[s] = n + 1;
            }
            if (count[n] < MAX_PLACES) {
                count[n]++;
                number[p] = n;
            }
        }
        return kmers;
    }

    /** Sets a bit for a part of every k-mer. */
    private static void fill(long[] filter, int shift, long[] code, int[] first, int kmers, int right, long mask) {
        for (int n = 0; n < kmers; n++) {
            final int bit = (int) ((code[first[n]] >>> right & mask) * GOLDEN >>> shift);
            filter[bit >>> 6] |= 1L << bit;
        }
    }

    /**
     * Gives new numbers to the k-mers with at least so many places.
     *
     * @param known gets what the table is to tell of the places of every k-mer
     * @return where the places of each of these k-mers begin, and where the last ones end
     */
    private static int[] several(int[] first, int[] count, int least, int[] known) {
        final int[] from = new int[known.length + 1];
        int numbered = 0;
        for (int n = 0; n < known.length; n++) {
            if (count[n] >= least) {
                from[numbered + 1] = from[numbered] + count[n];
                known[n] = -1 - numbered++;
            } else {
                known[n] = first[n] + 1;
            }
        }
        return Arrays.copyOf(from, numbered + 1);
    }

    private static int[] places(int[] number, int[] known, int[] from) {
        final int[] place = new int[from[from.length - 1]], next = from.clone();
        for (int p = 0; p < number.length; p++) {
            final int n = number[p];
            if (n >= 0 && known[n] < 0) {
                place[next[-1 - known[n]]++] = p;
            }
        }
        return place;
    }

    /** Puts the k-mers and what is known of them in the place of their numbers. */
    private static void tell(long[] table, long[] code, int[] first, int[] known) {
        for (int s = 0; s < table.length; s++) {
            final int n = (int) table[s] - 1;
            if (n >= 0) {
                table[s] = code[first[n]] << Integer.SIZE | Integer.toUnsignedLong(known[n]);
            }
        }
    }

    /**
     * Where the next k-mer stands behind all places of a k-mer, and nowhere else, see {@link #goesOn}.
     *
     * @param number the k-mer of every place, or -1
     * @param first  the first place of every k-mer
     * @param count  the number of its places
     */
    private static long[] goesOn(int[] number, int[] first, int[] count, int kmers) {
        final int[] behind = new int[kmers];                     // the k-mer behind this one; -1 = not at all places the same
        for (int p = 0; p < number.length; p++) {
            final int n = number[p], next = (p + 1 < number.length) ? number[p + 1] : -1;
            if (n >= 0) {
                behind[n] = (first[n] == p || behind[n] == next) ? next : -1;
            }
        }
        final long[] goesOn = new long[number.length / 64 + 2];
        for (int n = 0; n < kmers; n++) {
            if (behind[n] >= 0 && count[behind[n]] == count[n]) {
                goesOn[first[n] >>> 6] |= Long.MIN_VALUE >>> first[n];
            }
        }
        return goesOn;
    }

    /** 1 if a filter may have this k-mer, otherwise 0. */
    private static long has(long[] filter, int shift, long code) {
        final int bit = (int) (code * GOLDEN >>> shift);
        return filter[bit >>> 6] >>> bit & 1;
    }

    private int slot(long code) {
        return (int) (code * GOLDEN >>> shift);
    }

    /** What is known of the places of a k-mer: the only one + 1, or -1 - its number; 0 if the container does not have it. */
    private int find(long code) {
        final long[] table = this.table;
        for (int s = slot(code);; s = s + 1 & table.length - 1) {
            final int known = (int) table[s];
            if (known == 0 || (int) (table[s] >>> Integer.SIZE) == (int) code && (kmer == null || kmer[-1 - known] == code)) {
                return known;
            }
        }
    }

    /**
     * How many k-mers behind a shared one are shared as well, each standing behind all places of the one before
     * it and nowhere else. So the whole row is on the diagonals of the first k-mer.
     *
     * @param known what is known of the places of this k-mer
     * @param next  the 32 letters behind it in the query
     */
    private int row(int known, long next) {
        final int p = (known > 0) ? known - 1 : place[from[-1 - known]], q = p + k;
        final long here = letters[q >>> 5] << 2 * q | letters[(q >>> 5) + 1] >>> 1 >>> ~(2 * q);
        final long on = goesOn[p >>> 6] << p | goesOn[(p >>> 6) + 1] >>> 1 >>> ~p;
        return Math.min(Long.numberOfLeadingZeros(here ^ next) >>> 1, Long.numberOfLeadingZeros(~on));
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
        // Parts with at most so many others between them may hold k-mers that are close enough. The parts
        // between are filled: every part is spread over those behind it, and what was spread is taken back.
        // No branch depends on the parts here: nearly every pair of blocks has others.
        final int length = partLength(positions), between = Math.min(KmerIndex.PARTS - 1, (MAX_GAP - 1) / length);
        final int a = Math.min(1, between), b = Math.min(2, between - a), c = Math.min(4, between - a - b), d = between - a - b - c;
        int wide = parts;
        wide |= wide << a;
        wide |= wide << b;
        wide |= wide << c;
        wide |= wide << d;
        wide &= wide >>> a;
        wide &= wide >>> b;
        wide &= wide >>> c;
        wide &= wide >>> d;
        final int groups = Integer.bitCount(wide & ~(wide << 1));
        return parts != 0 && Integer.bitCount(wide) * length + groups * (k - 1) >= bases;
    }

    /** Bases of {@code query}, given in the orientation of the container, that lie in shared runs. */
    int covered(String query) {
        return covered(query, 0, query.length(), false, KmerIndex.ALL_PARTS, 1, false);
    }

    /** Whether at least {@code bases} of the query lie in shared runs; stops as soon as that is certain. */
    boolean covers(String query, int bases) {
        return covers(query, 0, query.length(), false, bases);
    }

    /** {@link #covers(String, int)} for a part of a text, or for its reverse complement. */
    boolean covers(String text, int from, int length, boolean reverse, int bases) {
        return covers(text, from, length, reverse, KmerIndex.ALL_PARTS, bases);
    }

    /**
     * The same when it is known where the query has k-mers of the container: only in these parts, a bit for each.
     * They are the parts of the text as it stands, also when its reverse complement is the query.
     */
    boolean covers(String text, int from, int length, boolean reverse, int parts, int bases) {
        return covered(text, from, length, reverse, parts, bases, true) >= bases;
    }

    /**
     * Most queries share a few k-mers with the container and fail. They are left as soon as the
     * rest of the query is too short, or the k-mers stand too far apart to cover {@code enough}
     * bases even if they all were on one diagonal. For a container with very many diagonals the
     * k-mers are first looked up without their places, which are compared only after that test.
     * The parts of the query that have no k-mer of the container are not read.
     *
     * @param decide stop once {@code enough} bases are covered, or can no longer be. The bases
     *               returned then are at least, or fewer than, {@code enough} as well.
     */
    @SuppressWarnings("deprecation")                          // getBytes: one byte of every letter, and quick
    private int covered(String text, int offset, int length, boolean reverse, int parts, int enough, boolean decide) {
        final int positions = length - k + 1;
        if (positions <= 0 || parts == 0) {
            return 0;
        }
        final Scratch scratch = Scratch.OWN.get();
        final long[] windows = scratch.windows;
        final long mask = (1L << (2 * k)) - 1;
        int[] at = scratch.at, found = scratch.found, more = scratch.more;       // the k-mers that the container has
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
        // The parts in the order of the query. The last ones are shorter, or the first ones of a reverse complement.
        final int partLength = partLength(positions), shift0 = reverse ? positions - KmerIndex.PARTS * partLength : 0;
        int left = reverse ? Integer.reverse(parts) >>> Integer.SIZE - KmerIndex.PARTS : parts;
        final int reach = Math.min(positions, shift0 + (Integer.SIZE - Integer.numberOfLeadingZeros(left)) * partLength) + k - 1;
        int stop = 0;                                            // the letters before it are to be read
        scratch.gap = -1;
        for (int e = 0;;) {
            if (e >= stop) {
                if (left == 0) {
                    break;
                }
                final int part = Integer.numberOfTrailingZeros(left);
                final int behind = part + Integer.numberOfTrailingZeros(~(left >>> part));
                left &= -1 << behind;
                stop = Math.min(positions, shift0 + behind * partLength) + k - 1;
                if (shift0 + part * partLength > e) {
                    e = shift0 + part * partLength;
                    scratch.gap = e - 1;
                }
            }
            if (decide) {
                final int i0 = Math.max(scratch.gap + 1, e - k + 1);     // the next k-mer is here or later
                final int most = (first >= 0 && i0 - last <= MAX_GAP) ? closed + reach - first
                        : closed + span(first, last) + reach - i0;
                if (most < enough) {
                    return 0;
                }
                if (atOnce && Cover.isDecided(cover.covered, i0, reach, enough, k)) {
                    return cover.covered;
                }
            }
            final int n = Math.min(STRETCH, stop - e);
            final int p = reverse ? offset + length - e - n : offset + e;
            text.getBytes(p, p + n, scratch.letters, 0);
            long passed = passing(scratch, e, n, reverse);
            if (hits + STRETCH > at.length) {
                at = scratch.at = Arrays.copyOf(at, 2 * at.length);
                found = scratch.found = Arrays.copyOf(found, 2 * found.length);
                more = scratch.more = Arrays.copyOf(more, 2 * more.length);
            }
            final int w = n - 1 >>> 3;                           // the two halves of the stretch
            final long front = (w < 4) ? windows[w] << 16 * (3 - w) : windows[3], back = (w < 4) ? 0 : windows[w] << 16 * (7 - w);
            while (passed != 0) {
                final int t = Long.numberOfLeadingZeros(passed), i = e + t - k + 1;
                final int known = find(windows[t >>> 3] >>> 14 - 2 * (t & 7) & mask);
                if (known == 0) {
                    passed ^= Long.MIN_VALUE >>> t;
                    continue;
                }
                final long next = (t < 31) ? front << 2 * (t + 1) | back >>> 62 - 2 * t : back << 2 * (t - 31);
                final int row = Math.min(row(known, next), Long.numberOfLeadingZeros(~(passed << t << 1)));
                passed &= -1L >>> t >>> row >>> 1;               // these are not looked up
                if (first < 0 || i - last > MAX_GAP) {
                    closed += span(first, last);
                    first = i;
                }
                last = i + row;
                at[hits] = i;
                more[hits] = row;
                found[hits++] = known;
                places += (known > 0) ? 1 : from[-known] - from[-1 - known];
            }
            e += n;
            if (atOnce) {
                cover.add(this, at, found, more, hits, MAX_PLACES, reach, enough, true);
                hits = 0;
            }
        }
        if (atOnce) {
            return cover.covered;
        }
        if (closed + span(first, last) < enough) {
            return 0;
        }
        return onDiagonals(scratch, hits, places, positions, reach, enough, decide);
    }

    /**
     * Goes through the next {@code n} letters of a query, the first of which is letter {@code e}, and
     * tells at which of them a k-mer ends that passes the filters.
     *
     * <p>This is a method of its own for the sake of short sequences. Java compiles {@link #covered(String,
     * int, int, boolean, int, int, boolean)} several times, as queries of a new kind come, and ran this loop
     * interpreted meanwhile; alone it is compiled soon and once.
     *
     * @return a bit for each of the letters, the highest one for the first letter
     */
    private long passing(Scratch scratch, int e, int n, boolean reverse) {
        final byte[] letters = scratch.letters;
        final long[] windows = scratch.windows;
        final int k = this.k;
        int from = scratch.gap + k - e;                          // no k-mer ends at a letter before this one
        long window = scratch.window, ends = -1L << STRETCH - n & from(from);
        for (int g = 0; g < n; g += 8) {
            if (g + 8 <= n) {
                final long x = (long) EIGHT.get(letters, reverse ? n - 8 - g : g);
                final long two = x >>> 1 & 3 * ONES, low = two & ONES, high = two >>> 1 & ONES;      // a 0, c 1, t 2, g 3
                // Codes of letters that are all bases, a byte each, are moved together.
                if ((x | 0x20 * ONES) == 'a' * ONES + 2 * low + 19 * high - 15 * (low & high)) {
                    long codes = two ^ high;
                    codes = reverse ? Long.reverseBytes(codes) ^ 3 * ONES : codes;
                    codes = (codes | codes >>> 6) & 0x000F000F000F000FL;
                    codes = (codes | codes >>> 12) & 0x000000FF000000FFL;
                    window = window << 16 | (codes | codes >>> 24) & 0xFFFF;
                    windows[g >>> 3] = window;
                    continue;
                }
            }
            // The last letters, or some that are not all bases.
            final byte[] base = reverse ? REVERSE : FORWARD;
            final int end = Math.min(n, g + 8);
            for (int t = g; t < end; t++) {
                final int b = base[letters[reverse ? n - 1 - t : t] & 0xff];
                window = window << 2 | (b & 3);
                if (b < 0) {
                    from = t + k;
                    ends &= ~from(t) | from(from);
                }
            }
            windows[g >>> 3] = window << 2 * (g + 8 - end);
        }
        scratch.window = window;
        scratch.gap = from - k + e;

        // Whether a k-mer passes cannot be predicted, so no branch depends on that.
        final long[] near = this.near, filter = this.filter;
        final int nearShift = this.nearShift, filterShift = this.filterShift;
        final long nearMask = (1L << 2 * (k - TOGETHER + 1)) - 1, mask = (1L << (2 * k)) - 1;
        long some = 0, passed = 0;
        for (int t = 0; t < n; t += TOGETHER) {
            some |= -has(near, nearShift, windows[t >>> 3] >>> 14 - 2 * (t & 7) & nearMask) & ~from(TOGETHER) >>> t;
        }
        for (some &= ends; some != 0;) {
            final int t = Long.numberOfLeadingZeros(some);
            some ^= Long.MIN_VALUE >>> t;
            passed |= has(filter, filterShift, windows[t >>> 3] >>> 14 - 2 * (t & 7) & mask) << 63 - t;
        }
        return passed;
    }

    /** The bits of the letters of a stretch from this one on. */
    private static long from(int letter) {
        return (letter >= STRETCH) ? 0 : -1L >>> Math.max(0, letter);
    }

    /** Bases from the first to the last k-mer of a group; a lone k-mer may be chance. */
    private int span(int first, int last) {
        return (last - first >= k / 2) ? last - first + k : 0;
    }

    /**
     * The bases in shared runs, from the k-mers in {@code scratch} and their places.
     *
     * <p>A tandem array has most of its k-mers at very many places, all over a table that is larger than the
     * cache. The first few places of each are enough for most arrays that belong together: a k-mer and the next
     * one have them in the same copies of the unit. What these places cover, all of them cover.
     */
    private int onDiagonals(Scratch scratch, int hits, long places, int positions, int reach, int enough, boolean decide) {
        final int[] at = scratch.at, found = scratch.found, more = scratch.more;
        final Cover cover = scratch.cover;
        cover.start(scratch.diagonals(places, this.length + positions), positions);
        final boolean fewFirst = decide && places > 2L * FEW_PLACES * hits;
        if (fewFirst) {
            cover.add(this, at, found, more, hits, FEW_PLACES, reach, enough, true);
        }
        if (!fewFirst || cover.covered < enough) {
            cover.start(cover.diagonals, positions);
            cover.add(this, at, found, more, hits, MAX_PLACES, reach, enough, decide);
        }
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

        /**
         * Whether enough bases are covered, or can no longer be when the next k-mer is at i or later, and
         * the last one ends before {@code end}.
         */
        static boolean isDecided(int covered, int i, int end, int enough, int k) {
            final int back = MAX_GAP + k / 2;                    // a stretch starts at most this far back
            return covered >= enough || covered + end - Math.max(0, i - back) < enough;
        }

        /**
         * The next k-mers of the query.
         * All of them are taken in one loop on local variables; with a call for each it was three times slower.
         *
         * @param at    where they are
         * @param found what is known of their places in the container
         * @param more  so many k-mers behind each of them are shared on the same diagonals
         * @param most  places of a k-mer that are looked at, the first ones
         */
        void add(SharedRuns runs, int[] at, int[] found, int[] more, int hits, int most, int reach, int enough, boolean decide) {
            final Diagonals diagonals = this.diagonals;
            final int[] from = runs.from, place = runs.place, table = diagonals.runs;
            final int k = runs.k, half = k / 2, zero = this.zero, positions = this.positions;
            int[] start = this.start, end = this.end;
            int stretches = this.stretches, covered = this.covered;
            // The last stretch, which most k-mers make longer. It is before all of them while there is none.
            int top = (stretches > 0) ? start[stretches - 1] : -1, topEnd = (stretches > 0) ? end[stretches - 1] : -1;
            for (int h = 0; h < hits; h++) {
                final int i = at[h], last = i + more[h], behind = last + k, known = found[h];
                if (decide && (h & 15) == 15 && isDecided(covered, i, reach, enough, k)) {
                    break;
                }
                int left = behind;                               // where the stretch that ends here starts
                int p = known - 1, t = 0, stop = 0;
                if (known < 0) {
                    t = from[-1 - known];
                    stop = Math.min(from[-known], t + most);
                    p = place[t++];
                }
                for (;;) {
                    final int d = diagonals.slot(p - i + positions, zero);
                    int step = (zero + i << GROWN_BITS | half) - table[d] >>> GROWN_BITS;     // from the last k-mer on the diagonal
                    int grown = table[d] & (1 << GROWN_BITS) - 1, begun = (grown == half) ? i - step : i - step - grown;
                    if (step > MAX_GAP) {                        // or there is none, or it is of an earlier query
                        step = 0;
                        grown = 0;
                        begun = i;
                    }
                    grown = Math.min(half, grown + step + last - i);
                    table[d] = zero + last << GROWN_BITS | grown;
                    if (grown == half) {                         // a lone k-mer may be chance
                        left = Math.min(left, begun);
                    }
                    if (t >= stop) {
                        break;
                    }
                    p = place[t++];
                }
                if (left < behind) {
                    if (left >= top && left <= topEnd) {
                        covered += behind - topEnd;
                        topEnd = behind;
                        continue;
                    }
                    if (stretches > 0) {
                        end[stretches - 1] = topEnd;
                    }
                    covered += behind - left;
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
                    start[stretches] = top = left;
                    end[stretches++] = topEnd = behind;
                }
            }
            if (stretches > 0) {
                end[stretches - 1] = topEnd;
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

        int[] at = new int[1 << 10], found = new int[1 << 10], more = new int[1 << 10];
        final byte[] letters = new byte[STRETCH];
        final long[] windows = new long[STRETCH / 8];            // 32 letters, up to every eighth one of the stretch; enough for k up to 25
        long window;                                             // the last 32 letters read
        int gap;                                                 // the last letter that is no base, or is not read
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
                found = new int[1 << 10];
                more = new int[1 << 10];
            }
        }
    }

    /**
     * The last shared k-mer on every diagonal, and how far the current run has come there, in one number. Once
     * the run has come k / 2 letters, all from its start to here is counted already, and no more is kept of it.
     *
     * <p>A tandem array shares k-mers with another one on very many diagonals, so the k-mers are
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

        int[] runs = new int[SMALL];           // the last k-mer, and in the lowest GROWN_BITS how far the run has come, k / 2 at most
        private int[] diagonal;                // which diagonal has the place; null = place number
        private int shift;
        private int free = MAX_GAP + 1;        // a place without a k-mer is too far behind for a run

        Diagonals of(int slots, boolean hash) {
            if (slots > KEPT) {
                return new Diagonals(slots, hash);
            }
            if (runs.length < slots) {
                runs = new int[Math.min(KEPT, Math.max(slots, 2 * runs.length))];
                free = MAX_GAP + 1;
            }
            if (hash) {
                if (diagonal == null || diagonal.length < runs.length) {
                    diagonal = new int[runs.length];
                }
                shift = Integer.numberOfLeadingZeros(slots) + 1;
            }
            return this;
        }

        Diagonals() {
        }

        private Diagonals(int slots, boolean hash) {
            runs = new int[slots];
            diagonal = hash ? new int[slots] : null;
            shift = Integer.numberOfLeadingZeros(slots) + 1;
        }

        /** Reserves the next {@code n} numbers and returns the first of them. */
        int advance(int n) {
            if (free > (1 << Integer.SIZE - GROWN_BITS) - n) {
                Arrays.fill(runs, 0);
                free = MAX_GAP + 1;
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
            while (runs[s] >>> GROWN_BITS >= zero && diagonal[s] != d) {
                s = (s + 1) & (-1 >>> shift);
            }
            diagonal[s] = d;
            return s;
        }
    }

    /** The k-mers of a text, -1 = there is none. Its letters are put into the array, 32 in each. */
    private static long[] codes(String s, int k, long[] letters) {
        final long mask = (1L << (2 * k)) - 1;
        final long[] out = new long[Math.max(0, s.length() - k + 1)];
        long kmer = 0;
        int valid = 0;
        for (int i = 0; i < s.length(); i++) {
            final int b = SequencesClustering.baseCode(s.charAt(i));
            valid = (b < 0) ? 0 : valid + 1;
            kmer = ((kmer << 2) | (b & 3)) & mask;
            letters[i >>> 5] |= (b & 3L) << 62 - 2 * (i & 31);
            if (i >= k - 1) {
                out[i - k + 1] = (valid >= k) ? kmer : -1;
            }
        }
        return out;
    }
}
