import java.util.Arrays;

/**
 * Extensions without gaps of many seeds of {@link FamilySearch} at a time. Nearly all seeds are there by
 * chance, and their scores fall {@link #DROP} below the best after some 20 to 30 pairs. So each is extended
 * by {@link #RIGHT} pairs to the right and {@link #LEFT} to the left, and only those that have not
 * ended by then are left to others.
 *
 * <p>Scores are 5 for equal bases, -3 for a transition and -7 for a transversion. A long holds a byte of
 * each of eight seeds, and the loops over longs have no branches, so the compiler makes vector code of them.
 */
final class UngappedExtensions {

    static final int RIGHT = 32;
    static final int LEFT = 24;
    private static final int DROP = FamilySearch.UNGAPPED_DROP;
    private static final int KNOWN = 3;              // the first pairs of a seed, which are always equal

    private static final long ONE = 0x0101010101010101L;
    private static final long HIGH = 0x80 * ONE;
    private static final long LOW = 0x7F * ONE;

    private final long[] right;                      // the differences of the bases, two bits for each pair
    private final long[] left;
    private final long[][] pairs;                    // byte b of eight seeds
    private final long[] next;
    private final long[] below;                      // how far the score is below the best one
    private final long[] belowRight;
    private final long[] best;
    private final long[] bestAt;
    private final long[] openRight;                  // 7F while the extension goes on
    private final long[] gain;
    private final long[] openLeft;

    /** @param capacity the number of seeds, a multiple of 8 */
    UngappedExtensions(int capacity) {
        final int words = capacity / 8;
        right = new long[capacity];
        left = new long[capacity];
        pairs = new long[8][words];
        next = new long[words];
        below = new long[words];
        belowRight = new long[words];
        best = new long[words];
        bestAt = new long[words];
        openRight = new long[words];
        gain = new long[words];
        openLeft = new long[words];
    }

    /**
     * Seed i: the packed bases of both sequences combined by exclusive or, the 32 from the seed on and
     * the 32 before it, the first lowest.
     */
    void set(int i, long fromSeed, long beforeSeed) {
        right[i] = fromSeed;
        left[i] = beforeSeed;
    }

    /** Extends the seeds 0 to n - 1. */
    void calculate(int n) {
        final int words = n + 7 >> 3;
        Arrays.fill(right, n, 8 * words, 0);
        Arrays.fill(left, n, 8 * words, 0);

        transpose(right, words);
        Arrays.fill(below, 0, words, 0);
        Arrays.fill(best, 0, words, 5 * KNOWN * ONE);
        Arrays.fill(bestAt, 0, words, KNOWN * ONE);
        Arrays.fill(openRight, 0, words, LOW);
        for (int i = KNOWN; i < RIGHT; i++) {
            add(next, pairs[i >> 2], 2 * (i & 3), below, openRight, words);
            best(next, below, best, words);
            place(next, bestAt, (i + 1) * ONE, words);
            end(next, below, openRight, words);
        }
        System.arraycopy(below, 0, belowRight, 0, words);

        transpose(left, words);
        Arrays.fill(below, 0, words, 0);
        Arrays.fill(gain, 0, words, 0);
        Arrays.fill(openLeft, 0, words, LOW);
        for (int i = 31; i > 31 - LEFT; i--) {
            add(next, pairs[i >> 2], 2 * (i & 3), below, openLeft, words);
            best(next, below, gain, words);
            end(next, below, openLeft, words);
        }
    }

    /** Whether the extension of seed i to the right goes on after {@link #RIGHT} pairs. */
    boolean isOpenRight(int i) {
        return at(openRight, i) != 0;
    }

    /** The best score to the right, */
    int best(int i) {
        return at(best, i);
    }

    /** after how many pairs it is first reached, */
    int bestAt(int i) {
        return at(bestAt, i);
    }

    /** and the last score. */
    int score(int i) {
        return at(best, i) - at(belowRight, i);
    }

    /** Whether the extension to the left goes on after {@link #LEFT} pairs. */
    boolean isOpenLeft(int i) {
        return at(openLeft, i) != 0;
    }

    /** What the pairs on the left add to the best score. */
    int gain(int i) {
        return at(gain, i);
    }

    private static int at(long[] words, int i) {
        return (int) (words[i >> 3] >>> 8 * (i & 7)) & 0xFF;
    }

    /** Byte b of eight seeds to one word of {@code pairs[b]}. */
    private void transpose(long[] x, int words) {
        for (int w = 0; w < words; w++) {
            for (int b = 0; b < 8; b++) {
                pairs[b][w] = x[8 * w + b];
            }
        }
        for (int b = 0; b < 4; b++) {
            swap(pairs[b], pairs[b + 4], 32, 0xFFFFFFFFL, words);
        }
        for (int b = 0; b < 8; b++) {
            if ((b & 2) == 0) {
                swap(pairs[b], pairs[b + 2], 16, 0x0000FFFF0000FFFFL, words);
            }
        }
        for (int b = 0; b < 8; b += 2) {
            swap(pairs[b], pairs[b + 1], 8, 0x00FF00FF00FF00FFL, words);
        }
    }

    private static void swap(long[] a, long[] b, int shift, long mask, int words) {
        for (int w = 0; w < words; w++) {
            final long z = (a[w] >>> shift ^ b[w]) & mask;
            b[w] ^= z;
            a[w] ^= z << shift;
        }
    }

    // The steps of a pair, each in a loop of its own: in one they would not be vectorised.

    /** How far the score is below the best one with the next pair; the eighth bit is set unless it is above. */
    private static void add(long[] next, long[] pairs, int shift, long[] below, long[] open, int words) {
        for (int w = 0; w < words; w++) {
            final long z = pairs[w] >>> shift;
            final long equal = ~(z | z >>> 1) & ONE;
            next[w] = (below[w] | HIGH) + (3 * ONE + ((z & ONE) << 2) & open[w]) - (equal << 3 & open[w]);
        }
    }

    private static void best(long[] next, long[] below, long[] best, int words) {
        for (int w = 0; w < words; w++) {
            final long z = ~next[w] & HIGH;
            final long above = z - (z >>> 7);
            best[w] += (5 * ONE & above) - (below[w] & above);          // only an equal pair gets above it
        }
    }

    private static void place(long[] next, long[] bestAt, long place, int words) {
        for (int w = 0; w < words; w++) {
            final long z = ~next[w] & HIGH;
            final long above = z - (z >>> 7);
            bestAt[w] ^= (bestAt[w] ^ place) & above;
        }
    }

    private static void end(long[] next, long[] below, long[] open, int words) {
        for (int w = 0; w < words; w++) {
            final long z = next[w] & HIGH;
            final long now = next[w] & z - (z >>> 7);
            final long far = now + (0x7F - DROP) * ONE & HIGH;
            below[w] = now;
            open[w] &= ~(far - (far >>> 7));
        }
    }
}
