import java.util.Random;

/** Extensions without gaps of many seeds at a time against the definition, pair by pair. */
final class UngappedExtensionsTest {

    private UngappedExtensionsTest() {
    }

    static void run() {
        TestRunner.suite("UngappedExtensions");
        byHand();
        random();
    }

    private static void byHand() {
        UngappedExtensions u = new UngappedExtensions(16);
        u.set(0, 0, 0);                                        // equal all along
        u.set(1, 0x5555555555555540L, 0x5555555555555555L);    // three equal pairs, then transversions only
        u.set(2, 0x5555555555555580L, 0x3FFFFFFFFFFFFFFFL);    // a transition first; one equal pair on the left
        u.calculate(3);
        TestRunner.eq("equal bases", "160 32 160 true 120 true", text(u, 0));
        TestRunner.eq("the end after six transversions", "15 3 -27 false 0 false", text(u, 1));
        TestRunner.eq("one after a transition", "15 3 -23 false 5 false", text(u, 2));
    }

    private static String text(UngappedExtensions u, int i) {
        return u.best(i) + " " + u.bestAt(i) + " " + u.score(i) + " " + u.isOpenRight(i) + " " + u.gain(i) + " " + u.isOpenLeft(i);
    }

    /** From unrelated to nearly equal sequences; the number of seeds is not always a multiple of eight. */
    private static void random() {
        Random rnd = new Random(8);
        UngappedExtensions u = new UngappedExtensions(512);
        int bad = 0;
        int open = 0;
        int ended = 0;
        for (int round = 0; round < 60; round++) {
            int n = (round == 0) ? 512 : 1 + rnd.nextInt(512);
            long[] right = new long[n];
            long[] left = new long[n];
            for (int i = 0; i < n; i++) {
                double unlike = rnd.nextDouble() * 0.9;
                right[i] = pairs(rnd, unlike) & ~0x3FL;        // a seed begins with three equal pairs
                left[i] = pairs(rnd, unlike);
                u.set(i, right[i], left[i]);
            }
            u.calculate(n);
            for (int i = 0; i < n; i++) {
                int[] r = extend(right[i], 0, 1, UngappedExtensions.RIGHT);
                int[] l = extend(left[i], 31, -1, UngappedExtensions.LEFT);
                boolean same = u.best(i) == r[0] && u.bestAt(i) == r[1] && u.score(i) == r[2] && u.isOpenRight(i) == (r[3] == 1)
                        && u.gain(i) == l[0] && u.isOpenLeft(i) == (l[3] == 1);
                bad += same ? 0 : 1;
                open += r[3];
                ended += 1 - r[3];
            }
        }
        TestRunner.eq("the same as pair by pair", 0, bad);
        TestRunner.ok("of both kinds: " + open + " go on, " + ended + " end", open > 1000 && ended > 1000);
    }

    private static long pairs(Random rnd, double unlike) {
        long x = 0;
        for (int i = 0; i < 32; i++) {
            x = x << 2 | (rnd.nextDouble() < unlike ? 1 + rnd.nextInt(3) : 0);
        }
        return x;
    }

    /** Best score, after how many pairs, last score, and 1 if it goes on after n pairs. */
    private static int[] extend(long x, int first, int step, int n) {
        int score = 0;
        int best = 0;
        int bestAt = 0;
        for (int i = 0; i < n; i++) {
            int z = (int) (x >>> 2 * (first + step * i)) & 3;
            score += z == 0 ? 5 : z == 2 ? -3 : -7;
            if (score > best) {
                best = score;
                bestAt = i + 1;
            } else if (score < best - 35) {
                return new int[]{best, bestAt, score, 0};
            }
        }
        return new int[]{best, bestAt, score, 1};
    }
}
