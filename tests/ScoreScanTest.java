import java.io.ByteArrayOutputStream;
import java.nio.charset.StandardCharsets;
import java.util.Arrays;
import java.util.Random;

/**
 * The scans that leave out most cells against a plain calculation of all of them, which has one matrix for each
 * state: the score, which of equal alignments is taken, its way, and that no bound is too low.
 */
final class ScoreScanTest {

    private static final int NONE = -1_000_000_000;

    private ScoreScanTest() {
    }

    static void run() {
        TestRunner.suite("ScoreScan");
        scores();
        partTwice();
        ways();
        longWays();
        gains();
        starts();
    }

    /** Related pairs of all kinds: with flanks, long seeds, few letters, tandem repeats and unknown bases. */
    private static byte[][] pair(Random rnd) {
        int kind = rnd.nextInt(3);
        byte[] core = bases(rnd, 1 + rnd.nextInt(150), kind);
        byte[] q = join(bases(rnd, rnd.nextInt(40), kind),
                mutate(rnd, core, rnd.nextDouble() * 0.3, rnd.nextDouble() * 0.1, 1 + rnd.nextInt(20)),
                bases(rnd, rnd.nextInt(60), kind), new byte[]{1});
        byte[] s = join(bases(rnd, rnd.nextInt(rnd.nextInt(3) == 0 ? 2500 : 60), kind), core,
                bases(rnd, rnd.nextInt(rnd.nextInt(3) == 0 ? 2500 : 60), kind));
        for (byte[] x : new byte[][]{q, s}) {
            if (rnd.nextInt(5) == 0) {
                x[rnd.nextInt(x.length)] = 4;
            }
        }
        return (rnd.nextInt(4) == 0) ? new byte[][]{s, q} : new byte[][]{q, s};
    }

    private static void scores() {
        Random rnd = new Random(41);
        int local = 0;
        int lower = 0;
        int corner = 0;
        int known = 0;
        int about = 0;
        long part = 0;
        long all = 0;
        for (int t = 0; t < 800; t++) {
            byte[][] p = pair(rnd);
            int[] best = plain(p[0], p[1], true);
            if (best[0] > 0) {
                int least = rnd.nextBoolean() ? best[0] : Math.max(1, best[0] - rnd.nextInt(60));
                local += Arrays.equals(best, ScoreScan.local(p[0], p[1], least)) ? 0 : 1;
            }
            int more = best[0] + 1 + rnd.nextInt(30);
            lower += (ScoreScan.local(p[0], p[1], more)[0] < more) ? 0 : 1;

            best = plain(p[0], p[1], false);
            corner += Arrays.equals(best, ScoreScan.corner(p[0], p[1])) ? 0 : 1;
            known += best[0] == 0 || Arrays.equals(best, ScoreScan.corner(p[0], p[1], best[0])) ? 0 : 1;
            int score = ScoreScan.cornerAbout(p[0], p[1], 60);
            about += (score <= best[0]) ? 0 : 1;
            part += score;
            all += best[0];
        }
        TestRunner.eq("800 pairs: the best local alignment, the first of equal ones", 0, local);
        TestRunner.eq("a score that none reaches is not returned", 0, lower);
        TestRunner.eq("the best one from the corner on", 0, corner);
        TestRunner.eq("  also when its score is known", 0, known);
        TestRunner.eq("one that is followed for a while is not better", 0, about);
        TestRunner.ok("  and seldom worse: " + part + " of " + all, part > 0.85 * all);
    }

    /**
     * The copy has a short part of the seed twice, far apart, with the bases before it at the first and those behind it
     * at the second place. So the second alignment begins where the scores of the first one may still stand.
     */
    private static void partTwice() {
        Random rnd = new Random(46);
        int bad = 0;
        for (int t = 0; t < 2500; t++) {
            byte[] before = bases(rnd, 40 + rnd.nextInt(70), 0);
            byte[] part = bases(rnd, rnd.nextInt(12), 0);
            byte[] behind = bases(rnd, before.length + rnd.nextInt(20), 0);
            byte[] q = join(before, part, bases(rnd, 80 + rnd.nextInt(220), 0), part, behind);
            byte[] s = join(before, part, behind);
            int[] best = plain(q, s, true);
            bad += Arrays.equals(best, ScoreScan.local(q, s, best[0] - rnd.nextInt(best[0]))) ? 0 : 1;
        }
        TestRunner.eq("no score of one alignment gets into another", 0, bad);
    }

    /** The way is the one that the calculation of all cells gives, from whatever score it starts. */
    private static void ways() {
        Random rnd = new Random(42);
        int path = 0;
        int from = 0;
        for (int t = 0; t < 700; t++) {
            byte[][] p = pair(rnd);
            int[] r = way(rnd, p[0], p[1]);
            path += r[0];
            from += r[1];
        }
        TestRunner.eq("the way of 700 best alignments", 0, path);
        TestRunner.eq("  also when only a lower score is known", 0, from);
        FamilyAligner.Ops ops = new FamilyAligner.Ops();
        ops.add(FamilyAligner.DELETE);
        ScoreScan.path(new byte[]{0, 1}, new byte[]{0, 1, 2, 3}, 2 * 2 - 9, ops);
        ScoreScan.pathFrom(new byte[]{0, 1, 2, 3}, new byte[]{2, 3}, 2 * 2 - 9, ops);
        TestRunner.eq("ways are put behind what is there", "D" + "MMDD" + "IIMM",
                new String(ops.toArray(), StandardCharsets.US_ASCII));
    }

    /** With so many cells that they take several blocks. */
    private static void longWays() {
        Random rnd = new Random(43);
        int bad = 0;
        for (int t = 0; t < 8; t++) {
            byte[] s = bases(rnd, 1200 + rnd.nextInt(600), 0);
            byte[] q = (t < 4) ? bases(rnd, 1000 + rnd.nextInt(800), 0)
                    : mutate(rnd, join(Arrays.copyOf(s, 500), Arrays.copyOfRange(s, 900, s.length)), 0.2, 0.05, 30);
            int[] r = way(rnd, q, s);
            bad += r[0] + r[1];
        }
        TestRunner.eq("long ones, unrelated or with a long gap", 0, bad);
    }

    private static int[] way(Random rnd, byte[] q, byte[] s) {
        int score = all(q, s);
        FamilyAligner.Ops right = new FamilyAligner.Ops();
        FamilyAligner.trace(q, 0, q.length, s, 0, s.length, true, Integer.MIN_VALUE / 2, right);
        FamilyAligner.Ops a = new FamilyAligner.Ops();
        ScoreScan.path(q, s, score, a);
        FamilyAligner.Ops b = new FamilyAligner.Ops();
        ScoreScan.pathFrom(q, s, score - rnd.nextInt(300), b);
        return new int[]{
            Arrays.equals(right.toArray(), a.toArray()) && FamilyAligner.score(q, 0, s, 0, a.toArray()) == score ? 0 : 1,
            Arrays.equals(right.toArray(), b.toArray()) ? 0 : 1};
    }

    /** Backwards over all cells: what an alignment really gains from each, in the better of its states. */
    private static void gains() {
        Random rnd = new Random(44);
        int bad = 0;
        for (int t = 0; t < 200; t++) {
            byte[][] p = pair(rnd);
            byte[] q = Arrays.copyOf(p[0], Math.min(p[0].length, 300));
            byte[] s = Arrays.copyOf(p[1], Math.min(p[1].length, 300));
            bad += tooLow(q, s, true) + tooLow(q, s, false);
        }
        TestRunner.eq("no alignment gains more than the bound", 0, bad);
        ScoreScan.Gains g = new ScoreScan.Gains(bases(rnd, 2000, 0), bases(rnd, 2000, 0), true);
        TestRunner.ok("which is low for unrelated sequences: " + g.most(0, 0) + " of 4000", g.most(0, 0) < 1000);
    }

    private static int tooLow(byte[] q, byte[] s, boolean anyEnd) {
        int n = q.length;
        int m = s.length;
        ScoreScan.Gains g = new ScoreScan.Gains(q, s, anyEnd);
        int[][] gain = new int[n + 2][m + 2];
        int[][] ins = new int[n + 2][m + 2];     // when a gap is open
        int[][] del = new int[n + 2][m + 2];
        for (int[][] x : new int[][][]{gain, ins, del}) {
            for (int[] y : x) {
                Arrays.fill(y, NONE);
            }
        }
        int bad = 0;
        for (int i = n; i >= 0; i--) {
            for (int j = m; j >= 0; j--) {
                int end = (anyEnd || i == n && j == m) ? 0 : NONE;
                int pair = (i < n && j < m) ? gain[i + 1][j + 1] + score(q[i], s[j]) : NONE;
                gain[i][j] = Math.max(Math.max(end, pair), Math.max(ins[i + 1][j], del[i][j + 1]) - 7);
                ins[i][j] = Math.max(gain[i][j], ins[i + 1][j] - 2);
                del[i][j] = Math.max(gain[i][j], del[i][j + 1] - 2);
                bad += (Math.max(ins[i][j], del[i][j]) <= g.most(i, j)) ? 0 : 1;
            }
        }
        return bad;
    }

    /** No place is passed over from where an alignment could gain the score. */
    private static void starts() {
        Random rnd = new Random(45);
        int bad = 0;
        int jumps = 0;
        for (int t = 0; t < 150; t++) {
            byte[][] p = pair(rnd);
            int n = p[0].length;
            int m = p[1].length;
            ScoreScan.Gains g = new ScoreScan.Gains(p[0], p[1], true);
            int score = 1 + rnd.nextInt(2 * Math.min(n, m));
            int ahead = ScoreScan.Gains.AT_ONCE;
            for (int k = 2; k <= n + m; k += ahead) {
                int next = g.nextStart(k, score);
                jumps += (next > k) ? 1 : 0;
                for (int d = k; d < next && d <= n + m; d++) {
                    bad += count(g, n, m, d, score, m + 1, -1);
                }
                k = next;
                int first = g.firstStart(k, score, ahead);
                int last = g.lastStart(k, score, first);
                for (int d = k; d < k + ahead && d <= n + m; d++) {
                    bad += count(g, n, m, d, score, first, last);
                }
            }
        }
        TestRunner.eq("no start of an alignment is passed over", 0, bad);
        TestRunner.ok("though many antidiagonals are: " + jumps, jumps > 150);
    }

    /** The places of an antidiagonal outside of first to last from where the score may be gained. */
    private static int count(ScoreScan.Gains g, int n, int m, int k, int score, int first, int last) {
        int r = 0;
        for (int j = Math.max(0, k - n); j <= Math.min(m, k); j++) {
            r += ((j < first || j > last) && g.most(k - j, j) >= score) ? 1 : 0;
        }
        return r;
    }

    // ── All cells ───────────────────────────────────────────────────────────────

    /** {score, copy end, seed end}, of equal ones the first by copy end, then by seed end. */
    static int[] plain(byte[] q, byte[] s, boolean local) {
        int[][] h = cells(q, s, local);
        int[] best = new int[3];
        for (int i = 0; i <= q.length; i++) {
            for (int j = 0; j <= s.length; j++) {
                if (h[i][j] > best[0]) {
                    best = new int[]{h[i][j], i, j};
                }
            }
        }
        return best;
    }

    private static int all(byte[] q, byte[] s) {
        return cells(q, s, false)[q.length][s.length];
    }

    private static int[][] cells(byte[] q, byte[] s, boolean local) {
        int[][] h = new int[q.length + 1][s.length + 1];
        int[] ins = new int[s.length + 1];
        Arrays.fill(ins, NONE);
        for (int i = 0; i <= q.length; i++) {
            int del = NONE;
            for (int j = 0; j <= s.length; j++) {
                int x = (i == 0 && j == 0 || local) ? 0 : NONE;
                if (i > 0) {
                    ins[j] = Math.max(h[i - 1][j] - 7, ins[j] - 2);
                    x = Math.max(x, ins[j]);
                }
                if (j > 0) {
                    del = Math.max(h[i][j - 1] - 7, del - 2);
                    x = Math.max(x, del);
                }
                if (i > 0 && j > 0) {
                    x = Math.max(x, h[i - 1][j - 1] + score(q[i - 1], s[j - 1]));
                }
                h[i][j] = x;
            }
        }
        return h;
    }

    private static int score(byte a, byte b) {
        return (a > 3 || b > 3) ? -1 : (a == b) ? 2 : -3;
    }

    // ── Sequences ───────────────────────────────────────────────────────────────

    /** Kind 0: all bases, 1: two of them, 2: a tandem repeat. */
    private static byte[] bases(Random rnd, int n, int kind) {
        byte[] r = new byte[n];
        int unit = 1 + rnd.nextInt(12);
        for (int i = 0; i < n; i++) {
            r[i] = (kind == 2 && i >= unit) ? r[i - unit] : (byte) rnd.nextInt(kind == 1 ? 2 : 4);
        }
        return r;
    }

    private static byte[] mutate(Random rnd, byte[] s, double sub, double indel, int longest) {
        byte[] r = new byte[s.length * (longest + 1)];
        int n = 0;
        for (int i = 0; i < s.length; i++) {
            if (rnd.nextDouble() < indel) {
                int gap = 1 + rnd.nextInt(longest);
                if (rnd.nextBoolean()) {
                    i += gap - 1;
                    continue;
                }
                for (int g = 0; g < gap; g++) {
                    r[n++] = (byte) rnd.nextInt(4);
                }
            } else {
                r[n++] = (rnd.nextDouble() < sub) ? (byte) rnd.nextInt(4) : s[i];
            }
        }
        return Arrays.copyOf(r, n);
    }

    private static byte[] join(byte[]... parts) {
        ByteArrayOutputStream r = new ByteArrayOutputStream();
        for (byte[] p : parts) {
            r.writeBytes(p);
        }
        return r.toByteArray();
    }
}
