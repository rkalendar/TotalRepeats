import java.util.ArrayList;
import java.util.List;
import java.util.Random;

/**
 * The {@code -msa} alignment: optimality against an independent brute-force
 * Smith-Waterman, the anchored route, significance, and the stacking of pairwise
 * alignments into a multiple alignment with its consensus and coordinates.
 */
final class FamilyAlignerTest {

    private FamilyAlignerTest() {
    }

    static void run() {
        TestRunner.suite("FamilyAligner");
        optimal();
        firstOfEqual();
        anchored();
        significance();
        stacking();
        coordinates();
    }

    private static void optimal() {
        Random rnd = new Random(1);
        int bad = 0;
        int aligned = 0;
        for (int t = 0; t < 300; t++) {
            String seed = dna(rnd, 80 + rnd.nextInt(150));
            int a = rnd.nextInt(30);
            String copy = dna(rnd, rnd.nextInt(30))
                    + mutate(rnd, seed.substring(a, a + 50 + rnd.nextInt(seed.length() - a - 49)), 0.15, 0.04)
                    + dna(rnd, rnd.nextInt(30));
            byte[] s = FamilyAligner.encode(seed);
            byte[] q = FamilyAligner.encode(copy);
            FamilyAligner al = new FamilyAligner(s);
            FamilyAligner.Alignment r = al.align(q);
            int best = bruteForce(q, s);
            if (r == null) {
                bad += (best >= al.minimalScore(q)) ? 1 : 0;
                continue;
            }
            aligned++;
            int again = FamilyAligner.score(q, r.copyStart(), s, r.seedStart(), r.ops());
            if (r.score() != best || again != best) {
                bad++;
            }
        }
        TestRunner.eq("300 random pairs: score is the brute-force optimum", 0, bad);
        TestRunner.ok("most of them do align", aligned > 250);
    }

    /** Of equal alignments the one that ends first in the copy, then in the seed; unknown bases match nothing. */
    private static void firstOfEqual() {
        Random rnd = new Random(5);
        String e = dna(rnd, 90);
        String t = dna(rnd, 30);
        FamilyAligner al = new FamilyAligner(FamilyAligner.encode(e + t + e));
        FamilyAligner.Alignment r = al.align(FamilyAligner.encode(e));
        TestRunner.eq("a seed with the element twice: the first one", 0, r.seedStart());
        r = new FamilyAligner(FamilyAligner.encode(e)).align(FamilyAligner.encode(e + t + e));
        TestRunner.eq("a copy with the element twice: the first one", 0, r.copyStart());

        String n = e.substring(0, 40) + "nnnn" + e.substring(44);
        r = new FamilyAligner(FamilyAligner.encode(n)).align(FamilyAligner.encode(n));
        TestRunner.eq("unknown bases on both sides are no matches", 86 * FamilyAligner.MATCH + 4 * FamilyAligner.UNKNOWN, r.score());
        TestRunner.eq("but do not end the alignment", 90, r.copyLength());

        // a long gap on either side lies outside of a narrow band round the diagonal
        String gap = dna(rnd, 60);
        String left = dna(rnd, 120);
        String right = dna(rnd, 120);
        r = new FamilyAligner(FamilyAligner.encode(left + gap + right)).align(FamilyAligner.encode(left + right));
        TestRunner.eq("a long gap in the copy", 240 * FamilyAligner.MATCH - FamilyAligner.GAP_FIRST - 59 * FamilyAligner.GAP_NEXT,
                FamilyAligner.score(FamilyAligner.encode(left + right), r.copyStart(), FamilyAligner.encode(left + gap + right), r.seedStart(), r.ops()));
        r = new FamilyAligner(FamilyAligner.encode(left + right)).align(FamilyAligner.encode(left + gap + right));
        TestRunner.eq("a long gap in the seed", 300, r.copyLength());
    }

    private static void anchored() {
        Random rnd = new Random(2);
        String core = dna(rnd, 30_000);
        String seed = dna(rnd, 5_000) + core + dna(rnd, 5_000);
        // 8 % substitutions, small indels, one 700 bp deletion and one 900 bp insertion
        String copy = mutate(rnd, core.substring(0, 10_000), 0.08, 0.005)
                + mutate(rnd, core.substring(10_700, 20_000), 0.08, 0.005) + dna(rnd, 900)
                + mutate(rnd, core.substring(20_000), 0.08, 0.005);
        byte[] s = FamilyAligner.encode(seed);
        byte[] q = FamilyAligner.encode(copy);
        FamilyAligner al = new FamilyAligner(s);
        FamilyAligner.Alignment r = al.align(q);
        TestRunner.ok("a block pair beyond the exact limit is aligned", r != null);
        if (r == null) {
            return;
        }
        TestRunner.ok("  from end to end", Math.abs(r.seedStart() - 5_000) < 30
                && r.copyStart() < 30 && r.copyLength() > copy.length() - 60);
        TestRunner.eq("  with a consistent score", r.score(),
                FamilyAligner.score(q, r.copyStart(), s, r.seedStart(), r.ops()));

        // On a pair small enough for both routes, anchoring must come close to the optimum.
        String sub = core.substring(0, 3_000);
        byte[] s2 = FamilyAligner.encode(sub);
        byte[] q2 = FamilyAligner.encode(mutate(rnd, sub, 0.1, 0.01));
        FamilyAligner al2 = new FamilyAligner(s2);
        int exact = al2.align(q2).score();
        int anch = al2.alignAnchored(q2).score();
        TestRunner.ok("anchored score within 1 % of the optimum (" + anch + " / " + exact + ")",
                anch <= exact && anch >= 0.99 * exact);
    }

    private static void significance() {
        Random rnd = new Random(3);
        int hits = 0;
        for (int t = 0; t < 300; t++) {
            byte[] s = FamilyAligner.encode(atRich(rnd, 1000));
            byte[] q = FamilyAligner.encode(atRich(rnd, 200));
            hits += new FamilyAligner(s).align(q) != null ? 1 : 0;
        }
        TestRunner.ok("unrelated AT-rich pairs are rejected (" + hits + " of 300 accepted)", hits <= 2);
        TestRunner.ok("an all-N copy is rejected",
                new FamilyAligner(FamilyAligner.encode(dna(rnd, 200))).align(FamilyAligner.encode("n".repeat(100))) == null);
    }

    private static void stacking() {
        // seed ACGTACGT; copy 1 lacks bases 3-4, copy 2 has TT in excess after base 4, copy 3 starts at base 5
        FamilyAlignment.Row[] rows = {
            row("ACGTACGT", 0, "MMMMMMMM"),
            row("ACACGT", 0, "MMDDMMMM"),
            row("ACGTTTACGT", 0, "MMMMIIMMMM"),
            row("ACGA", 4, "MMMM"),};
        FamilyAlignment.Msa m = FamilyAlignment.stack(rows);
        TestRunner.eq("seed row", "ACGT--ACGT", new String(m.rows()[0]));
        TestRunner.eq("deletion", "AC----ACGT", new String(m.rows()[1]));
        TestRunner.eq("insertion opens columns", "ACGTTTACGT", new String(m.rows()[2]));
        TestRunner.eq("partial copy", "------ACGA", new String(m.rows()[3]));
        TestRunner.eq("consensus by majority, minority insertion dropped", "ACGTACGT", m.consensus());

        FamilyAlignment.Row[] two = {row("ACGTAC", 0, "MMMMMM"), row("AGGT", 0, "MMMM")};
        TestRunner.eq("a tie takes the seed base; weak and single-copy parts are lower case",
                "AcGTac", FamilyAlignment.stack(two).consensus());
    }

    /** Every aligned row, gaps removed, must be the input between the coordinates in its name. */
    private static void coordinates() {
        Random rnd = new Random(4);
        String el = dna(rnd, 400);
        List<Long> z = new ArrayList<>();
        StringBuilder[] rec = {new StringBuilder(), new StringBuilder()};
        String first = el;
        rec[0].append(dna(rnd, 50));
        z.add((long) rec[0].length());
        z.add((long) first.length());
        rec[0].append(first);
        for (int c = 0; c < 6; c++) {
            StringBuilder r = rec[c < 3 ? 0 : 1];
            r.append(dna(rnd, 60));
            String copy = mutate(rnd, el.substring(20 * c, 390 - 10 * c), 0.1, 0.02);
            boolean minus = c % 2 == 1;
            long off = (c < 3 ? 0 : rec[0].length()) + r.length();
            r.append(minus ? Dna.ComplementDNA2(copy) : copy);
            z.add(off);
            z.add(minus ? -(long) copy.length() : copy.length());
        }
        String[] seqs = {rec[0].toString(), rec[1].toString()};
        FamilyAlignment fa = new FamilyAlignment(new SeqStore(seqs), new String[]{"r0", "r1"}, null, null, 0, true);
        long[] row = z.stream().mapToLong(Long::longValue).toArray();
        FamilyAlignment.Row[] rows = fa.alignFamily(row, row.length / 2);
        FamilyAlignment.Msa m = FamilyAlignment.stack(rows);
        int good = 0;
        for (int i = 0; i < rows.length; i++) {
            String src = seqs[rows[i].name().equals("r0") ? 0 : 1]
                    .substring((int) rows[i].start() - 1, (int) rows[i].stop());
            if (rows[i].strand() == '-') {
                src = Dna.ComplementDNA2(src);
            }
            good += src.equalsIgnoreCase(new String(m.rows()[i]).replace("-", "")) ? 1 : 0;
        }
        TestRunner.eq("all copies of both strands and records are aligned", 7, rows.length);
        TestRunner.eq("each aligned row equals the input at its coordinates", 7, good);
        row[3] = -row[3];      // a wrong strand in the table must not lose the copy
        FamilyAlignment.Row[] fl = fa.alignFamily(row, row.length / 2);
        TestRunner.ok("a copy with a wrong strand is aligned on the right one and marked", fl.length == 7
                && fl[1].flipped() && fl[1].strand() == rows[1].strand() && fl[1].start() == rows[1].start()
                && FamilyAlignment.stack(fl).consensus().equals(m.consensus()));
        row[3] = -row[3];
        FamilyAlignment.Row[] seq = new FamilyAlignment(new SeqStore(seqs), new String[]{"r0", "r1"},
                null, null, 0, false).alignFamily(row, row.length / 2);
        TestRunner.eq("single- and multithreaded alignments agree", m.consensus(),
                FamilyAlignment.stack(seq).consensus());
    }

    // ── helpers ─────────────────────────────────────────────────────────────

    private static FamilyAlignment.Row row(String copy, int seedStart, String ops) {
        return new FamilyAlignment.Row("x", 1, copy.length(), '+', false, FamilyAligner.encode(copy),
                new FamilyAligner.Alignment(seedStart, 0, ops.getBytes(), 0));
    }

    /** Cubic-time local alignment with an explicit scan over all gap lengths. */
    private static int bruteForce(byte[] q, byte[] s) {
        int[][] h = new int[q.length + 1][s.length + 1];
        int best = 0;
        for (int i = 1; i <= q.length; i++) {
            for (int j = 1; j <= s.length; j++) {
                int v = Math.max(0, h[i - 1][j - 1] + (q[i - 1] == s[j - 1] ? 2 : -3));
                for (int g = 1; g <= i; g++) {
                    v = Math.max(v, h[i - g][j] - 5 - 2 * g);
                }
                for (int g = 1; g <= j; g++) {
                    v = Math.max(v, h[i][j - g] - 5 - 2 * g);
                }
                h[i][j] = v;
                best = Math.max(best, v);
            }
        }
        return best;
    }

    private static String mutate(Random rnd, String s, double sub, double indel) {
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < s.length(); i++) {
            double x = rnd.nextDouble();
            if (x < sub) {
                sb.append("acgt".charAt(rnd.nextInt(4)));
            } else if (x < sub + indel / 2) {
                sb.append(s.charAt(i)).append(dna(rnd, 1 + rnd.nextInt(4)));
            } else if (x >= sub + indel) {
                sb.append(s.charAt(i));
            }
        }
        return sb.toString();
    }

    private static String dna(Random rnd, int n) {
        StringBuilder sb = new StringBuilder(n);
        for (int i = 0; i < n; i++) {
            sb.append("acgt".charAt(rnd.nextInt(4)));
        }
        return sb.toString();
    }

    private static String atRich(Random rnd, int n) {
        StringBuilder sb = new StringBuilder(n);
        for (int i = 0; i < n; i++) {
            sb.append("aaaattttcg".charAt(rnd.nextInt(10)));
        }
        return sb.toString();
    }
}
