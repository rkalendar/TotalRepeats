import java.util.Random;

/**
 * The unit of tandem families, on arrays built from known units: exact and diverged, on both
 * strands, with higher-order repeats, and on sequences that repeat but do not stand in tandem.
 */
final class TandemUnitTest {

    private static Random rnd;

    private TandemUnitTest() {
    }

    static void run() {
        TestRunner.suite("TandemUnit");
        rnd = new Random(7);
        exactArrays();
        divergedArrays();
        higherOrder();
        families();
        notArrays();
        borders();
    }

    // ── one array ───────────────────────────────────────────────────────────

    private static void exactArrays() {
        for (int unit : new int[]{5, 12, 37, 171, 506, 3000, TandemUnit.MAX_UNIT}) {
            TandemUnit.Found f = find(random(unit).repeat(unit > 2000 ? 3 : 25));
            TestRunner.eq("exact array of " + unit + " bp", unit, f.unit());
            TestRunner.eq("exact array of " + unit + " bp has no higher order", 0, f.higherOrder());
        }
        TestRunner.eq("a dinucleotide", 2, find("AC".repeat(60)).unit());
        TestRunner.eq("a single letter", 1, find("A".repeat(60)).unit());
        String m = random(90);
        TestRunner.eq("two units are enough", 90, find(m + m).unit());
        TestRunner.eq("less than two units are no array", 0, find(m + m.substring(0, 80)).unit());
        TestRunner.eq("a unit above the limit is not looked for", 0,
                find(random(TandemUnit.MAX_UNIT + 500).repeat(3)).unit());
    }

    private static void divergedArrays() {
        for (int unit : new int[]{48, 178, 340, 1000}) {
            int right = 0;
            for (int t = 0; t < 10; t++) {
                String ancestor = random(unit);
                StringBuilder b = new StringBuilder();
                for (int i = 0; i < 20; i++) {
                    b.append(mutate(ancestor, 0.09, 0.01));
                }
                if (Math.abs(find(b.toString()).unit() - unit) <= unit / 50 + 1) {
                    right++;
                }
            }
            TestRunner.eq("units of " + unit + " bp, each 10 % away from their ancestor", 10, right);
        }
    }

    private static void higherOrder() {
        String ancestor = random(171);
        StringBuilder set = new StringBuilder();
        for (int i = 0; i < 8; i++) {
            set.append(mutate(ancestor, 0.15, 0));
        }
        StringBuilder array = new StringBuilder();
        for (int i = 0; i < 12; i++) {
            array.append(mutate(set.toString(), 0.02, 0));
        }
        TandemUnit.Found f = find(array.toString());
        TestRunner.eq("the unit within a higher-order repeat", 171, f.unit());
        TestRunner.eq("the higher-order repeat of 8 units", 8 * 171, f.higherOrder());

        // a microsatellite-like stretch within a long unit divides it, but only at its start
        String nested = random(20).repeat(4) + random(320);
        TandemUnit.Found n = find(nested.repeat(10));
        TestRunner.eq("a short array inside a long unit is not the unit", 400, n.unit());
        TestRunner.eq("... and makes no higher order of it", 0, n.higherOrder());
    }

    // ── a family of blocks ──────────────────────────────────────────────────

    private static void families() {
        String m = random(150);
        String other = random(1200);
        String a = m.repeat(10);
        String b = Dna.ComplementDNA2(m.repeat(6)).toUpperCase();
        String c = m.substring(0, 100);              // a copy shorter than two units
        String s = random(500) + a + random(400) + b + random(300) + c + other;
        long[] z = {500, a.length(), 500 + a.length() + 400, -b.length(),
            500 + a.length() + 400 + b.length() + 300, c.length()};
        TandemUnit unit = new TandemUnit(store(s));
        TandemUnit.Found f = unit.find(z);
        TestRunner.eq("arrays on both strands have one unit", 150, f.unit());
        TestRunner.eq("a copy shorter than two units is no array", 2, f.arrays());
        TestRunner.eq("length of the arrays", a.length() + b.length(), f.bp());
        TestRunner.eq("a part of the blocks", b.length(), unit.find(z, 2, 4).bp());
        TestRunner.eq("nothing is left from the family before", 0,
                unit.find(new long[]{s.length() - 1200, 1200}).unit());
        TestRunner.eq("the same family again gives the same", f.toString(), unit.find(z).toString());

        // the same blocks in the second of two sequences
        long shift = 777;
        long[] moved = {z[0] + shift, z[1], z[2] + shift, z[3], z[4] + shift, z[5]};
        TestRunner.eq("blocks of a later sequence", f.toString(),
                new TandemUnit(new SeqStore(new String[]{random(777), s})).find(moved).toString());
        TestRunner.eq("lower case reads the same", f.toString(),
                new TandemUnit(store(s.toLowerCase())).find(z).toString());
    }

    // ── not arrays ──────────────────────────────────────────────────────────

    private static void notArrays() {
        int random = 0;
        int ltr = 0;
        for (int t = 0; t < 200; t++) {
            random += find(random(100 + rnd.nextInt(8000))).unit() > 0 ? 1 : 0;
            String end = random(150 + rnd.nextInt(800));
            ltr += find(end + random(3000) + end).unit() > 0 ? 1 : 0;
        }
        TestRunner.eq("random sequences are no arrays", 0, random);
        TestRunner.eq("elements with two terminal repeats are no arrays", 0, ltr);
        // many copies of one element, each a block of its own
        String e = random(600);
        StringBuilder s = new StringBuilder();
        long[] z = new long[40];
        for (int i = 0; i < 20; i++) {
            s.append(random(50));
            z[2 * i] = s.length();
            z[2 * i + 1] = 600;
            s.append(e);
        }
        TestRunner.eq("copies in different blocks are no array", 0, new TandemUnit(store(s.toString())).find(z).unit());
    }

    private static void borders() {
        TestRunner.eq("no blocks", 0, find(new long[0], "ACGT").unit());
        TestRunner.eq("a block of one base", 0, find(new long[]{1, 1}, "ACGT").unit());
        TestRunner.eq("a block shorter than a k-mer", 0, find(new long[]{0, 4}, "ACGT").unit());
        TestRunner.eq("a run of gaps", 0, find("N".repeat(1000)).unit());
        String m = random(200);
        TestRunner.eq("gaps within an array", 200, find(m.repeat(5) + "N".repeat(200) + m.repeat(5)).unit());
        // the array ends with the sequence
        TestRunner.eq("an array at the very end", 200, find(new long[]{50, 1000}, random(50) + m.repeat(5)).unit());
    }

    // ── helpers ─────────────────────────────────────────────────────────────

    private static SeqStore store(String s) {
        return new SeqStore(new String[]{s});
    }

    private static TandemUnit.Found find(String s) {
        return find(new long[]{0, s.length()}, s);
    }

    private static TandemUnit.Found find(long[] z, String s) {
        return new TandemUnit(store(s)).find(z);
    }

    private static String random(int n) {
        StringBuilder b = new StringBuilder(n);
        for (int i = 0; i < n; i++) {
            b.append("ACGT".charAt(rnd.nextInt(4)));
        }
        return b.toString();
    }

    /** Substitutes a share of the bases; as many are lost or gained as {@code indels} says. */
    private static String mutate(String s, double substitutions, double indels) {
        StringBuilder b = new StringBuilder();
        for (char c : s.toCharArray()) {
            double x = rnd.nextDouble();
            if (x < indels / 2) {
                continue;
            }
            if (x < indels) {
                b.append("ACGT".charAt(rnd.nextInt(4)));
            }
            b.append(rnd.nextDouble() < substitutions
                    ? "ACGT".charAt(("ACGT".indexOf(c) + 1 + rnd.nextInt(3)) % 4) : c);
        }
        return b.toString();
    }
}
