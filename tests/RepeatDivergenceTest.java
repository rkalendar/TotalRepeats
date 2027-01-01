import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

/** Distances of copies from their consensus: small cases by hand, families of known age, and the tables and figure. */
final class RepeatDivergenceTest {

    private RepeatDivergenceTest() {
    }

    static void run() {
        TestRunner.suite("RepeatDivergence");
        distance();
        byHand();
        knownAge();
        samples();
        arrays();
        consensuses();
        figure();
    }

    private static void distance() {
        near("no substitutions", 0, RepeatDivergence.kimura(0, 0), 0);
        // -1/2 ln(1 - 2P - Q) - 1/4 ln(1 - 2Q) with P = 0.1 and Q = 0.05
        near("Kimura's distance", 0.1701812, RepeatDivergence.kimura(0.1, 0.05), 1e-7);
        near("saturated", 1, RepeatDivergence.kimura(0.4, 0.3), 0);
        near("nearly saturated is no more than that", 1, RepeatDivergence.kimura(0.4, 0.1999), 0);
        TestRunner.eq("steps", "0 0 1 39 40 40", RepeatDivergence.bin(0) + " " + RepeatDivergence.bin(0.0099) + " "
                + RepeatDivergence.bin(0.01) + " " + RepeatDivergence.bin(0.399) + " " + RepeatDivergence.bin(0.4)
                + " " + RepeatDivergence.bin(1));
    }

    private static void byHand() {
        char[] a = random(new Random(1), 400).toCharArray();
        String same = new String(a);
        char[] b = a.clone();
        for (int i = 20; i < 400; i += 40) {
            b[i] = change(b[i], i % 80 == 20);          // 5 transitions and 5 transversions in 400
        }
        RepeatDivergence.Family two = family(0, true, same, new String(b));
        double half = RepeatDivergence.kimura(5 / 400.0, 5 / 400.0) / 2;
        near("two copies are at half of their distance", half, two.mean(), 1e-12);
        near("each of them", half, two.median(), 1e-12);
        near("transitions of two copies", 5 / 800.0, two.ts(), 1e-12);
        near("transversions of two copies", 5 / 800.0, two.tv(), 1e-12);

        RepeatDivergence.Family three = family(0, true, same, new String(b), same);
        near("the third copy decides", RepeatDivergence.kimura(5 / 400.0, 5 / 400.0) / 3, three.mean(), 1e-12);
        near("and most copies are the consensus", 0, three.median(), 0);
        TestRunner.eq("bases by divergence", "[800.0, 0.0, 400.0]", Arrays.toString(Arrays.copyOf(three.bins(), 3)));

        // the end of the seed is covered by itself alone: no information, not 0 %
        RepeatDivergence.Family part = family(0, true, same + random(new Random(2), 400), new String(b));
        near("what a single copy covers is left out", half, part.mean(), 1e-12);

        String other = random(new Random(3), 400);
        RepeatDivergence.Family unlike = family(0, true, same, other);
        TestRunner.eq("copies with nothing in common have no distance", 0, unlike.measured());
        near("and no bases by divergence", 0, unlike.measuredBp(), 0);
        TestRunner.ok("a single block is no family", new RepeatDivergence(new SeqStore(new String[]{same}), 0, true)
                .family(3, new long[]{0, 400}) == null);
    }

    /** Copies that mutated independently, on both strands, some of them cut short. */
    private static void knownAge() {
        for (double k : new double[]{0.02, 0.05, 0.10, 0.20}) {
            RepeatDivergence.Family f = family(0, true, copies(k, 24, 1500));
            near("distance of copies " + k + " from the ancestor", k, f.mean(), 0.08 * k + 0.001);
            TestRunner.eq("every copy is measured " + k, 24, f.measured());
        }
    }

    private static void samples() {
        String[] c = copies(0.05, 60, 400);
        RepeatDivergence.Family all = family(0, true, c);
        RepeatDivergence.Family some = family(20, true, c);
        TestRunner.eq("copies of a sample", 20, some.used());
        near("a sample stands for the whole family", all.bp(), some.measuredBp(), 1e-6 * all.bp());
        near("and gives its distance", all.mean(), some.mean(), 0.2 * all.mean());
        RepeatDivergence.Family one = family(0, false, c);
        TestRunner.ok("the same on one thread", one.mean() == all.mean() && one.median() == all.median()
                && Arrays.equals(one.bins(), all.bins()));
    }

    /** Arrays of very different length, of which the longest one begins with very frequent k-mers. */
    private static void arrays() {
        Random rnd = new Random(9);
        String unit = random(rnd, 171);
        String[] c = new String[12];
        for (int i = 0; i < c.length; i++) {
            StringBuilder s = new StringBuilder(i == 0 ? unit.repeat(20) : "");
            for (char x : unit.repeat(80 / (i + 1) + 2).toCharArray()) {
                s.append(rnd.nextInt(12) == 0 ? change(x, rnd.nextInt(3) > 0) : x);
            }
            c[i] = s.toString();
        }
        RepeatDivergence.Family all = family(0, true, c);
        RepeatDivergence.Family one = family(0, false, c);
        TestRunner.eq("all arrays are measured", 12, all.measured());
        TestRunner.ok("arrays on all threads have the distance that they have on one", one.mean() == all.mean()
                && one.median() == all.median() && one.measuredBp() == all.measuredBp() && Arrays.equals(one.bins(), all.bins()));
    }

    /** The order in which the families are taken and the threads change nothing. */
    private static void consensuses() {
        StringBuilder g = new StringBuilder();
        List<long[]> rows = new ArrayList<>(List.of(new long[]{0, 50}, new long[]{0, 50, 60, 50}));
        int[] lengths = {90, 6000, 300, 0, 1500, 60_000, 700};      // none, and one longer than those with a consensus
        for (int i = 0; i < lengths.length; i++) {
            int n = lengths[i] == 0 ? 0 : i == 5 ? 2 : 3 + 4 * i;
            long[] z = new long[2 * n];
            String[] c = n == 0 ? new String[0] : copies(0.08, n, lengths[i]);
            for (int j = 0; j < n; j++) {
                z[2 * j] = g.length();
                z[2 * j + 1] = j % 3 == 1 ? -c[j].length() : c[j].length();
                g.append(j % 3 == 1 ? Dna.ComplementDNA(c[j]) : c[j]);
            }
            rows.add(z);
        }
        SeqStore store = new SeqStore(new String[]{g.toString()});
        byte[][] all = new RepeatDivergence(store, 20, true).consensuses(rows);
        RepeatDivergence one = new RepeatDivergence(store, 20, false);
        byte[][] each = new byte[rows.size()][];
        for (int i = 2; i < each.length; i++) {
            each[i] = rows.get(i).length == 0 ? null : one.consensus(rows.get(i));
        }
        TestRunner.ok("every family has the consensus it has alone", Arrays.deepEquals(each, all));
        TestRunner.ok("the same on one thread", Arrays.deepEquals(each, one.consensuses(rows)));
        TestRunner.ok("the first two rows and an empty one have none", all[0] == null && all[1] == null && all[5] == null);
        TestRunner.eq("no families, no consensuses", 2, one.consensuses(rows.subList(0, 2)).length);
    }

    private static void figure() {
        double[] dispersed = new double[RepeatDivergence.BINS];
        double[] tandem = new double[RepeatDivergence.BINS];
        dispersed[2] = 300;
        tandem[2] = 100;
        dispersed[RepeatDivergence.BINS - 1] = 50;
        String svg = new RepeatLandscape(10_000).figure("a<b", dispersed, tandem);
        TestRunner.eq("a bar for each part that has bases", 3, svg.split("<title>", -1).length - 1);
        TestRunner.ok("bars say what they hold", svg.contains("2\u20133%, dispersed: 300 bp, 3.000% of the sequence")
                && svg.contains("2\u20133%, in tandem: 100 bp, 1.000%") && svg.contains("\u226540%, dispersed: 50 bp"));
        // the scale ends at 4 %, which 400 of 10 000 bases reach; the plot is 350 high
        TestRunner.ok("heights are in proportion", svg.contains("height=\"262.50\"") && svg.contains("height=\"87.50\""));
        TestRunner.ok("the name is escaped", svg.contains("a&lt;b"));
        TestRunner.ok("nothing to draw is no error", new RepeatLandscape(0).figure("x", new double[41], new double[41]).endsWith("</svg>\n"));
    }

    private static String[] copies(double k, int n, int length) {
        Random rnd = new Random(7);
        String ancestor = random(rnd, length);
        String[] c = new String[n];
        for (int i = 0; i < n; i++) {
            StringBuilder s = new StringBuilder();
            for (char x : ancestor.toCharArray()) {
                for (double t = -Math.log(1 - rnd.nextDouble()); t < k; t -= Math.log(1 - rnd.nextDouble())) {
                    x = change(x, rnd.nextInt(3) > 0);
                }
                s.append(x);
            }
            c[i] = s.substring(i % 4 == 3 ? rnd.nextInt(length / 2) : 0);
        }
        return c;
    }

    /** The family of {@code copies}, every second one on the other strand. */
    private static RepeatDivergence.Family family(int max, boolean parallel, String... copies) {
        List<String> c = new ArrayList<>(List.of(copies));
        c.sort((x, y) -> y.length() - x.length());
        StringBuilder g = new StringBuilder();
        long[] z = new long[2 * c.size()];
        for (int i = 0; i < c.size(); i++) {
            z[2 * i] = g.length();
            z[2 * i + 1] = (i % 2 == 0) ? c.get(i).length() : -c.get(i).length();
            g.append(i % 2 == 0 ? c.get(i) : Dna.ComplementDNA(c.get(i)));
        }
        return new RepeatDivergence(new SeqStore(new String[]{g.toString()}), max, parallel).family(3, z);
    }

    private static char change(char x, boolean transition) {
        return "acgt".charAt("acgt".indexOf(x) ^ (transition ? 2 : 1));
    }

    private static String random(Random rnd, int n) {
        StringBuilder s = new StringBuilder();
        for (int i = 0; i < n; i++) {
            s.append("acgt".charAt(rnd.nextInt(4)));
        }
        return s.toString();
    }

    private static void near(String what, double expected, double actual, double error) {
        TestRunner.ok(what + (Math.abs(expected - actual) <= error ? "" : ": " + actual + ", not " + expected),
                Math.abs(expected - actual) <= error);
    }
}
