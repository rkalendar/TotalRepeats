import java.util.Random;

/** Which part of a sequence stands in a container in the same order. */
final class SharedRunsTest {

    private static final int K = 11;

    private SharedRunsTest() {
    }

    static void run() {
        TestRunner.suite("SharedRuns");
        Random rnd = new Random(21);
        String unit = dna(rnd, 2000);
        SharedRuns runs = new SharedRuns(dna(rnd, 700) + unit + dna(rnd, 900), K);

        TestRunner.eq("an exact piece is covered in full", 600, runs.covered(unit.substring(300, 900)));
        TestRunner.eq("upper case is the same sequence", 600, runs.covered(unit.substring(300, 900).toUpperCase()));
        TestRunner.eq("a sequence shorter than the k-mer", 0, runs.covered("acgtacg"));
        TestRunner.eq("an empty sequence", 0, runs.covered(""));
        TestRunner.eq("an empty container", 0, new SharedRuns("", K).covered(unit));

        int least = 2000, most = 0;
        for (int i = 0; i < 40; i++) {
            least = Math.min(least, runs.covered(mutate(rnd, unit, 0.15, 0)));
            most = Math.max(most, runs.covered(dna(rnd, 2000)));
        }
        TestRunner.ok("a copy 15 % diverged is covered for the most part: " + least, least > 1200);
        TestRunner.ok("an unrelated sequence is not: " + most, most < 100);
        least = 2000;
        for (int i = 0; i < 40; i++) {
            least = Math.min(least, runs.covered(mutate(rnd, unit, 0.08, 0.01)));
        }
        TestRunner.ok("insertions and deletions do not hide a copy: " + least, least > 1200);

        int part = runs.covered(dna(rnd, 700) + unit.substring(0, 300) + dna(rnd, 700));
        TestRunner.ok("a shared part counts for its own length only: " + part, part >= 300 && part < 340);
        int split = runs.covered(unit.substring(0, 300) + "n" + unit.substring(301, 600));
        TestRunner.eq("an ambiguous base does not end a run", 600, split);

        // The reversed text shares composition, but nothing in order.
        TestRunner.ok("the same letters in reverse order are not covered",
                runs.covered(new StringBuilder(unit).reverse().toString()) < 100);
        String tandem = unit.substring(0, 170).repeat(60);
        TestRunner.eq("a tandem array covers its own repeats", 1700,
                new SharedRuns(tandem, K).covered(tandem.substring(500, 2200)));
    }

    /** Substitutions and insertions / deletions of 1 to 5 bases, at the given rates per base. */
    private static String mutate(Random rnd, String s, double substitutions, double indels) {
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < s.length(); i++) {
            double x = rnd.nextDouble();
            if (x < indels / 2) {
                i += rnd.nextInt(5);
                continue;
            }
            if (x < indels) {
                sb.append(dna(rnd, 1 + rnd.nextInt(5)));
            }
            char c = s.charAt(i);
            sb.append(rnd.nextDouble() < substitutions ? "acgt".charAt(("acgt".indexOf(c) + 1 + rnd.nextInt(3)) % 4) : c);
        }
        return sb.toString();
    }

    private static String dna(Random rnd, int n) {
        return SequencesClusteringTest.dna(rnd, n);
    }
}
