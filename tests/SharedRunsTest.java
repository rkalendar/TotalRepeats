import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Random;
import java.util.Set;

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

        // A part of a longer text, either strand; ambiguous letters are ambiguous on both.
        int wrong = 0;
        for (int t = 0; t < 200; t++) {
            String piece = mutate(rnd, unit.substring(rnd.nextInt(500), 700 + rnd.nextInt(1200)), 0.1 + 0.1 * rnd.nextDouble(), 0.01);
            piece = (t % 4 == 0) ? piece.replace("aca", "nna") : piece;
            String text = dna(rnd, rnd.nextInt(90)) + piece + dna(rnd, 30), other = Dna.ComplementDNA(text);
            int want = runs.covered(piece), at = text.indexOf(piece);
            for (int bases : new int[]{1, piece.length() / 2, want, want + 1}) {
                wrong += runs.covers(text, at, piece.length(), false, bases) == (want >= bases) ? 0 : 1;
                wrong += runs.covers(other, text.length() - at - piece.length(), piece.length(), true, bases) == (want >= bases) ? 0 : 1;
            }
        }
        TestRunner.eq("a part of a text, or its other strand, gets the same answer", 0, wrong);

        // The parts that hold shared k-mers must never exclude what is covered.
        int excluded = 0, spared = 0;
        for (int t = 0; t < 400; t++) {
            String query = dna(rnd, rnd.nextInt(600)) + mutate(rnd, unit.substring(0, 60 + rnd.nextInt(1500)), 0.15, 0.01) + dna(rnd, rnd.nextInt(600));
            int positions = query.length() - K + 1, parts = 0, bases = query.length() / 2;
            for (int i = 0; i < positions; i++) {
                parts |= unit.contains(query.substring(i, i + K)) ? 1 << i / SharedRuns.partLength(positions) : 0;
            }
            boolean possible = SharedRuns.possible(parts, positions, K, bases);
            excluded += (!possible && new SharedRuns(unit, K).covers(query, bases)) ? 1 : 0;
            spared += possible ? 0 : 1;
        }
        TestRunner.eq("no covered sequence is excluded by its parts", 0, excluded);
        TestRunner.ok("the parts exclude many others: " + spared, spared > 50);

        // The fast test against the plain one, of groups of parts that are close enough to each other.
        int other0 = 0;
        for (int t = 0; t < 100000; t++) {
            int positions = 1 + rnd.nextInt(t % 2 == 0 ? 400 : 6000), length = SharedRuns.partLength(positions);
            int parts = rnd.nextInt(1 << 16) & (t % 3 == 0 ? rnd.nextInt(1 << 16) : -1), covered = 0, first = -1, last = -1;
            for (int p = 0; p < 16; p++) {
                if ((parts >>> p & 1) == 1) {
                    if (first >= 0 && (p - last - 1) * length + 1 > SharedRuns.MAX_GAP) {
                        covered += (last - first + 1) * length - 1 + K;
                        first = -1;
                    }
                    first = (first < 0) ? p : first;
                    last = p;
                }
            }
            covered += (first < 0) ? 0 : (last - first + 1) * length - 1 + K;
            for (int bases : new int[]{1, positions / 2, Math.max(1, covered), covered + 1}) {
                other0 += SharedRuns.possible(parts, positions, K, bases) == (covered >= bases) ? 0 : 1;
            }
        }
        TestRunner.eq("the bases that parts may cover", 0, other0);

        // Only the parts with shared k-mers are read, on either strand, and the answer is the same.
        // The second container has so many diagonals that it takes the other way.
        int differing = 0, in = 0, out = 0, few = 0;
        String[] texts = {unit, dna(rnd, 140000) + unit};
        SharedRuns[] containers = {new SharedRuns(texts[0], K), new SharedRuns(texts[1], K)};
        List<Set<String>> kmers = new ArrayList<>();
        for (String text : texts) {
            kmers.add(new HashSet<>());
            for (int i = 0; i + K <= text.length(); i++) {
                kmers.getLast().add(text.substring(i, i + K));
            }
        }
        for (int t = 0; t < 3000; t++) {
            int c = (t % 10 == 0) ? 1 : 0, from = rnd.nextInt(1500), length = K + rnd.nextInt(t % 5 == 0 ? 1500 : 300);
            String piece = mutate(rnd, unit.substring(from, Math.min(2000, from + length)), 0.25 * rnd.nextDouble(), 0.01);
            piece = (t % 2 == 0) ? piece : dna(rnd, rnd.nextInt(200)) + piece + dna(rnd, rnd.nextInt(200));
            piece = (t % 7 == 0) ? piece.replace("ac", "an") : piece;
            if (piece.length() < K) {
                continue;
            }
            String text = dna(rnd, rnd.nextInt(90)) + piece + dna(rnd, rnd.nextInt(90)), turned = Dna.ComplementDNA(text);
            int at = text.indexOf(piece), atTurned = text.length() - at - piece.length(), positions = piece.length() - K + 1;
            int parts = 0, partsTurned = 0;                      // of the piece, and of its reverse complement as it stands
            for (int i = 0; i < positions; i++) {
                if (kmers.get(c).contains(piece.substring(i, i + K))) {
                    parts |= 1 << i / SharedRuns.partLength(positions);
                    partsTurned |= 1 << (positions - 1 - i) / SharedRuns.partLength(positions);
                }
            }
            int whole = containers[c].covered(piece);
            few += (whole > 0 && Integer.bitCount(parts) < 12) ? 1 : 0;
            for (int bases : new int[]{1, (piece.length() + 1) / 2, Math.max(1, whole), whole + 1}) {
                boolean want = whole >= bases;
                in += want ? 1 : 0;
                out += want ? 0 : 1;
                differing += containers[c].covers(text, at, piece.length(), false, parts, bases) == want ? 0 : 1;
                differing += containers[c].covers(turned, atTurned, piece.length(), true, partsTurned, bases) == want ? 0 : 1;
            }
        }
        TestRunner.eq("reading only the parts with shared k-mers gives the same answer", 0, differing);
        TestRunner.ok("the fixture has both answers, and sequences with few such parts: " + in + ", " + out + ", " + few, in > 2000 && out > 2000 && few > 500);

        // Against the plain definition, on random, diverged and tandem text, one instance after another.
        int differ = 0, covered = 0, undecided = 0;
        for (int t = 0; t < 300; t++) {
            String base = dna(rnd, 40 + rnd.nextInt(400));
            String container = (t % 3 == 0) ? mutate(rnd, base.substring(0, 40).repeat(1 + rnd.nextInt(30)), 0.1, 0.01)
                    : dna(rnd, rnd.nextInt(200)) + base + dna(rnd, rnd.nextInt(200)) + base;
            String query = mutate(rnd, (t % 3 == 0) ? base.substring(0, 40).repeat(1 + rnd.nextInt(20)) : base, 0.15, 0.01);
            int want = plain(container, query, K);
            SharedRuns built = new SharedRuns(container, K);
            differ += (built.covered(query) == want) ? 0 : 1;
            for (int bases : new int[]{1, query.length() / 2, want, want + 1, query.length()}) {
                undecided += (built.covers(query, bases) == (want >= bases)) ? 0 : 1;
            }
            covered += (want > 0) ? 1 : 0;
        }
        TestRunner.eq("the runs are those of the plain definition", 0, differ);
        TestRunner.eq("stopping early gives the same answer", 0, undecided);
        TestRunner.ok("the fixture has shared runs", covered > 150);

        // K-mers that stand side by side in both are taken at once. Such a row must end at letters that are no
        // bases, and where the next k-mer has other places: here pieces of the container are there twice.
        int mistaken = 0, rows = 0, turnedWrong = 0;
        for (int t = 0; t < 240; t++) {
            int k = new int[]{5, 11, 17, 21}[t % 4];
            String end = dna(rnd, 60 + rnd.nextInt(200)), inner = dna(rnd, 40 + rnd.nextInt(300));
            String element = end + inner + mutate(rnd, end, 0.03, 0.005) + dna(rnd, rnd.nextInt(60)) + inner.substring(20);
            String query = element.substring(rnd.nextInt(50)) + end;
            query = (t % 3 == 0) ? query : mutate(rnd, query, 0.08 * rnd.nextDouble(), 0.005);
            String container = (t % 5 < 2) ? scattered(rnd, element, 0.01) : element;
            query = (t % 5 == 1 || t % 5 == 2) ? scattered(rnd, query, 0.01) : query;
            SharedRuns built = new SharedRuns(container, k);
            int want = plain(container, query.replace('n', 'x'), k);
            mistaken += (built.covered(query) == want) ? 0 : 1;
            rows += (want > query.length() / 2) ? 1 : 0;
            for (int bases : new int[]{query.length() / 2, want, want + 1}) {
                turnedWrong += built.covers(Dna.ComplementDNA(query), 0, query.length(), true, bases) == (want >= bases) ? 0 : 1;
            }
        }
        TestRunner.eq("rows of shared k-mers end where those of the plain definition do", 0, mistaken);
        TestRunner.eq("and so they do on the other strand", 0, turnedWrong);
        TestRunner.ok("the fixture has long rows: " + rows + " of 240", rows > 150);

        // A container with very many diagonals takes another way, k-mers first and then their places.
        int other = 0, yes = 0;
        for (int t = 0; t < 30; t++) {
            String copied = dna(rnd, 200 + rnd.nextInt(1500));
            String longer = dna(rnd, 90_000) + copied + dna(rnd, 90_000);
            SharedRuns large = new SharedRuns(longer, K), small = new SharedRuns(longer.substring(89_000, 92_000), K);
            String query = dna(rnd, rnd.nextInt(900)) + mutate(rnd, copied, 0.2 * rnd.nextDouble(), 0.01) + dna(rnd, rnd.nextInt(900));
            for (SharedRuns r : new SharedRuns[]{large, small}) {
                int want = r.covered(query);
                for (int bases : new int[]{1, query.length() / 4, query.length() / 2, want - 1, want, want + 1, query.length()}) {
                    other += r.covers(query, bases) == (want >= bases) ? 0 : 1;
                    yes += want >= bases ? 1 : 0;
                }
            }
        }
        TestRunner.eq("long and short containers give the answers of the full count", 0, other);
        TestRunner.ok("both answers occur: " + yes + " of 420", yes > 150 && yes < 350);

        // Tandem arrays in a container with very many diagonals: a few places of each k-mer are looked at first.
        // For every third query they are in scattered pieces, and only the later ones in a whole copy.
        int wrongly = 0, inArrays = 0, later = 0;
        for (int t = 0; t < 60; t++) {
            int period = 20 + rnd.nextInt(300);
            String one = dna(rnd, period), two = mutate(rnd, one, 0.12, 0.01);
            StringBuilder array = new StringBuilder(mutate(rnd, one.repeat(4000 / period + 20), 0.02, 0.001));
            String query = mutate(rnd, (t % 3 == 1 ? two : one).repeat(1 + 1500 / period), 0.2 * rnd.nextDouble(), 0.005);
            if (t % 3 == 2) {
                String whole0 = dna(rnd, 600);
                array.setLength(0);
                for (int copy = 0; copy < 12; copy++) {
                    for (int from = rnd.nextInt(3); from + 14 <= 600; from += 1 + rnd.nextInt(3)) {
                        array.append(whole0, from, from + 14).append(dna(rnd, 3));
                    }
                }
                array.append(whole0);
                query = whole0;
            } else {
                array.append(mutate(rnd, two.repeat(4000 / period + 20), 0.02, 0.001));
            }
            SharedRuns large = new SharedRuns(array + dna(rnd, 140_000), K);
            int want = large.covered(query);
            later += (t % 3 == 2 && want == 600) ? 1 : 0;
            for (int bases : new int[]{1, query.length() / 2, want - 1, want, want + 1, query.length()}) {
                wrongly += large.covers(query, bases) == (want >= bases) ? 0 : 1;
                inArrays += want >= bases ? 1 : 0;
            }
        }
        TestRunner.eq("tandem arrays in long containers give the answers of the full count", 0, wrongly);
        TestRunner.ok("both answers occur: " + inArrays + " of 360, and copies behind scattered pieces: " + later, inArrays > 150 && inArrays < 340 && later == 20);

        // Regression: each query cleared a table as long as the container.
        SharedRuns satellite = new SharedRuns(mutate(rnd, unit.substring(0, 171).repeat(18000), 0.05, 0), K);
        String shortCopy = mutate(rnd, unit.substring(0, 171).repeat(2), 0.1, 0);
        int found = 0;
        long begin = System.nanoTime();
        for (int i = 0; i < 2000; i++) {
            found += satellite.covers(shortCopy, 171) ? 1 : 0;
        }
        double took = (System.nanoTime() - begin) / 1e9;
        TestRunner.eq("a short copy is found in a satellite array of 3 Mb", 2000, found);
        TestRunner.ok("a query costs no more for a long container: " + took + " s", took < 4);

        // Regression: all pairs of k-mers of two tandem arrays were collected and sorted.
        String a = mutate(rnd, unit.substring(0, 180).repeat(600), 0.15, 0), b = mutate(rnd, unit.substring(0, 180).repeat(600), 0.15, 0);
        SharedRuns array = new SharedRuns(a, K);
        long start = System.nanoTime();
        int whole = 0;
        for (int i = 0; i < 5; i++) {
            whole = array.covered(b);
        }
        double seconds = (System.nanoTime() - start) / 1e9;
        TestRunner.ok("two diverged tandem arrays cover each other: " + whole, whole > 100000);
        TestRunner.ok("long tandem arrays are compared quickly: " + seconds + " s", seconds < 5);
    }

    /** The definition of {@link SharedRuns#covered}, diagonal by diagonal. */
    private static int plain(String container, String query, int k) {
        boolean[] in = new boolean[query.length()];
        for (int d = -query.length(); d < container.length(); d++) {
            int first = -1, last = -1;
            for (int i = Math.max(0, -d); i + k <= query.length() + 1; i++) {
                boolean end = i + k > query.length() || i + d + k > container.length();
                if (!end && !container.startsWith(query.substring(i, i + k), i + d)) {
                    continue;
                }
                if (first >= 0 && (end || i - last > SharedRuns.MAX_GAP)) {
                    for (int p = first; last - first >= k / 2 && p < last + k; p++) {
                        in[p] = true;
                    }
                    first = -1;
                }
                if (end) {
                    break;
                }
                first = (first < 0) ? i : first;
                last = i;
            }
        }
        int n = 0;
        for (boolean x : in) {
            n += x ? 1 : 0;
        }
        return n;
    }

    /** The sequence with an n in the place of some letters. */
    private static String scattered(Random rnd, String s, double rate) {
        StringBuilder sb = new StringBuilder(s);
        for (int i = 0; i < s.length(); i++) {
            if (rnd.nextDouble() < rate) {
                sb.setCharAt(i, 'n');
            }
        }
        return sb.toString();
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
