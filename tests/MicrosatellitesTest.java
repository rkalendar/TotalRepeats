import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Random;
import java.util.Set;

/** The microsatellites: the search against a plain one and a full alignment, and the table. */
final class MicrosatellitesTest {

    private static final String LEFT = "gcttaggcatcgtcagtacg", RIGHT = "ggattccagtcctgaaccgt";
    private static final int[] LEAST = Microsatellites.MIN_UNITS;

    private MicrosatellitesTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("Microsatellites");
        places();
        limits();
        rivals();
        classes();
        plainSearch();
        longSequence();
        table();
        files();
    }

    private static List<Microsatellites.Locus> find(String s, int... least) {
        return new Microsatellites(least.length == 0 ? LEAST : least).find(s);
    }

    /** Start, end, motif, longest stretch, matches and errors, counted from 1. */
    private static String text(List<Microsatellites.Locus> loci) {
        final StringBuilder b = new StringBuilder();
        for (Microsatellites.Locus l : loci) {
            b.append(b.isEmpty() ? "" : "; ").append(l.start() + 1).append('-').append(l.end()).append(' ').append(l.motif())
                    .append(' ').append(l.perfect()).append(' ').append(l.matches()).append('+').append(l.errors());
        }
        return b.toString();
    }

    private static String within(String repeat) {
        return text(find(LEFT + repeat + RIGHT));
    }

    private static void places() {
        TestRunner.eq("units of one base", "21-34 A 14 14+0", within("a".repeat(14)));
        TestRunner.eq("units of two, the last one not whole", "21-41 CA 21 21+0", within("ca".repeat(10) + "c"));
        TestRunner.eq("the base before a repeat belongs to it when it fits", "20-41 GA 22 22+0", within("ag".repeat(10) + "ac"));
        TestRunner.eq("units of three", "21-41 CAT 21 21+0", within("cat".repeat(7)));
        TestRunner.eq("units of four", "21-48 TATC 28 28+0", within("tatc".repeat(7)));
        TestRunner.eq("units of five", "21-45 AAAAC 25 25+0", within("aaaac".repeat(5)));
        TestRunner.eq("units of six", "21-50 TTAGGC 30 30+0", within("ttaggc".repeat(5)));
        TestRunner.eq("letters in upper case", "21-41 CAT 21 21+0", text(find((LEFT + "cat".repeat(7) + RIGHT).toUpperCase(Locale.ROOT))));
        TestRunner.eq("at both ends of a sequence", "1-24 AC 24 24+0; 65-84 TCTA 20 20+0", text(find("ac".repeat(12) + LEFT + RIGHT + "tcta".repeat(5))));
        TestRunner.eq("a sequence that is nothing else", "1-12 GT 12 12+0", text(find("gtgtgtgtgtgt")));
        TestRunner.eq("another base instead of one", "21-54 CA 20 33+1", within("ca".repeat(10) + "ta" + "ca".repeat(6)));
        TestRunner.eq("a base more", "21-48 CAT 15 27+1", within("cat".repeat(5) + "g" + "cat".repeat(4)));
        TestRunner.eq("a base less", "21-46 CAT 15 26+1", within("cat".repeat(5) + "at" + "cat".repeat(3)));
        TestRunner.eq("the longest stretch is not the first one", "21-54 CAT 18 33+1", within("cat".repeat(5) + "g" + "cat".repeat(6)));
        TestRunner.eq("a few other bases end a repeat", "21-36 CA 16 16+0; 45-60 CA 16 16+0", within("ca".repeat(8) + "ggtgtttg" + "ca".repeat(8)));
        TestRunner.eq("half a unit less is three bases", "20-80 GTACTG 32 61+3", within("tactgg".repeat(5) + "tggtac".repeat(5)));
        TestRunner.eq("a short repeat does not take in a long one that did not reach it", "21-31 A 11 11+0; 34-43 A 10 10+0", within("a".repeat(11) + "cc" + "a".repeat(10)));
        TestRunner.eq("ambiguous bases are no part of a repeat", "21-34 CA 14 14+0; 45-58 CA 14 14+0", within("ca".repeat(7) + "n".repeat(10) + "ca".repeat(7)));
        TestRunner.eq("nothing in a gap", "", text(find("n".repeat(100))));
        TestRunner.eq("nothing in an empty sequence", "", text(find("")));
        TestRunner.eq("nor in one shorter than a unit", "", text(find("ac")));
        final Microsatellites.Locus l = find(LEFT + "ca".repeat(10) + "t" + "a" + "ca".repeat(6) + RIGHT).get(0);
        TestRunner.ok("the purity", Math.abs(l.purity() - 100.0 * 33 / 34) < 1e-9);
    }

    private static void limits() {
        final String[] motifs = {"a", "ca", "cag", "gata", "ccttg", "ttaggc"};
        int wrong = 0;
        for (int p = 1; p <= 6; p++) {
            final String unit = motifs[p - 1];
            for (int units = 2; units < 14; units++) {
                // the letters around cannot be taken for a part of it
                final String s = LEFT + "n" + unit.repeat(units) + "n" + RIGHT;
                wrong += find(s).size() == (units >= LEAST[p - 1] ? 1 : 0) ? 0 : 1;
                wrong += find(s, 7, 4, 3, 3, 4, 3).size() == (units >= new int[]{7, 4, 3, 3, 4, 3}[p - 1] ? 1 : 0) ? 0 : 1;
                final int[] without = LEAST.clone();
                without[p - 1] = 0;
                wrong += find(s, without).size();
            }
        }
        TestRunner.eq("the fewest units of every length, as usual, as chosen, and none", 0, wrong);

        TestRunner.eq("limits with slashes", new int[]{10, 6, 5, 5, 5, 5}, Microsatellites.minUnits("10/6/5/5/5/5"));
        TestRunner.eq("with commas and spaces, 0 leaves one out", new int[]{0, 8, 5, 4, 3, 3}, Microsatellites.minUnits(" 0, 8, 5, 4, 3, 3 "));
        int taken = 0;
        for (String s : new String[]{"", "10", "10/6/5/5/5", "10/6/5/5/5/5/5", "10/6/5/5/5/x", "10/6/5/5/5/-5", "5/6/5/5/5/5", "10/2/5/5/5/5", "10/6/5/5/5/2", "10//5/5/5/5", "10/6/5/5/5/99999999999"}) {
            taken += Microsatellites.minUnits(s) == null ? 0 : 1;
        }
        TestRunner.eq("anything else is none", 0, taken);
    }

    private static void rivals() {
        TestRunner.eq("two repeats side by side", "21-36 CT 16 16+0; 37-54 GA 18 18+0", within("ct".repeat(8) + "ga".repeat(9) + "c"));
        TestRunner.eq("two that share two bases", "22-47 TCTG 26 26+0; 46-65 TCAA 20 20+0", within("a" + "tctg".repeat(6) + "tcaa".repeat(5)));
        TestRunner.eq("less than a half shared with a better one", "22-33 A 12 12+0; 30-64 AAAAG 35 35+0", within("c" + "a".repeat(12) + "g" + "aaaag".repeat(6)));
        TestRunner.eq("a unit is not listed as two of it", "21-44 CA 24 24+0", within("caca".repeat(6)));
        // the row of A goes on into the longer repeat, and for the most part lies in it
        TestRunner.eq("the stretch without an error stays when its errors lie in a better one", "24-34 A 11 11+0",
                within("ctc" + "a".repeat(11) + "gaaaaaagaaagaaagaaagaaagaagg").split("; ")[0]);
    }

    private static void classes() {
        TestRunner.eq("turns and both strands", "AC AC AC AC", String.join(" ", Arrays.stream(new String[]{"CA", "AC", "GT", "TG"}).map(Microsatellites::classOf).toList()));
        TestRunner.eq("motifs of their own complement", "AT CG ACGT", String.join(" ", Arrays.stream(new String[]{"TA", "GC", "TACG"}).map(Microsatellites::classOf).toList()));
        TestRunner.eq("the longest", "AACCCT", Microsatellites.classOf("TTAGGG"));
        final int[] classes = new int[7];
        for (int p = 1; p <= 4; p++) {
            final Set<String> all = new HashSet<>();
            for (int m = 0; m < 1 << 2 * p; m++) {
                final StringBuilder b = new StringBuilder();
                for (int i = 0; i < p; i++) {
                    b.append("ACGT".charAt(m >>> 2 * i & 3));
                }
                if (primitive(b.toString())) {
                    all.add(Microsatellites.classOf(b.toString()));
                }
            }
            classes[p] = all.size();
        }
        TestRunner.eq("so many classes there are of 1 to 4 bases", new int[]{0, 2, 4, 10, 33, 0, 0}, classes);
    }

    private static boolean primitive(String m) {
        return (m + m).indexOf(m, 1) == m.length();
    }

    /** Sequences full of repeats with errors: nothing that a plain search finds is missing, and every locus is what it says. */
    private static void plainSearch() {
        int perfect = 0, lost = 0, other = 0, short_ = 0, alignment = 0, loci = 0, strands = 0;
        for (int seed = 1; seed <= 6; seed++) {
            final String s = repeats(20_000, seed);
            final List<Microsatellites.Locus> found = find(s);
            loci += found.size();
            final boolean[] taken = new boolean[s.length()];
            for (Microsatellites.Locus l : found) {
                Arrays.fill(taken, l.start(), l.end(), true);
                final int p = l.motif().length();
                final String x = s.substring(l.start(), l.end());
                short_ += l.perfect() < p * LEAST[p - 1] || !s.substring(l.core(), l.core() + l.perfect() - p).equals(s.substring(l.core() + p, l.core() + l.perfect())) ? 1 : 0;
                other += x.toUpperCase(Locale.ROOT).startsWith(l.motif().substring(0, 1)) ? 0 : 1;
                alignment += align(x, l.motif().toLowerCase(Locale.ROOT)) == l.score() ? 0 : 1;
            }
            for (int p = 1; p <= 6; p++) {
                for (int i = 0; i + p <= s.length();) {
                    int end = i + p;
                    while (end < s.length() && s.charAt(end) == s.charAt(end - p) && s.charAt(end) != 'n') {
                        end++;
                    }
                    if (end - i >= p * LEAST[p - 1] && primitive(s.substring(i, i + p))) {
                        perfect++;
                        int covered = 0;
                        for (int j = i; j < end; j++) {
                            covered += taken[j] ? 1 : 0;
                        }
                        lost += 2 * covered < end - i ? 1 : 0;
                    }
                    i = Math.max(i + 1, end - p + 1);
                }
            }
            strands += Math.abs(find(Dna.ComplementDNA(s).toLowerCase(Locale.ROOT)).size() - found.size());
        }
        TestRunner.ok("enough of them: " + perfect + ", " + loci, perfect > 900 && loci > 900);
        TestRunner.eq("repeats without an error that are not in the list", 0, lost);
        TestRunner.eq("loci whose longest stretch is none, or too short", 0, short_);
        TestRunner.eq("motifs that do not begin with the locus", 0, other);
        TestRunner.eq("loci with more errors than a full alignment has", 0, alignment);
        TestRunner.ok("nearly as many on the other strand: " + strands, strands <= loci / 200);
    }

    /** The best score of {@code x} against a piece of the endless row of {@code m}, in full. */
    private static int align(String x, String m) {
        final int n = x.length(), w = n + n / 4 + 2 * m.length() + 8;
        int[] d = new int[w + 1], e = new int[w + 1];
        for (int i = 1; i <= n; i++) {
            e[0] = d[0] - 5;
            for (int j = 1; j <= w; j++) {
                e[j] = Math.max(d[j - 1] + (x.charAt(i - 1) == m.charAt((j - 1) % m.length()) ? 1 : -5), Math.max(d[j], e[j - 1]) - 5);
            }
            final int[] t = d;
            d = e;
            e = t;
        }
        return Arrays.stream(d).max().getAsInt();
    }

    private static String repeats(int n, int seed) {
        final Random r = new Random(seed);
        final StringBuilder b = new StringBuilder();
        while (b.length() < n) {
            final int p = 1 + r.nextInt(6), units = 2 + r.nextInt(12);
            final String unit = letters(r, p);
            for (int i = 0; i < units * p; i++) {
                final int q = r.nextInt(100);
                b.append(q < 3 ? "" : q < 6 ? letters(r, 1) + unit.charAt(i % p) : q < 9 ? letters(r, 1) : q < 10 ? "n" : unit.substring(i % p, i % p + 1));
            }
            b.append(letters(r, r.nextInt(2) * r.nextInt(20)));
        }
        return b.toString();
    }

    private static String letters(Random r, int n) {
        final StringBuilder b = new StringBuilder();
        for (int i = 0; i < n; i++) {
            b.append("acgt".charAt(r.nextInt(4)));
        }
        return b.toString();
    }

    /** What lies across the borders of the pieces that different threads look through is found whole. */
    private static void longSequence() {
        final int piece = 1 << 20;
        final String s = letters(new Random(4), 2 * piece + 5000).replace("aaaaaaa", "aaacaaa");
        final List<Microsatellites.Locus> usual = find(s);
        final StringBuilder b = new StringBuilder(s);
        final List<String> planted = new ArrayList<>();
        plant(b, planted, piece - 36, "gata", 36);
        plant(b, planted, 2 * piece - 17, "cag", 36);
        final List<Microsatellites.Locus> found = find(b.toString());
        found.removeAll(usual);
        int right = 0;
        for (Microsatellites.Locus l : found) {
            right += planted.contains(l.start() + " " + l.end()) ? 1 : 0;
        }
        TestRunner.eq("planted repeats of a long sequence", planted.size(), right);
        TestRunner.eq("and nothing else", planted.size(), found.size());
        int same = 0;
        for (int shift = 1; shift <= 12; shift++) {          // the border at every base of a unit
            final StringBuilder c = new StringBuilder(s);
            plant(c, new ArrayList<>(), piece - 30 - shift, "ttaggc", 36);
            final List<Microsatellites.Locus> x = find(c.toString());
            x.removeAll(usual);
            same += x.size() == 1 && x.get(0).start() == piece - 30 - shift && x.get(0).length() == 36 && x.get(0).perfect() == 36 ? 1 : 0;
        }
        TestRunner.eq("a border at any place of a repeat", 12, same);
    }

    /** Puts a repeat between two ambiguous bases. */
    private static void plant(StringBuilder b, List<String> planted, int at, String unit, int length) {
        final String repeat = "n" + unit.repeat(length / unit.length()) + "n";
        b.replace(at - 1, at - 1 + repeat.length(), repeat);
        planted.add(at + " " + (at + length));
    }

    // ── the table ───────────────────────────────────────────────────────────

    private static List<int[]> clusters(int[]... rows) {
        return List.of(rows);
    }

    private interface Work {
        void run() throws Exception;
    }

    private static String printed(Work work) throws Exception {
        final PrintStream before = System.out;
        final ByteArrayOutputStream text = new ByteArrayOutputStream();
        System.setOut(new PrintStream(text, true, StandardCharsets.UTF_8));
        try {
            work.run();
        } finally {
            System.setOut(before);
        }
        return text.toString(StandardCharsets.UTF_8);
    }

    private static List<String> rows(String s, List<int[]>clusters, int[] refclust, String[] refsname) throws Exception {
        final Path dir = Files.createTempDirectory("microsat");
        printed(() -> {
            try (MicrosatelliteTable t = new MicrosatelliteTable(new Microsatellites(LEAST))) {
                t.add(dir.resolve("x").toString(), "chr 1", s, clusters, refclust, refsname);
            }
        });
        final Path file = dir.resolve("x.microsat.tsv");
        final List<String> rows = Files.readAllLines(file, StandardCharsets.UTF_8);
        Files.delete(file);
        Files.delete(dir);
        return rows;
    }

    /** The last two columns of the only locus, at 1001-1020, when there are such blocks. */
    private static String beside(int[]... rows) throws Exception {
        final String s = letters(new Random(9), 1000).replace("gg", "gc") + "ca".repeat(10) + "gg" + letters(new Random(8), 1000);
        final List<String> all = rows(s, clusters(rows), new int[]{0, 0, 0, 0, 0, 2}, new String[]{"L1", "Alu/SINE"});
        final String[] c = all.get(1).split("\t", -1);
        return all.size() == 2 && c[1].equals("1001") && c[2].equals("1020") ? c[10] + "|" + c[11] : all.toString();
    }

    private static void table() throws Exception {
        final List<String> t = rows(LEFT + "ca".repeat(10) + "ta" + "ca".repeat(6) + "c" + RIGHT, clusters(new int[0], new int[0]), null, null);
        TestRunner.eq("the columns", "Seqid\tStart\tStop\tLength\tUnit\tMotif\tClass\tUnits\tPerfectUnits\tPurity\tClusterID\tRepeat", t.get(0));
        TestRunner.eq("a row", "chr 1\t21\t55\t35\t2\tCA\tAC\t17.5\t10\t97.1\t\t", t.get(1));

        final int[] none = {};
        TestRunner.eq("no block near", "|", beside(none, new int[]{100, 700}, new int[]{1200, 80}));
        TestRunner.eq("in a block", "3|CRP", beside(none, none, new int[]{900, -300}));
        TestRunner.eq("an STR block is no repeat here", "|", beside(new int[]{990, 60}, none, none));
        TestRunner.eq("a dispersed repeat", "2|UCRP", beside(none, new int[]{900, 300}, none));
        TestRunner.eq("a family of the library", "5|2:Alu/SINE", beside(none, none, none, none, new int[]{900, 300}));
        TestRunner.eq("100 bp before it", "3|CRP", beside(none, none, new int[]{800, 100}));
        TestRunner.eq("101 bp before it", "|", beside(none, none, new int[]{799, 100}));
        TestRunner.eq("100 bp behind it", "3|CRP", beside(none, none, new int[]{1120, 100}));
        TestRunner.eq("101 bp behind it", "|", beside(none, none, new int[]{1121, 100}));
        TestRunner.eq("the nearer of two", "4|CRP", beside(none, none, new int[]{850, 100}, new int[]{1060, 90}));
        TestRunner.eq("the one with the most of it", "4|CRP", beside(none, none, new int[]{900, 105}, new int[]{1005, 90}));
        TestRunner.eq("a long block that began far before others", "3|CRP", beside(none, new int[]{100, 50, 200, 60}, new int[]{50, 1200}, new int[]{300, 80, 500, 80}));
    }

    /** Several files, each with its records in order, however the threads finish. */
    private static void files() throws Exception {
        final Path dir = Files.createTempDirectory("microsat");
        final Random r = new Random(5);
        final List<List<String>> want = List.of(new ArrayList<>(), new ArrayList<>());
        final String log = printed(() -> {
            try (MicrosatelliteTable t = new MicrosatelliteTable(new Microsatellites(LEAST))) {
                for (int i = 0; i < 60; i++) {
                    final int file = i < 40 ? 0 : 1, n = i % 7 == 0 ? 200_000 : 10;
                    final String s = letters(r, n).replace("aaaa", "aaca").replace("tttt", "ttgt") + "n" + "ca".repeat(8) + "n";
                    for (Microsatellites.Locus l : find(s)) {
                        want.get(file).add("r" + i + " " + (l.start() + 1) + " " + l.motif());
                    }
                    t.add(dir.resolve("f" + file).toString(), "r" + i, s, clusters(new int[0]), null, null);
                }
            }
        });
        for (int f = 0; f < 2; f++) {
            final Path file = dir.resolve("f" + f + MicrosatelliteTable.SUFFIX);
            TestRunner.eq("the records of file " + f + " in order", String.join(",", want.get(f)),
                    String.join(",", Files.readAllLines(file).stream().skip(1).map(x -> x.split("\t")).map(x -> x[0] + " " + x[1] + " " + x[5]).toList()));
            TestRunner.ok("its number is printed", log.contains("Microsatellites: " + want.get(f).size() + ", "));
            Files.delete(file);
        }
        final Path one = dir.resolve("g");
        final String summary = printed(() -> {
            try (MicrosatelliteTable t = new MicrosatelliteTable(new Microsatellites(LEAST))) {
                t.add(one.toString(), "a", "n".repeat(500) + "ca".repeat(10) + "gg" + "a".repeat(18), clusters(new int[0]), null, null);
                t.add(one.toString(), "b", LEFT + RIGHT + LEFT, clusters(new int[0]), null, null);
            }
        });
        TestRunner.ok("the summary counts no gaps: " + summary.strip(), summary.contains("Microsatellites: 2, 20000.0 per Mb, 38.00% of the sequence; units of 1-6 bp: 1 / 1 / 0 / 0 / 0 / 0"));
        final String shared = printed(() -> {
            try (MicrosatelliteTable t = new MicrosatelliteTable(new Microsatellites(LEAST))) {
                t.add(one.toString(), "a", "a" + "tctg".repeat(6) + "tcaa".repeat(5) + "g", clusters(new int[0]), null, null);
            }
        });
        TestRunner.ok("nor a base twice: " + shared.strip(), shared.contains("Microsatellites: 2, 43478.3 per Mb, 95.65% of"));
        Files.delete(Path.of(one + MicrosatelliteTable.SUFFIX));
        Files.delete(dir);
    }
}
