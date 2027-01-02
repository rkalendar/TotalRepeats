import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import java.util.stream.Collectors;
import static java.nio.charset.StandardCharsets.UTF_8;

/** The units of a microsatellite in several genomes: genomes put together from known pieces. */
final class MicrosatelliteAllelesTest {

    private MicrosatelliteAllelesTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("MicrosatelliteAlleles");
        table();
        noTable();
        units();
        neighbours();
        oneSide();
        ends();
        records();
        random();
    }

    private static MicrosatelliteAlleles alleles(int[] genomes, String[] names, boolean parallel, String... records) {
        final String[] recordNames = new String[records.length];
        Arrays.setAll(recordNames, i -> "chr" + (i + 1));
        return new MicrosatelliteAlleles(new SeqStore(records), recordNames, genomes, names, new Microsatellites(Microsatellites.MIN_UNITS), parallel);
    }

    /** Every record is a genome: A, B, C ... */
    private static List<MicrosatelliteAlleles.Row> rows(String... genomes) {
        final int[] of = new int[genomes.length];
        Arrays.setAll(of, i -> i);
        final String[] names = new String[genomes.length];
        Arrays.setAll(names, i -> String.valueOf((char) ('A' + i)));
        return alleles(of, names, true, genomes).rows();
    }

    /** The motif, the genome that is listed and the length in every genome, or ? where it is unknown. */
    private static String text(List<MicrosatelliteAlleles.Row> rows) {
        return rows.stream().map(r -> r.locus.motif() + " " + (char) ('A' + r.genome) + Arrays.stream(lengths(r))
                .mapToObj(n -> n < 0 ? " ?" : " " + n).collect(Collectors.joining())).collect(Collectors.joining("\n"));
    }

    private static long[] lengths(MicrosatelliteAlleles.Row r) {
        final long[] n = new long[r.from.length];
        Arrays.setAll(n, g -> r.from[g] < 0 ? -1 : r.to[g] - r.from[g]);
        return n;
    }

    /** Random letters without a microsatellite; the first and the last do not go on with a repeat of a and c. */
    private static String dna(Random r, int length) {
        final Microsatellites search = new Microsatellites(Microsatellites.MIN_UNITS);
        while (true) {
            final StringBuilder b = new StringBuilder(length).append('g');
            while (b.length() < length - 1) {
                b.append("acgt".charAt(r.nextInt(4)));
            }
            final String s = b.append('g').toString();
            if (search.find(s).isEmpty()) {
                return s;
            }
        }
    }

    /** All columns, with a genome on the other strand, an allele of no unit, one of few and a genome without the place. */
    private static void table() throws Exception {
        final Random r = new Random(1);
        final String[] u = new String[4];
        Arrays.setAll(u, i -> dna(r, 1000));
        final String a = u[0] + "ac".repeat(10) + u[1] + "aac".repeat(6) + u[2] + "a".repeat(12) + u[3];
        final String b = Dna.ComplementDNA(u[0] + "ac".repeat(13) + "a" + u[1] + u[2] + "a".repeat(5) + u[3]);
        final String c = u[1] + "aac".repeat(6) + u[2] + "a".repeat(12) + u[3];
        // ClusterID 1 is for STRs; 2 = UCRP, then the families: one 100 bp before aac, one 101 bp behind it
        final List<int[]> clusters = List.of(new int[]{1000, 20}, new int[]{1030, 50}, new int[]{}, new int[]{}, new int[]{1900, 20, 2139, -200});
        final Path dir = Files.createTempDirectory("totalrepeats-alleles");
        final String base = dir.resolve("r").toString();
        final Path file = Path.of(base + MicrosatelliteAlleles.SUFFIX);
        try {
            for (boolean parallel : new boolean[]{true, false}) {
                final PrintStream old = System.out;
                final ByteArrayOutputStream log = new ByteArrayOutputStream();
                System.setOut(new PrintStream(log, true, UTF_8));
                try {
                    alleles(new int[]{0, 1, 2}, new String[]{"A.fa", "B\t.fa", "C.fa"}, parallel, a, b, c)
                            .write(base, i -> clusters, new int[]{0, 0, 0, 0, 0, 1}, new String[]{"GYPSY1"});
                } finally {
                    System.setOut(old);
                }
                TestRunner.eq("the table, " + (parallel ? "many threads" : "one thread"), String.join("\n",
                        "ID\tGenome\tSeqid\tStart\tStop\tLength\tUnit\tMotif\tClass\tUnits\tPurity\tClusterID\tRepeat\tKnown\tAlleles\tMinUnits\tMaxUnits"
                        + "\tA.fa\tB .fa\tC.fa\tA.fa:site\tB .fa:site\tC.fa:site",
                        "1\tA.fa\tchr1\t1001\t1020\t20\t2\tAC\tAC\t10.0\t100.0\t2\tUCRP\t2\t2\t10.0\t13.5\t10.0\t13.5\t?\tchr1:1001-1020\tchr2:3006-3032\t-",
                        "2\tA.fa\tchr1\t2021\t2038\t18\t3\tAAC\tAAC\t6.0\t100.0\t5\t1:GYPSY1\t3\t2\t0.0\t6.0\t6.0\t0.0\t6.0\tchr1:2021-2038\tchr2:2005\tchr3:1001-1018",
                        "3\tA.fa\tchr1\t3039\t3050\t12\t1\tA\tA\t12.0\t100.0\t\t\t3\t2\t5.0\t12.0\t12.0\t5.0\t12.0\tchr1:3039-3050\tchr2:1001-1005\tchr3:2019-2030") + "\n",
                        Files.readString(file, UTF_8));
                TestRunner.ok("the summary counts them", log.toString(UTF_8).contains("Microsatellites with a place in two genomes or more: 3, in all 3: 2;"
                        + " the length differs in 3 (100.0%); units of 1-6 bp: 1 of 1 / 1 of 1 / 1 of 1 / 0 of 0 / 0 of 0 / 0 of 0"));
            }
        } finally {
            Files.deleteIfExists(file);
            Files.delete(dir);
        }
    }

    private static void noTable() throws Exception {
        final Random r = new Random(2);
        final Path dir = Files.createTempDirectory("totalrepeats-alleles");
        final PrintStream old = System.out;
        final ByteArrayOutputStream log = new ByteArrayOutputStream();
        System.setOut(new PrintStream(log, true, UTF_8));
        try {
            alleles(new int[]{0, 1}, new String[]{"A", "B"}, true, dna(r, 2000) + "ac".repeat(12) + dna(r, 2000), dna(r, 2000) + "ac".repeat(12) + dna(r, 2000))
                    .write(dir.resolve("r").toString(), i -> List.of(), null, null);
        } finally {
            System.setOut(old);
        }
        TestRunner.ok("genomes without a common place have no table", !Files.exists(dir.resolve("r" + MicrosatelliteAlleles.SUFFIX)));
        TestRunner.ok("and that is said", log.toString(UTF_8).contains("No microsatellite has its place in two of the genomes"));
        Files.delete(dir);
    }

    /** Alleles of all kinds of one place. */
    private static void units() {
        final Random r = new Random(3);
        final String u = dna(r, 1000), v = dna(r, 1000);
        for (String unit : new String[]{"a", "ac", "aac", "aaac", "aaaac", "aacagc"}) {
            final int p = unit.length();
            final String[] g = new String[7];
            final int[] units = {12, 12, 6, 13, 40, 1, 0};
            Arrays.setAll(g, i -> i % 2 == 0 ? u + unit.repeat(units[i]) + v : Dna.ComplementDNA(u + unit.repeat(units[i]) + v));
            TestRunner.eq("units of " + p + " bp", unit.toUpperCase() + " A" + Arrays.stream(units).mapToObj(n -> " " + n * p).collect(Collectors.joining()), text(rows(g)));
        }
        final String a = u + "ac".repeat(15) + v;
        TestRunner.eq("part of a unit more", "AC A 30 31", text(rows(a, u + "ac".repeat(15) + "a" + v)));
        TestRunner.eq("another letter within", "AC A 30 36", text(rows(a, u + "ac".repeat(7) + "gc" + "ac".repeat(10) + v)));
        TestRunner.eq("a letter more within", "AC A 30 31", text(rows(a, u + "ac".repeat(7) + "t" + "ac".repeat(8) + v)));
        TestRunner.eq("a longer one than the stretch that is searched", "", text(rows(a, u + "ac".repeat(3000) + v)));
        TestRunner.eq("a gap of the assembly in it", "", text(rows(a, u + "ac".repeat(5) + "n".repeat(10) + "ac".repeat(5) + v)));
        TestRunner.eq("one that ends at a gap of the assembly", "", text(rows(a, u + "ac".repeat(12) + "n".repeat(6) + v.substring(6))));
        final String gap = u.substring(0, 970) + "n".repeat(20) + u.substring(990);
        TestRunner.eq("a gap beside it in both genomes", "", text(rows(gap + "ac".repeat(15) + v, gap + "ac".repeat(15) + v)));
        TestRunner.eq("something else at its place", "", text(rows(a, u + dna(r, 30) + v)));
        TestRunner.eq("one letter in ten beside it is another", "AC A 30 24", text(rows(a, u.substring(0, 900) + changed(u.substring(900), 10)
                + "ac".repeat(12) + changed(v.substring(0, 100), 10) + v.substring(100))));
        TestRunner.eq("quite other letters on one side of it", "", text(rows(a, u.substring(0, 900) + dna(r, 100) + "ac".repeat(12) + v)));
    }

    /** One letter in so many is another one. */
    private static String changed(String s, int each) {
        final StringBuilder b = new StringBuilder(s);
        for (int i = each / 2; i < b.length(); i += each) {
            b.setCharAt(i, b.charAt(i) == 't' ? 'g' : 't');
        }
        return b.toString();
    }

    /** Repeats side by side: a change belongs to the one that has changed. */
    private static void neighbours() {
        final Random r = new Random(4);
        final String u = dna(r, 1000), v = dna(r, 1000);
        final String a = u + "ca".repeat(10) + "ta".repeat(12) + v;
        TestRunner.eq("the first is longer", "CA A 20 32\nAT A 25 25", text(rows(a, u + "ca".repeat(16) + "ta".repeat(12) + v)));
        TestRunner.eq("the second is longer", "CA A 20 20\nAT A 25 65", text(rows(a, u + "ca".repeat(10) + "ta".repeat(32) + v)));
        TestRunner.eq("one is longer, one shorter", "CA A 20 30\nAT A 25 15", text(rows(a, u + "ca".repeat(15) + "ta".repeat(7) + v)));
        TestRunner.eq("the other strand", "CA A 20 30\nAT A 25 15", text(rows(a, Dna.ComplementDNA(u + "ca".repeat(15) + "ta".repeat(7) + v))));
        TestRunner.eq("a neighbour that only one genome has in its list", "CA A 20 20\nAT B 7 25", text(rows(u + "ca".repeat(10) + "ta".repeat(3) + v, a)));
        TestRunner.eq("a neighbour too short for a list", "A A 11 10", text(rows(u + "tttttttt" + "a".repeat(11) + v, u + "ttttttttt" + "a".repeat(10) + v)));
        final String m = u + "aac".repeat(7) + "gtcagtct" + "aaag".repeat(8) + v;
        TestRunner.eq("with a few letters between them", "AAC A 21 30\nAAAG A 32 20", text(rows(m, u + "aac".repeat(10) + "gtcagtct" + "aaag".repeat(5) + v)));
    }

    /** Something long that only one genome has beside the place, so that one side alone must tell where it is. */
    private static void oneSide() {
        final Random r = new Random(5);
        final String u = dna(r, 2000), v = dna(r, 2000), e = dna(r, 9000);
        final String a = u + "ac".repeat(10) + v, late = v.substring(0, 60) + e + v.substring(60), early = u.substring(0, 1940) + e + u.substring(1940);
        // on both sides: what is left between the two insertions is in a chain with the rest
        for (String b : new String[]{u + "ac".repeat(14) + late, early + "ac".repeat(14) + v, early + "ac".repeat(14) + late}) {
            TestRunner.eq("a long insertion beside it", "AC A 20 28", text(rows(a, b)));
            TestRunner.eq("and in the other genome", "AC A 28 20", text(rows(b, a)));
            TestRunner.eq("on the other strand", "AC A 20 28", text(rows(a, Dna.ComplementDNA(b))));
        }
        final String near = u + "ac".repeat(14) + v.substring(0, 300) + e.substring(0, 1000) + v.substring(300);
        TestRunner.eq("a short one within the stretch that is searched", "AC A 20 28", text(rows(a, near)));
    }

    /** Places at the ends of a record. */
    private static void ends() {
        final Random r = new Random(6);
        final String u = dna(r, 2000), v = dna(r, 2000);
        for (int n : new int[]{0, 19, 20, 39, 41}) {
            final String tail = n == 0 ? "" : v.substring(0, n);
            final String whole = u + "ac".repeat(10) + v, cut = u + "ac".repeat(12) + tail;
            final String want = n < 20 ? "AC A 20 ?" : "AC A 20 24";
            TestRunner.eq(n + " bp up to the end", n < 20 ? "" : "AC A 24 20", text(rows(cut, whole)));
            TestRunner.eq(n + " bp from the beginning", n < 20 ? "" : "GT A 24 20", text(rows(Dna.ComplementDNA(cut), whole)));
            if (n >= 40) {
                TestRunner.eq(n + " bp up to the end of the other", want, text(rows(whole, cut)));
                TestRunner.eq(n + " bp from the beginning of the other", want, text(rows(whole, Dna.ComplementDNA(cut))));
            }
        }
        TestRunner.eq("an empty record", "AC A 20 22 ?", text(rows(u + "ac".repeat(10) + v, u + "ac".repeat(11) + v, "")));
    }

    /** Genomes of several records, and places that not every genome has in its list. */
    private static void records() {
        final Random r = new Random(7);
        final String u = dna(r, 1500), v = dna(r, 1500), w = dna(r, 1500), x = dna(r, 1500);
        final String[] s = {
            u + "ac".repeat(3) + v, w + "aac".repeat(8) + x,                         // genome A
            Dna.ComplementDNA(w + "aac".repeat(9) + x), u + "ac".repeat(9) + v,      // genome B
            u + "ac".repeat(11) + v + "g" + w + "aac".repeat(2) + x,                 // genome C
            w + "aac".repeat(2) + x};                                                // genome D
        final List<MicrosatelliteAlleles.Row> rows = alleles(new int[]{0, 0, 1, 1, 2, 3}, new String[]{"A", "B", "C", "D"}, true, s).rows();
        TestRunner.eq("each is listed once, with the first genome that has it", "AAC A 24 27 6 6\nAC B 6 18 22 ?", text(rows));
        TestRunner.eq("its record", 1, rows.getFirst().record);
        TestRunner.eq("and in the other genome", s[0].length() + s[1].length() + 1500, rows.getFirst().from[1]);
        // A and C have only 45 bp on each side in common, too little to compare them; B has the surroundings of both
        final String a = u + "ac".repeat(10) + v.substring(0, 45) + dna(r, 3000), b = u + "ac".repeat(11) + v, c = dna(r, 3000) + u.substring(1455) + "ac".repeat(12) + v;
        TestRunner.eq("A and C alone", "", text(rows(a, c)));
        TestRunner.eq("what A does not tell of C, B does", "AC A 20 22 24", text(rows(a, b, c)));
        TestRunner.eq("in another order", "AC A 24 22 20", text(rows(c, b, a)));
        TestRunner.eq("if B is the last, the rows of A and C become one", "AC A 20 24 22", text(rows(a, c, b)));
    }

    /** Many loci in a genome whose copies have other numbers of units and other letters in between. */
    private static void random() {
        final Random r = new Random(8);
        final String[] motifs = {"a", "ac", "ag", "at", "aac", "aag", "agc", "aaat", "agat", "aaaag", "aacagc"};
        final int loci = 400;
        final int[] fewest = {0, 10, 6, 5, 5, 5, 5};
        final StringBuilder a = new StringBuilder(), b = new StringBuilder(), c = new StringBuilder();
        final int[] at = new int[loci], inB = new int[loci], inC = new int[loci];
        final String[] unit = new String[loci];
        final List<Integer> changes = new ArrayList<>();
        for (int i = 0; i < loci; i++) {
            final String u = dna(r, 150 + r.nextInt(700));
            a.append(u);
            b.append(mutated(r, u, 1));
            c.append(mutated(r, u, 3));
            unit[i] = motifs[r.nextInt(motifs.length)];
            final int p = unit[i].length(), n = fewest[p] + 1 + r.nextInt(12);
            at[i] = a.length();
            inB[i] = Math.max(0, n + r.nextInt(9) - 4);
            inC[i] = Math.max(0, n + r.nextInt(25) - 12);
            a.append(unit[i].repeat(n));
            b.append(unit[i].repeat(inB[i]));
            c.append(unit[i].repeat(inC[i]));
            changes.add(n);
        }
        final String end = dna(r, 500);
        a.append(end);
        b.append(end);
        c.append(end);
        final List<MicrosatelliteAlleles.Row> rows = rows(a.toString(), Dna.ComplementDNA(b.toString()), c.toString());
        int found = 0, known = 0, right = 0, close = 0;
        for (MicrosatelliteAlleles.Row x : rows) {
            final int i = Arrays.binarySearch(at, (int) x.end), k = (i < 0 ? -i - 1 : i) - 1;      // the last one before its end
            if (x.genome != 0 || k < 0 || x.start > at[k] + 1) {
                continue;
            }
            found++;
            for (int g = 1; g < 3; g++) {
                if (x.from[g] >= 0) {
                    known++;
                    final long change = lengths(x)[g] - lengths(x)[0], want = (long) unit[k].length() * ((g == 1 ? inB : inC)[k] - changes.get(k));
                    right += change == want ? 1 : 0;
                    close += Math.abs(change - want) <= 2 ? 1 : 0;
                }
            }
        }
        TestRunner.ok("nearly all loci are in the table: " + found, found >= 0.98 * loci);
        TestRunner.ok("nearly all are found in the other genomes: " + known, known >= 0.99 * 2 * found);
        TestRunner.ok("most with the very length: " + right, right >= 0.96 * known);
        TestRunner.ok("nearly all but for two letters: " + close, close >= 0.985 * known);
    }

    /** So many letters in 100 are changed; one change in ten is a gap. */
    private static String mutated(Random r, String s, int percent) {
        final StringBuilder b = new StringBuilder();
        for (char c : s.toCharArray()) {
            if (r.nextInt(100) >= percent) {
                b.append(c);
            } else if (r.nextInt(10) > 0) {
                b.append("acgt".charAt(("acgt".indexOf(c) + 1 + r.nextInt(3)) % 4));
            } else if (r.nextBoolean()) {
                b.append(c).append("acgt".charAt(r.nextInt(4)));
            }
        }
        return b.toString();
    }
}
