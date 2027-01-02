import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;
import java.util.Random;
import java.util.TreeSet;
import static java.nio.charset.StandardCharsets.UTF_8;

/** Repeats that one genome has and another lacks: genomes put together from known pieces. */
final class RepeatInsertionsTest {

    private RepeatInsertionsTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("RepeatInsertions");
        table();
        kinds();
        gaps();
        records();
        random();
        anchors();
    }

    /** A genome of pieces; those of a family become blocks. */
    private static final class Genome {

        final StringBuilder s = new StringBuilder();
        final List<long[]> blocks = new ArrayList<>();         // start, length, cluster

        Genome add(String... pieces) {
            for (String p : pieces) {
                s.append(p);
            }
            return this;
        }

        Genome repeat(String element, int cluster) {
            blocks.add(new long[]{s.length(), element.length(), cluster});
            s.append(element);
            return this;
        }

        /** The other strand of all of it. */
        Genome turned() {
            final Genome g = new Genome();
            g.s.append(Dna.ComplementDNA(s.toString()));
            for (long[] b : blocks) {
                g.blocks.add(new long[]{s.length() - b[0] - Math.abs(b[1]), -b[1], b[2]});
            }
            return g;
        }
    }

    private static RepeatInsertions insertions(List<long[]> rows, int clusters, boolean parallel, int[] genomes, String[] names, Genome... records) {
        final String[] s = new String[records.length], recordNames = new String[records.length];
        final List<List<Long>> lists = new ArrayList<>();
        for (int c = 0; c < clusters; c++) {
            lists.add(new ArrayList<>());
        }
        long base = 0;
        for (int i = 0; i < s.length; i++) {
            s[i] = records[i].s.toString();
            recordNames[i] = "chr" + (i + 1);
            for (long[] b : records[i].blocks) {
                lists.get((int) b[2] - 1).addAll(List.of(base + b[0], b[1]));
            }
            base += s[i].length();
        }
        for (List<Long> l : lists) {
            rows.add(l.stream().mapToLong(Long::longValue).toArray());
        }
        return new RepeatInsertions(new SeqStore(s), recordNames, genomes, names,
                new int[]{0, 0, 0, 0, 0, 1}, new String[]{"GYPSY1\tGypsy"}, 80, parallel);
    }

    private static List<RepeatInsertions.Row> rows(Genome... genomes) {
        final List<long[]> rows = new ArrayList<>();
        final int[] of = new int[genomes.length];
        Arrays.setAll(of, i -> i);
        return insertions(rows, 5, true, of, names(genomes.length), genomes).rows(rows);
    }

    private static String[] names(int n) {
        final String[] names = new String[n];
        Arrays.setAll(names, i -> String.valueOf((char) ('A' + i)));
        return names;
    }

    private static String dna(Random r, int length) {
        final StringBuilder b = new StringBuilder(length);
        for (int i = 0; i < length; i++) {
            b.append("acgt".charAt(r.nextInt(4)));
        }
        return b.toString();
    }

    /** Random letters that begin and end with the given ones, so that no piece can be moved by chance. */
    private static String dna(Random r, int length, char first, char last) {
        return first + dna(r, length - 2) + last;
    }

    private static String states(RepeatInsertions.Row r) {
        return new String(r.state);
    }

    /** All columns of the table, with a genome on the other strand and one of two records. */
    private static void table() throws Exception {
        final Random r = new Random(1);
        final String[] u = new String[6];
        Arrays.setAll(u, i -> dna(r, 3000, 'c', 'c'));
        final String ltr = dna(r, 1500, 'a', 'a'), line = dna(r, 400, 'a', 'a');
        // ltr after ttgac is in A and B, line after ggatgtg in C only and on the other strand of B's record
        final Genome a = new Genome().add(u[0], "ttgac").repeat(ltr, 5).add("ttgac", u[1], "ggatgtg", u[2]);
        final Genome b = new Genome().add(u[0], "ttgac").repeat(ltr, 5).add("ttgac", u[1], "ggatgtg", u[2]).turned();
        final Genome c = new Genome().add(u[0], "ttgac", u[1], "ggatgtg").repeat(line, 3).add("ggatgtg", u[2]);
        c.blocks.getFirst()[1] *= -1;

        final Path dir = Files.createTempDirectory("totalrepeats-insertions");
        final String base = dir.resolve("r").toString();
        final Path file = Path.of(base + RepeatInsertions.SUFFIX);
        try {
            String one = null;
            for (boolean parallel : new boolean[]{true, false}) {
                final List<long[]> rows = new ArrayList<>();
                final RepeatInsertions in = insertions(rows, 5, parallel, new int[]{0, 1, 2}, new String[]{"A.fa", "B\t.fa", "C.fa"}, a, b, c);
                in.write(base, rows);
                final String text = Files.readString(file, UTF_8);
                if (one != null) {
                    TestRunner.eq("one thread writes the same", one, text);
                    TestRunner.ok("the summary counts them", in.summary(in.rows(rows)).contains(
                            "lacks: 2 (1912 bp, 2 families); with a target site duplication of 4-30 bp: 2; unknown in some genome: 0\n  A.fa: has 1, lacks 1\n"));
                    continue;
                }
                one = text;
                final int n = 3 * 3000 + 2 * 5 + 1500 + 7;
                TestRunner.eq("A has its length", n, a.s.length());
                TestRunner.eq("the table", String.join("\n",
                        RepeatInsertions.HEADER + "\tA.fa\tB .fa\tC.fa\tA.fa:site\tB .fa:site\tC.fa:site",
                        String.join("\t", "1", "A.fa", "chr1", "3006", "4510", "1505", "5", "1:GYPSY1 Gypsy", "+", "99.7", "5:1500", "exact", "5", "TTGAC",
                                "2", "1", "0", "1", "1", "0", "chr1:3006-4510", "chr2:" + (n - 4510 + 1) + "-" + (n - 3006 + 1), "chr3:3005"),
                        String.join("\t", "2", "C.fa", "chr3", "6013", "6419", "407", "3", "CRP", "-", "98.3", "3:400", "exact", "7", "GGATGTG",
                                "1", "2", "0", "0", "0", "1", "chr1:7517", "chr2:" + (n - 7517), "chr3:6013-6419"), ""), text);
            }
        } finally {
            Files.deleteIfExists(file);
            Files.deleteIfExists(dir);
        }
    }

    /** What is listed and what is not. */
    private static void kinds() {
        final Random r = new Random(2);
        final String[] u = new String[10];
        Arrays.setAll(u, i -> dna(r, 2000, 'c', 'c'));
        final String e = dna(r, 300, 'a', 'a'), f = dna(r, 200, 'a', 'a'), ltr = dna(r, 250, 'g', 'g'), inner = dna(r, 700, 't', 't');
        final Genome a = new Genome().add(u[0]).repeat(e, 3).add(u[1])                  // in both
                .add("tttt").repeat(dna(r, 60, 'a', 'a'), 3).add("tttt", u[2])          // too short
                .add("tttt", dna(r, 500, 'a', 'a'), "tttt", u[3])                       // no repeat
                .repeat(ltr, 4).repeat(inner, 3).repeat(ltr, 4).add(u[4])               // B has one of two long ends
                .add("tg").repeat(e, 3).repeat(f, 4).add(dna(r, 300, 'a', 'a'), "tg", u[5]);   // 500 of 802 bp are repeats
        a.add("tttt", dna(r, 150, 'a', 'a'));                                            // blocks on top of each other: 200 of 504 bp
        a.blocks.add(new long[]{a.s.length(), f.length(), 3});
        a.repeat(f, 4).add(dna(r, 150, 'a', 'a'), "tttt", u[6], "tttt").repeat("at".repeat(80) + "a", 1).add("tttt", u[7]);   // an STR
        // 78 bp, and 4 bp more beside them
        a.repeat(dna(r, 78, 'a', 'a'), 3).add(u[8].substring(0, 12), "gggg", u[8].substring(12));
        final Genome b = new Genome().add(u[0]).repeat(e, 3).add(u[1], "tttt", u[2], "tttt", u[3]).repeat(ltr, 4)
                .add(u[4], "tg", u[5], "tttt", u[6], "tttt", u[7], u[8]);
        final List<RepeatInsertions.Row> rows = rows(a, b);
        TestRunner.eq("only repeats of the least length are listed", 2, rows.size());
        final RepeatInsertions.Row solo = rows.get(0), mixed = rows.get(1);
        TestRunner.eq("a pair of long ends and what is between them", 950, (int) solo.piece.length());
        TestRunner.eq("one of the long ends is the direct repeat", 250, solo.piece.repeat());
        TestRunner.eq("its family is that of most of it", 3, solo.family);
        TestRunner.eq("a piece of two families", "{3=300, 4=200}", mixed.families.toString());
        TestRunner.eq("its share of repeats", 62, (int) (100 * mixed.repeats));
        TestRunner.eq("a direct repeat of two letters", 2, mixed.piece.repeat());
        TestRunner.eq("the genomes the other way round give the same", 2, rows(b, a).size());
        TestRunner.eq("nothing differs between a genome and itself", 0, rows(a, a).size());
        TestRunner.eq("nothing is said of unrelated genomes", 0,
                rows(a, new Genome().add(dna(r, 9000)).repeat(e, 3).add(dna(r, 9000))).size());
        TestRunner.eq("nor of places where both have something else", 0, rows(new Genome().add(u[0]).repeat(f + e, 3).add(u[1]),
                new Genome().add(u[0], dna(r, 300), u[1])).size());
    }

    /** Unknown sequence, a place that one genome does not have at all, and ends that are not certain. */
    private static void gaps() {
        final Random r = new Random(3);
        final String[] u = new String[4];
        Arrays.setAll(u, i -> dna(r, 2000, 'c', 'c'));
        final String e = dna(r, 600, 'a', 'a');
        final Genome a = new Genome().add(u[0], "gattg").repeat(e, 3).add("gattg", u[1]);
        final Genome b = new Genome().add(u[0], "gattg", u[1]);
        final Genome gap = new Genome().add(u[0], "n".repeat(15), u[1]);
        final Genome few = new Genome().add(u[0], "gannng", u[1]);
        final Genome filled = new Genome().add(u[0], "gattg", "n".repeat(600), "gattg", u[1]);
        final Genome other = new Genome().add(u[2], u[3]);
        final List<RepeatInsertions.Row> rows = rows(a, b, gap, few, filled, other);
        TestRunner.eq("one place", 1, rows.size());
        TestRunner.eq("unknown where the genome has a gap or not the place", "10?0??", states(rows.getFirst()));
        TestRunner.eq("a gap in the only other genome", 0, rows(a, gap).size());

        // a genome whose contigs end there
        final List<long[]> blocks = new ArrayList<>();
        TestRunner.eq("unknown where two records meet", "10?", states(insertions(blocks, 5, true, new int[]{0, 1, 2, 2}, names(3), a, b,
                new Genome().add(u[0], "gattg"), new Genome().add(u[1])).rows(blocks).getFirst()));

        // the sequence before the place is another one in A and C than in B and D, but for the last 200 bases
        final StringBuilder unlike = new StringBuilder(dna(r, 200));
        final String near200 = unlike.toString();
        for (int i = 3; i < 180; i += 9) {
            unlike.setCharAt(i, unlike.charAt(i) == 'a' ? 'c' : 'a');
        }
        final Genome a2 = new Genome().add(u[2], near200, "gattg").repeat(e, 3).add("gattg", u[1]), c2 = new Genome().add(u[2], near200, "gattg", u[1]);
        final Genome b2 = new Genome().add(u[3], near200, "gattg").repeat(e, 3).add("gattg", u[1]), d2 = new Genome().add(u[3], unlike.toString(), "gattg", u[1]);
        TestRunner.eq("A alone tells nothing of D", "1?", rows(a2, d2).isEmpty() ? "1?" : states(rows(a2, d2).getFirst()));
        final List<RepeatInsertions.Row> four = rows(a2, b2, c2, d2);
        TestRunner.eq("one row", 1, four.size());
        TestRunner.eq("what B tells of D is added to the row of A", "1100", states(four.getFirst()));

        final Genome changed = new Genome().add(u[0], dna(r, 30), u[1]);
        final RepeatInsertions.Row near = rows(a, changed).getFirst();
        TestRunner.ok("other letters at the place: the ends are not exact", !near.piece.exact());
        TestRunner.ok("but the length is that of the difference", Math.abs(near.piece.length() - 580) <= 20);
    }

    /** A genome of several records, and elements at different places of the genomes. */
    private static void records() {
        final Random r = new Random(4);
        final String[] u = new String[4];
        Arrays.setAll(u, i -> dna(r, 2000, 'c', 'c'));
        final String e = dna(r, 900, 'a', 'a');
        // the only copy of e is in record 1 of A and in record 2 of B, where the records are swapped
        final Genome a1 = new Genome().add(u[0], "catt").repeat(e, 3).add("catt", u[1]), a2 = new Genome().add(u[2], "gg", u[3]);
        final Genome b1 = new Genome().add(u[2], "gg").repeat(e, 3).add("gg", u[3]), b2 = new Genome().add(u[0], "catt", u[1]);
        final List<long[]> blocks = new ArrayList<>();
        final List<RepeatInsertions.Row> rows = insertions(blocks, 5, true, new int[]{0, 0, 1, 1}, names(2), a1, a2, b1, b2).rows(blocks);
        TestRunner.eq("an element that changed its place is missing twice", 2, rows.size());
        TestRunner.eq("its place in A", 2004, rows.get(0).piece.start());
        TestRunner.eq("its place in B", a1.s.length() + a2.s.length() + 2002, rows.get(1).piece.start());
        TestRunner.eq("states of the first", "10", states(rows.get(0)));
        TestRunner.eq("states of the second", "01", states(rows.get(1)));
        // the element is at the end of a record of B, so nothing tells what follows there
        final Genome c = new Genome().add(u[0]).repeat(e, 3).add(u[1]), d = new Genome().add(u[0], u[1]);
        blocks.clear();
        final List<RepeatInsertions.Row> cut = insertions(blocks, 5, true, new int[]{0, 1, 1, 2}, names(3), c, new Genome().add(u[0]).repeat(e, 3), new Genome().add(u[1]), d).rows(blocks);
        TestRunner.eq("both sides must be in one record", "1?0", states(cut.getFirst()));
        // another element of the same length at the same place, also where the genomes are turned
        final String f = dna(r, 900, 'g', 'g');
        final List<RepeatInsertions.Row> two = rows(c, new Genome().add(u[0]).repeat(f, 4).add(u[1]), d);
        TestRunner.eq("two elements at one place are two rows", 2, two.size());
        TestRunner.eq("the first is not in the genome with the other", "1?0", states(two.get(0)));
        TestRunner.eq("nor the other way round", "?10", states(two.get(1)));
        final Genome other = new Genome().add(u[0]).repeat(f, 4).add(u[1]);
        TestRunner.eq("nor on the other strand", "1?0", states(rows(c, other.turned(), d).getFirst()));
        final String half = e.substring(0, 450) + f.substring(450), rest = f.substring(0, 450) + e.substring(450);
        TestRunner.eq("one end is enough", "110", states(rows(c, new Genome().add(u[0], half, u[1]).turned(), d).getFirst()));
        TestRunner.eq("either end", "110", states(rows(c, new Genome().add(u[0], rest, u[1]).turned(), d).getFirst()));
        final String gap = e.substring(0, 400) + "n".repeat(100) + e.substring(500);
        TestRunner.eq("an element with a gap is found by its ends", "110", states(rows(c, new Genome().add(u[0], gap, u[1]), d).getFirst()));
        TestRunner.eq("a gap is no element", "1?0", states(rows(c, new Genome().add(u[0], "n".repeat(900), u[1]), d).getFirst()));
        TestRunner.eq("the same element there is found", "110", states(rows(c, new Genome().add(u[0]).repeat(e, 3).add(u[1]).turned(), d).getFirst()));
    }

    /** Insertions at random places of three genomes that differ by 3 % of their letters. */
    private static void random() {
        final Random r = new Random(5);
        final String ancestor = dna(r, 400_000);
        final int n = 120;
        final TreeSet<Integer> places = new TreeSet<>();
        for (int i = 1; i <= n; i++) {
            places.add(i * 3200 + r.nextInt(1500));
        }
        final Genome[] g = {new Genome(), new Genome(), new Genome()};
        final List<Integer> who = new ArrayList<>();
        final List<long[]> first = new ArrayList<>();
        int p = 0;
        for (int place : places) {
            final int in = 1 + r.nextInt(6);                                   // not all three
            final String e = dna(r, 100 + r.nextInt(3000)), site = ancestor.substring(place - 8, place);
            who.add(in);
            for (int k = 0; k < 3; k++) {
                g[k].add(changed(r, ancestor.substring(p, place)));
                if ((in >> k & 1) != 0) {
                    if (k == Integer.numberOfTrailingZeros(in)) {
                        first.add(new long[]{k, g[k].s.length(), e.length() + 8});
                    }
                    g[k].repeat(changed(r, e), 3).add(site);
                }
            }
            p = place;
        }
        long base = 0;
        final long[] bases = new long[3];
        for (int k = 0; k < 3; k++) {
            g[k].add(changed(r, ancestor.substring(p)));
            bases[k] = base;
            base += g[k].s.length();
        }
        final List<RepeatInsertions.Row> rows = rows(g);
        int found = 0, right = 0, wrong = 0;
        for (int i = 0; i < n; i++) {
            final long[] f = first.get(i);
            for (RepeatInsertions.Row row : rows) {
                if (row.genome == f[0] && Math.abs(row.piece.start() - bases[(int) f[0]] - f[1]) <= 20 && Math.abs(row.piece.length() - f[2]) <= 20) {
                    found++;
                    for (int k = 0; k < 3; k++) {
                        final char s = (who.get(i) >> k & 1) != 0 ? RepeatInsertions.PRESENT : RepeatInsertions.ABSENT;
                        right += row.state[k] == s ? 1 : 0;
                        wrong += row.state[k] != s && row.state[k] != RepeatInsertions.UNKNOWN ? 1 : 0;
                    }
                }
            }
        }
        TestRunner.ok("nearly all are found once (" + found + " of " + n + " in " + rows.size() + " rows)", found >= n - 3 && rows.size() <= n);
        TestRunner.ok("and looked up in all genomes (" + right + " of " + 3 * found + ")", right >= 3 * found - 6);
        TestRunner.eq("no genome is given wrongly", 0, wrong);
    }

    private static String changed(Random r, String s) {
        final char[] c = s.toCharArray();
        for (int i = 0; i < c.length; i++) {
            if (r.nextInt(66) == 0) {
                c[i] = "acgt".charAt(r.nextInt(4));
            }
        }
        return new String(c);
    }

    private static int count(String x, String y) {
        return new GenomeAnchors(new SeqStore(new String[]{x, y}), new int[]{0, 1}, 2, false).chains(0, 1).size();
    }

    /** The chains themselves. */
    private static void anchors() {
        final Random r = new Random(6);
        final String a = dna(r, 20_000), b = dna(r, 20_000), twice = dna(r, 5000);
        final String x = a + twice + b + twice, y = Dna.ComplementDNA(b) + "n" + a.toUpperCase() + twice;
        final SeqStore store = new SeqStore(new String[]{x, y});
        final List<List<GenomeAnchors.Run>> chains = new GenomeAnchors(store, new int[]{0, 1}, 2, true).chains(0, 1);
        TestRunner.eq("one chain for each part that both genomes have", 2, chains.size());
        TestRunner.ok("the anchors of both strands are joined to runs", chains.stream().mapToInt(List::size).sum() <= 60);
        int anchors = 0;
        boolean right = true, single = true;
        for (List<GenomeAnchors.Run> chain : chains) {
            for (GenomeAnchors.Run run : chain) {
                anchors += run.anchors;
                final boolean turned = run.x1 >= 25_000;
                right &= run.reverse == turned;
                for (long p : new long[]{run.x1, run.x2}) {
                    final long q = p == run.x1 ? run.y1 : run.y2;
                    right &= q - x.length() == (turned ? 25_000 + b.length() - p - GenomeAnchors.K : p + b.length() + 1);
                    single &= p + GenomeAnchors.K <= 20_000 + 24 || p >= 25_000 - 24 && p <= 45_000;
                }
            }
        }
        TestRunner.ok("the places correspond, on the other strand too", right);
        TestRunner.ok("k-mers that occur twice are no anchors", single);
        TestRunner.ok("about one k-mer in " + GenomeAnchors.SAMPLE + " is an anchor (" + anchors + ")", Math.abs(anchors - 2500) < 250);
        final String e = dna(r, 2000);
        TestRunner.eq("an element at different places makes no chain", 1, count(a + e + b, a + b.substring(0, 9000) + e + b.substring(9000)));
        final String wide = dna(r, 210_000);
        TestRunner.eq("a chain passes over 150 kb", 1, count(a + b, a + wide.substring(60_000) + b));
        TestRunner.eq("but not over 210 kb", 2, count(a + b, a + wide + b));
        TestRunner.eq("parts in another order are different chains", 2, count(a + b, b + a));
        Collections.reverse(chains);
        TestRunner.ok("the best chain is the first", chains.getLast().size() > 0
                && chains.getLast().stream().mapToInt(q -> q.anchors).sum() >= chains.getFirst().stream().mapToInt(q -> q.anchors).sum());
    }
}
