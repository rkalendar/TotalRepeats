import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

/** The search with the consensuses: old copies are found, chance ones are not, and how the blocks take them. */
final class FamilySearchTest {

    private FamilySearchTest() {
    }

    static void run() {
        TestRunner.suite("FamilySearch");
        assignment();
        oldCopies();
        chance();
    }

    /** Blocks taking alignments, on a sequence of two records of 1000 bases. */
    private static void assignment() {
        // rows: STR, UCRP, family 3, family 4
        blocks("a new block", "200+100", hits(200, 300, false, 200), "", "", "", "");
        blocks("a new block that is too short", "", hits(200, 240, false, 200), "", "", "", "");
        blocks("a short piece extends its block", "300+140", hits(300, 440, false, 200), "", "", "300 100", "");
        blocks("on both sides", "270+160", hits(270, 430, false, 200), "", "", "300 100", "");
        blocks("pieces of one copy grow together", "100+500", hits(120, 590, false, 200), "", "", "100 200 400 200", "");
        blocks("not when they lie on different strands", "100+300 400-200", hits(120, 590, false, 200), "", "", "100 200 400 -200", "");
        blocks("a block of another family stays", "100+100 300+100", hits(100, 400, false, 200), "", "", "", "200 100");
        blocks("an STR stays", "100+100 220+180", hits(100, 400, false, 200), "200 20", "", "", "");
        blocks("a covered unclustered block joins", "100+300", hits(100, 400, false, 200), "", "200 100", "", "");
        blocks("one that is hardly covered stays", "100+100", hits(100, 220, false, 200), "", "200 100", "", "");
        blocks("the better alignment comes first", "150+100", hits(150, 250, false, 300, 100, 400, false, 200), "", "", "", "", "250+150");
        blocks("the strand is that of the longest block", "100+400 600-100", hits(100, 500, true, 300), "", "", "600 100", "");
        blocks("nothing grows across the end of a record", "1000+100 900+100", hits(1000, 1100, false, 200), "", "", "900 100", "");
        blocks("nor to the one before", "900+100 1000+100", hits(900, 1000, false, 200), "", "", "1000 100", "");
    }

    /** Hits as start, end, strand, score; all of family 3, but the second of two is of family 4. */
    private static List<FamilySearch.Hit> hits(Object... x) {
        List<FamilySearch.Hit> h = new ArrayList<>();
        for (int i = 0; i < x.length; i += 4) {
            h.add(new FamilySearch.Hit((Integer) x[i], (Integer) x[i + 1], 2 + i / 4, (Boolean) x[i + 2], (Integer) x[i + 3]));
        }
        return h;
    }

    private static void blocks(String what, String family3, List<FamilySearch.Hit> hits, String... rows) {
        List<long[]> z = new ArrayList<>();
        for (String r : Arrays.copyOf(rows, 4)) {
            z.add(r.isEmpty() ? new long[0] : Arrays.stream(r.split(" ")).mapToLong(Long::parseLong).toArray());
        }
        FamilySearch search = new FamilySearch(new SeqStore(new String[]{"a".repeat(1000), "a".repeat(1000)}), 80, false);
        List<long[]> out = search.assign(z, hits);
        List<String> want = new ArrayList<>(List.of(family3.split(" ")));
        List<String> got = new ArrayList<>(List.of(text(out.get(2)).split(" ")));
        want.sort(null);
        got.sort(null);
        TestRunner.eq(what, want.toString(), got.toString());
        if (rows.length > 4) {
            TestRunner.eq(what + ", then the other family", rows[4], text(out.get(3)));
        }
        long bp = length(out) - length(z);
        TestRunner.eq(what + ": bases added", bp, search.addedBp());
    }

    private static long length(List<long[]> rows) {
        long bp = 0;
        for (long[] z : rows.subList(1, rows.size())) {
            for (int j = 1; j < z.length; j += 2) {
                bp += Math.abs(z[j]);
            }
        }
        return bp;
    }

    private static String text(long[] z) {
        StringBuilder s = new StringBuilder();
        for (int j = 0; j < z.length; j += 2) {
            s.append(j > 0 ? " " : "").append(z[j]).append(z[j + 1] < 0 ? "" : "+").append(z[j + 1]);
        }
        return s.toString();
    }

    /** Five known copies, and thirty more on both strands that are 15 % away from the ancestor. */
    private static void oldCopies() {
        Random rnd = new Random(12);
        String ancestor = random(rnd, 600);
        StringBuilder g = new StringBuilder();
        long[] known = new long[10];
        boolean[] element = new boolean[60_000];
        for (int i = 0; i < 35; i++) {
            g.append(random(rnd, 700));
            String copy = mutate(rnd, ancestor, 0.15);
            Arrays.fill(element, g.length(), g.length() + 600, true);
            if (i < 5) {
                known[2 * i] = g.length();
                known[2 * i + 1] = 600;
            }
            g.append(i >= 5 && i % 2 == 0 ? Dna.ComplementDNA(copy) : copy);
        }
        g.append(random(rnd, 700));
        List<long[]> rows = List.of(new long[0], new long[0], known);
        SeqStore store = new SeqStore(new String[]{g.toString()});
        List<long[]> found = new FamilySearch(store, 80, true).extend(rows);
        int inside = 0;
        int outside = 0;
        int minus = 0;
        long[] z = found.get(2);
        for (int j = 0; j < z.length; j += 2) {
            minus += (z[j + 1] < 0) ? 1 : 0;
            for (long p = z[j]; p < z[j] + Math.abs(z[j + 1]); p++) {
                if (element[(int) p]) {
                    inside++;
                } else {
                    outside++;
                }
            }
        }
        TestRunner.ok("old copies are found: " + inside + " of 21000 bases", inside > 0.95 * 21_000);
        TestRunner.ok("and little beside them: " + outside, outside < 0.02 * 21_000);
        TestRunner.eq("those on the other strand", 15, Math.min(minus, z.length / 2 - minus));
        List<long[]> one = new FamilySearch(store, 80, false).extend(rows);
        TestRunner.ok("the same on one thread", Arrays.equals(z, one.get(2)));
        TestRunner.eq("no families, nothing to search", 0,
                new FamilySearch(store, 80, true).search(new byte[3][], List.of(new long[0], new long[0], new long[0])).size());
    }

    /** Unrelated sequence, also simple sequence like that of a family, gives no alignments. */
    private static void chance() {
        Random rnd = new Random(13);
        byte[][] consensus = new byte[40][];
        for (int i = 2; i < consensus.length; i++) {
            consensus[i] = FamilyAligner.encode(i % 2 == 0 ? random(rnd, 3000) : simple(rnd, 600));
        }
        StringBuilder g = new StringBuilder();
        for (int i = 0; i < 100; i++) {
            g.append(random(rnd, 9000)).append(simple(rnd, 300));
        }
        List<long[]> none = new ArrayList<>();
        for (int i = 0; i < consensus.length; i++) {
            none.add(new long[0]);
        }
        TestRunner.eq("no alignments by chance", 0,
                new FamilySearch(new SeqStore(new String[]{g.toString()}), 80, true).search(consensus, none).size());
    }

    /** A run of triplets, most of them ggt. */
    private static String simple(Random rnd, int n) {
        StringBuilder s = new StringBuilder();
        while (s.length() < n) {
            s.append(rnd.nextInt(3) == 0 ? "gga" : "ggt");
        }
        return s.toString();
    }

    private static String mutate(Random rnd, String s, double k) {
        StringBuilder b = new StringBuilder();
        for (char x : s.toCharArray()) {
            b.append(rnd.nextDouble() < k ? "acgt".charAt("acgt".indexOf(x) ^ (rnd.nextInt(3) > 0 ? 2 : 1)) : x);
        }
        return b.toString();
    }

    private static String random(Random rnd, int n) {
        StringBuilder s = new StringBuilder();
        for (int i = 0; i < n; i++) {
            s.append("acgt".charAt(rnd.nextInt(4)));
        }
        return s.toString();
    }
}
