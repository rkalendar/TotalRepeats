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
        optimal();
        records();
        diagonals();
        sideBySide();
        index();
        sameSeeds();
        library();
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

    /** Records of all sizes, one of several chunks, are searched together; the threads change nothing. */
    private static void records() {
        Random rnd = new Random(16);
        String element = random(rnd, 400);
        byte[][] consensus = {null, null, FamilyAligner.encode(element)};
        List<String> records = new ArrayList<>();
        List<Long> places = new ArrayList<>();
        long at = 0;
        for (int r = 0; r < 30; r++) {
            StringBuilder s = new StringBuilder(random(rnd, r == 7 ? 524_100 : r % 6 == 0 ? r % 4 * 7 : 300 + rnd.nextInt(3000)));
            for (int c = (r % 6 == 0) ? 0 : 1 + r % 3; c > 0; c--) {
                places.add(at + s.length());
                s.append(mutate(rnd, element, 0.1)).append(random(rnd, r == 7 ? 300_000 : 200));       // the first of record 7 lies across two chunks
            }
            records.add(s.toString());
            at += s.length();
        }
        SeqStore store = new SeqStore(records.toArray(String[]::new));
        List<long[]> blocks = List.of(new long[0], new long[]{places.get(1), 400}, new long[]{places.get(0), 400, places.get(5), -400});
        List<FamilySearch.Hit> hits = new FamilySearch(store, 80, true).search(consensus, blocks);
        int found = 0;
        for (int i = 0; i < places.size(); i++) {
            long p = places.get(i);
            boolean hit = hits.stream().anyMatch(h -> Math.abs(h.start() - p) < 40 && Math.abs(h.end() - p - 400) < 40);
            found += hit == (i != 0 && i != 5) ? 1 : 0;
        }
        TestRunner.eq("every copy in 30 records is found but those in blocks", places.size(), found);
        TestRunner.ok("no alignment goes on in the next record", hits.stream().allMatch(h -> store.segmentOf(h.start()) == store.segmentOf(h.end() - 1)));
        TestRunner.eq("one thread finds the same in the same order", hits.toString(), new FamilySearch(store, 80, false).search(consensus, blocks).toString());
        TestRunner.eq("no records, no copies", 0, new FamilySearch(new SeqStore(new String[0]), 80, true).search(consensus, List.of()).size());
    }

    /**
     * With many consensuses the seeds are extended side by side, with few one by one. Each consensus
     * is found by either way: the search with all of them gives what the searches with parts of them give.
     */
    private static void sideBySide() {
        Random rnd = new Random(18);
        int families = 130;
        byte[][] all = new byte[2 + families][];
        StringBuilder g = new StringBuilder();
        for (int f = 2; f < all.length; f++) {
            String element = random(rnd, 30_000);              // together 8 million bases, both strands
            all[f] = FamilyAligner.encode(f % 9 == 0 ? element.substring(0, 20_000) + "n" + element.substring(20_001) : element);
            int at = rnd.nextInt(29_000);
            String copy = mutate(rnd, element.substring(at, at + 200 + rnd.nextInt(700)), 0.05 + 0.15 * rnd.nextDouble());
            g.append(random(rnd, 300)).append(f % 2 == 0 ? copy : Dna.ComplementDNA(copy));
            if (f % 10 == 0) {
                g.append("n".repeat(1 + f % 50)).append(element, 100, 200);
            }
        }
        SeqStore store = new SeqStore(new String[]{g.toString()});
        List<FamilySearch.Hit> together = new FamilySearch(store, 80, true).search(all, List.of());
        int parts = 10;
        List<FamilySearch.Hit> apart = new ArrayList<>();
        for (int part = 0; part < parts; part++) {
            byte[][] some = new byte[all.length][];
            for (int f = 2; f < all.length; f++) {
                some[f] = f % parts == part ? all[f] : null;
            }
            for (FamilySearch.Hit h : new FamilySearch(store, 80, false).search(some, List.of())) {
                apart.add(h);
            }
        }
        // a larger library asks for a higher score, so a few of the weakest are missing
        int lowest = together.stream().mapToInt(FamilySearch.Hit::score).min().orElse(0);
        List<String> want = new ArrayList<>(apart.stream().filter(h -> h.score() >= lowest + 15).map(Object::toString).toList());
        List<String> got = new ArrayList<>(together.stream().filter(h -> h.score() >= lowest + 15).map(Object::toString).toList());
        want.sort(null);
        got.sort(null);
        TestRunner.ok("many consensuses: " + got.size() + " hits", got.size() >= families * 0.9);
        TestRunner.eq("the same as with a part of them at a time", want.toString(), got.toString());
    }

    /** The index has every place of the library whose seed is known, those of a seed in their order. */
    private static void index() {
        Random rnd = new Random(28);
        byte[][] all = new byte[9][];
        for (int f = 2; f < all.length; f++) {                 // 4.6 million bases: more than are sorted at a time
            StringBuilder b = new StringBuilder(random(rnd, 330_000));
            for (int i = 0; i < 2000; i++) {
                b.setCharAt(rnd.nextInt(b.length()), 'n');
            }
            all[f] = FamilyAligner.encode(b.toString());
        }
        for (int size : new int[]{9, 3}) {                     // and less than that
            FamilySearch s = new FamilySearch(new SeqStore(new String[]{random(rnd, 1000)}), 80, true);
            s.search(java.util.Arrays.copyOf(all, size), List.of());
            int known = 0;
            for (int p = 0; p + 18 <= s.lib.length; p++) {
                known += FamilySearch.seed(s.lib, p) >= 0 ? 1 : 0;
            }
            int bad = 0;
            for (int seed = 0; seed + 1 < s.first.length; seed++) {
                for (int i = s.first[seed]; i < s.first[seed + 1]; i++) {
                    bad += FamilySearch.seed(s.lib, s.places[i]) == seed && (i == s.first[seed] || s.places[i - 1] < s.places[i]) ? 0 : 1;
                }
            }
            TestRunner.eq("index of " + s.lib.length + " bases: all places", known, s.places.length);
            TestRunner.eq("each with its seed and in order", 0, bad);
        }
    }

    /** Side by side or one by one, the same seeds are found worth an extension with gaps, with the same ends. */
    private static void sameSeeds() {
        Random rnd = new Random(38);
        byte[][] all = new byte[42][];
        StringBuilder g = new StringBuilder();
        for (int f = 2; f < all.length; f++) {
            String element = random(rnd, 2000);
            all[f] = FamilyAligner.encode(withUnknown(rnd, element, f % 4 * 25));
            for (int copy = 0; copy < 100; copy++) {
                int at = rnd.nextInt(1900);
                String c = mutate(rnd, element.substring(at, Math.min(2000, at + 30 + rnd.nextInt(300))), 0.4 * rnd.nextDouble());
                g.append(withUnknown(rnd, rnd.nextBoolean() ? c : Dna.ComplementDNA(c), copy % 3)).append(random(rnd, rnd.nextInt(60)));
            }
        }
        SeqStore store = new SeqStore(new String[]{g.toString()});
        List<List<String>> seeds = new ArrayList<>();
        for (int dense : new int[]{1, Integer.MAX_VALUE}) {
            FamilySearch s = new FamilySearch(store, 80, false);
            s.dense = dense;
            s.collected = new ArrayList<>();
            s.search(all, List.of());
            seeds.add(s.collected);
        }
        TestRunner.ok("seeds worth it: " + seeds.get(1).size(), seeds.get(1).size() > 3000);
        TestRunner.ok("the same side by side", seeds.get(0).equals(seeds.get(1)));
    }

    private static String withUnknown(Random rnd, String s, int n) {
        StringBuilder b = new StringBuilder(s);
        for (int i = 0; i < n && !b.isEmpty(); i++) {
            b.setCharAt(rnd.nextInt(b.length()), 'n');
        }
        return b.toString();
    }

    /** The small table of the diagonals tells the same as one with a place for each. */
    private static void diagonals() {
        Random rnd = new Random(17);
        int bad = 0;
        int covered = 0;
        for (int size : new int[]{1 << 6, 1 << 14, 1 << 17}) {
            long[] table = new long[size];
            FamilySearch.Diagonals d = new FamilySearch.Diagonals(size);
            for (int p = 0; p < 40_000; p++) {
                for (int k = 0; k < 4; k++) {
                    int diagonal = (rnd.nextInt(41) - 20) * (rnd.nextBoolean() ? 1 << 14 : 1 << 17) + rnd.nextInt(3) * (1 << rnd.nextInt(12)) - 5;
                    int slot = diagonal & size - 1;
                    boolean want = (int) (table[slot] >> 32) == diagonal && (int) table[slot] > p;
                    bad += d.covers(diagonal, p) == want ? 0 : 1;
                    covered += want ? 1 : 0;
                    if (!want) {
                        int end = p + 1 + rnd.nextInt(rnd.nextInt(10) == 0 ? 3000 : 20);
                        table[slot] = (long) diagonal << 32 | end;
                        d.set(diagonal, end, p);
                    }
                }
            }
        }
        TestRunner.eq("the table of the diagonals forgets nothing and invents nothing", 0, bad);
        TestRunner.ok("covered " + covered + " times", covered > 5000);
    }

    /** The score of what is found is that of the best local alignment, computed cell by cell. */
    private static void optimal() {
        Random rnd = new Random(15);
        int bad = 0;
        int found = 0;
        int turned = 0;
        int loose = 0;
        for (int t = 0; t < 60; t++) {
            String element = random(rnd, 100 + rnd.nextInt(300));
            StringBuilder copy = new StringBuilder(mutate(rnd, element, 0.12));
            for (int i = rnd.nextInt(4); i > 0; i--) {
                int at = 20 + rnd.nextInt(60);
                switch (rnd.nextInt(3)) {
                    case 0 -> copy.setCharAt(at, 'n');
                    case 1 -> copy.deleteCharAt(at);
                    default -> copy.insert(at, random(rnd, 1 + rnd.nextInt(4)));
                }
            }
            boolean minus = rnd.nextBoolean();
            String text = random(rnd, rnd.nextInt(80)) + (minus ? Dna.ComplementDNA(copy.toString()) : copy) + random(rnd, rnd.nextInt(80));
            byte[] consensus = FamilyAligner.encode(element);
            int top = 0;
            boolean strand = minus;
            for (FamilySearch.Hit h : new FamilySearch(new SeqStore(new String[]{text}), 80, false)
                    .search(new byte[][]{null, null, consensus}, List.of())) {
                strand = h.score() > top ? h.minus() : strand;
                top = Math.max(top, h.score());
                byte[] part = FamilyAligner.encode(text.substring((int) h.start(), (int) h.end()));
                byte[] other = h.minus() ? FamilyAligner.reverseComplement(consensus) : consensus;
                loose += best(part, other) == h.score() && best(Arrays.copyOfRange(part, 1, part.length), other) < h.score()
                        && best(Arrays.copyOf(part, part.length - 1), other) < h.score() ? 0 : 1;
            }
            turned += strand == minus ? 0 : 1;
            byte[] q = FamilyAligner.encode(minus ? Dna.ComplementDNA(text) : text);
            found += top > 0 ? 1 : 0;
            bad += top > 0 && top != best(q, consensus) ? 1 : 0;
        }
        TestRunner.eq("the copies are found", 60, found);
        TestRunner.eq("with the score of the best alignment", 0, bad);
        TestRunner.eq("on the right strand", 0, turned);
        TestRunner.eq("they begin and end where that score needs it", 0, loose);
    }

    /** Best local alignment with the scores of the search: 5, -3 for a transition or an unknown base, -7; gaps 17 and 4. */
    private static int best(byte[] a, byte[] b) {
        int[][][] m = new int[3][a.length + 1][b.length + 1];
        int top = 0;
        for (int i = 0; i <= a.length; i++) {
            for (int j = 0; j <= b.length; j++) {
                m[1][i][j] = i == 0 ? -1000 : Math.max(m[0][i - 1][j] - 17, m[1][i - 1][j] - 4);
                m[2][i][j] = j == 0 ? -1000 : Math.max(m[0][i][j - 1] - 17, m[2][i][j - 1] - 4);
                int pair = 0;
                if (i > 0 && j > 0) {
                    int x = a[i - 1];
                    int y = b[j - 1];
                    pair = m[0][i - 1][j - 1] + (x > 3 || y > 3 ? -3 : x == y ? 5 : (x + y) % 2 == 0 ? -3 : -7);
                }
                m[0][i][j] = Math.max(Math.max(0, pair), Math.max(m[1][i][j], m[2][i][j]));
                top = Math.max(top, m[0][i][j]);
            }
        }
        return top;
    }

    /** Elements of a library: they join the family they are like, or make a new one, or leave nothing behind. */
    private static void library() {
        Random rnd = new Random(14);
        String family = random(rnd, 600);
        String lost = random(rnd, 500);
        String single = random(rnd, 400);
        String longer = random(rnd, 900);
        StringBuilder g = new StringBuilder();
        List<long[]> copies = new ArrayList<>();                 // {start, length, element, strand}
        for (int i = 0; i < 24; i++) {
            String e = (i % 2 == 0) ? family : lost;
            int from = (i == 3) ? 0 : i % 4 * 20;                 // the longest copy of 'lost' is on the other strand
            String copy = mutate(rnd, e, 0.18).substring(from);
            boolean minus = i % 3 == 0;
            g.append(random(rnd, 600));
            copies.add(new long[]{g.length(), copy.length(), i % 2, minus ? -1 : 1});
            g.append(minus ? Dna.ComplementDNA(copy) : copy);
        }
        g.append(random(rnd, 600));
        long at = g.length();
        g.append(mutate(rnd, single, 0.1)).append(random(rnd, 600));
        long composite = g.length();
        g.append(longer).append(family, 0, 150).append(random(rnd, 600));
        long again = g.length();
        g.append(longer).append(family, 0, 150).append(random(rnd, 600));
        SeqStore store = new SeqStore(new String[]{g.toString()});

        // the first two copies of 'family' are known, and two blocks in which it is the lesser part
        long[] known = {copies.get(0)[0], copies.get(0)[1], copies.get(4)[0], -copies.get(4)[1]};
        List<long[]> rows = List.of(new long[0], new long[0], new long[]{composite, 1050, again, 1050}, known);
        byte[][] elements = {FamilyAligner.encode(random(rnd, 700)), FamilyAligner.encode(lost), FamilyAligner.encode("acgt"),
            FamilyAligner.encode(Dna.ComplementDNA(family)), FamilyAligner.encode(random(rnd, 300)), FamilyAligner.encode(single.toUpperCase())};
        FamilySearch search = new FamilySearch(store, 80, true);
        List<long[]> found = search.extend(rows, elements, new int[]{0, 0, 0, 0, 0});
        TestRunner.eq("an element with copies makes a family, one without does not", 6, found.size());
        TestRunner.eq("names by ClusterID", new int[]{0, 0, 0, 0, 4, 2, 6}, search.names());
        TestRunner.eq("the family gets the copies its element finds", 12, right(found.get(3), copies, 0));
        TestRunner.eq("the new family gets its copies on both strands", 12, right(found.get(4), copies, 1));
        TestRunner.eq("one copy is enough", 1, found.get(5).length / 2);
        TestRunner.ok("at its place", Math.abs(found.get(5)[0] - at) < 10 && Math.abs(found.get(5)[1] - 400) < 20);
        TestRunner.eq("a block with a lesser part of the element is not its family", 2, found.get(2).length / 2);
        TestRunner.eq("nothing is missing in the count", bases(found.subList(2, 6)) - bases(rows.subList(2, 4)), search.addedBp());

        FamilySearch named = new FamilySearch(store, 80, false);
        List<long[]> same = named.extend(rows, elements, new int[]{0, 0, 0, 0, 5});
        TestRunner.eq("the element like the consensus replaces a known name", new int[]{0, 0, 0, 0, 4, 2, 6}, named.names());
        FamilySearch kept = new FamilySearch(store, 80, false);
        kept.extend(rows, new byte[][]{elements[1]}, new int[]{0, 0, 0, 0, 5});
        TestRunner.eq("a known name stays if no element is like the consensus", 5, kept.names()[4]);
        TestRunner.eq("the same on one thread", Arrays.deepToString(found.toArray()), Arrays.deepToString(same.toArray()));

        FamilySearch alone = new FamilySearch(store, 80, true);
        List<long[]> only = alone.extend(List.of(new long[0]), elements, new int[0]);
        TestRunner.eq("a library without any family", 5, only.size());
        TestRunner.eq("and its names", new int[]{0, 0, 0, 2, 4, 6}, alone.names());
        TestRunner.eq("all copies are found", 24, right(only.get(2), copies, 1) + right(only.get(3), copies, 0));

        FamilySearch without = new FamilySearch(store, 80, true);
        TestRunner.eq("an empty library changes nothing", Arrays.deepToString(new FamilySearch(store, 80, true).extend(rows).toArray()),
                Arrays.deepToString(without.extend(rows, new byte[0][], new int[]{0, 0, 0, 7, 0}).toArray()));
        TestRunner.eq("nor the names", new int[]{0, 0, 0, 7, 0}, without.names());
    }

    /** The copies of an element of which a row covers nine tenths, all on the right strand to one another. */
    private static int right(long[] z, List<long[]> copies, int element) {
        int same = 0;
        int other = 0;
        for (long[] c : copies) {
            for (int j = 0; c[2] == element && j < z.length; j += 2) {
                long both = Math.min(c[0] + c[1], z[j] + Math.abs(z[j + 1])) - Math.max(c[0], z[j]);
                if (both >= 0.9 * c[1]) {
                    same += (z[j + 1] < 0) == (c[3] < 0) ? 1 : 0;
                    other += (z[j + 1] < 0) == (c[3] < 0) ? 0 : 1;
                }
            }
        }
        return Math.max(same, other);
    }

    private static long bases(List<long[]> rows) {
        long bp = 0;
        for (long[] z : rows) {
            for (int j = 1; j < z.length; j += 2) {
                bp += Math.abs(z[j]);
            }
        }
        return bp;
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
