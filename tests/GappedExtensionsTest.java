import java.util.Arrays;
import java.util.Random;

/** Many alignments at a time are the same as one after the other, whatever their length, gaps and place. */
final class GappedExtensionsTest {

    private static final int SEEDS = 1500;

    private GappedExtensionsTest() {
    }

    static void run() {
        TestRunner.suite("GappedExtensions");
        byHand();
        same("unrelated sequences", 1, 1, 0);
        same("copies with gaps", 2, 0.15, 0.02);
        same("close copies, many longer than the others", 3, 0.03, 0.004);
        same("old copies full of gaps", 4, 0.25, 0.06);
        same("old copies with longer pieces", 11, 0.3, 0.03);
        drifting(10);
        drifting(11);
        simple();
        few();
        forgotten();
    }

    /**
     * Every entry has the same bases, and two seeds in its one alignment. The second seed is left out while
     * the search remembers that alignment; with more entries than it remembers, it is calculated as well.
     */
    private static void forgotten() {
        for (int entries : new int[]{100, FamilySearch.RECENT, FamilySearch.RECENT + 1, 400}) {
            Random rnd = new Random(6);
            byte[] text = new byte[1200];
            for (int i = 0; i < text.length; i++) {
                text[i] = (byte) rnd.nextInt(4);
            }
            int[] from = new int[entries + 1];
            byte[] lib = new byte[1 + entries * 1001];
            lib[0] = 5;
            for (int e = 0; e <= entries; e++) {
                from[e] = 1 + 1001 * e;
                if (e < entries) {
                    System.arraycopy(text, 100, lib, from[e], 1000);
                    lib[from[e] + 1000] = 5;
                }
            }
            GappedExtensions g = new GappedExtensions(text, lib, from, 2 * entries);
            for (int p = 300; p <= 800; p += 500) {
                for (int e = 0; e < entries; e++) {
                    g.add(p, from[e] + p - 100, 2, e);
                }
            }
            g.calculate();
            int first = 0;
            int second = 0;
            for (int i = 0; i < entries; i++) {
                first += g.isKnown(i) ? 1 : 0;
                second += g.isKnown(entries + i) ? 1 : 0;
            }
            TestRunner.eq("seeds of " + entries + " entries that are calculated",
                    entries + " " + (entries >= FamilySearch.RECENT ? entries : 0), first + " " + second);
        }
    }

    /** 42 equal bases but for a transition on the left of the seed, and a gap of three on its right. */
    private static void byHand() {
        String left = "acgtgacctgatgcatccagtacgtcaa";
        String right = "gtcatggactcagt";
        byte[] text = FamilyAligner.encode("cccc" + left + right + "cccc");
        byte[] entry = FamilyAligner.encode("acgc" + left.substring(4) + "ttt" + right);
        byte[] lib = new byte[entry.length + 2];
        System.arraycopy(entry, 0, lib, 1, entry.length);
        lib[0] = 5;
        lib[lib.length - 1] = 5;
        GappedExtensions g = new GappedExtensions(text, lib, new int[]{1, lib.length}, 4);
        TestRunner.ok("there is room for more", g.add(4 + 14, 1 + 14, 2, 0));
        g.calculate();
        TestRunner.ok("a single seed waits until it is needed", !g.isKnown(0));
        g.need(0);
        TestRunner.eq("its score", 41 * 5 - 3 - (17 + 2 * 4), g.score(0));
        TestRunner.eq("its place", "4-46 1-46", g.textFrom(0) + "-" + g.textTo(0) + " " + g.libFrom(0) + "-" + g.libTo(0));
        g.clear();
        TestRunner.eq("nothing is left", 0, g.size());
    }

    /** Seeds all along a text, each at the beginning or in the middle of a copy of a part of an entry. */
    private static void same(String what, int seed, double mutations, double gaps) {
        Random rnd = new Random(seed);
        int[] from = new int[41];
        byte[] lib = library(rnd, from);
        byte[] text = new byte[SEEDS * 220 + 500];
        for (int i = 0; i < text.length; i++) {
            text[i] = base(rnd);
        }
        int[][] seeds = new int[SEEDS][];
        for (int i = 0; i < SEEDS; i++) {
            int e = rnd.nextInt(from.length - 1);
            int length = from[e + 1] - 1 - from[e];
            int q = from[e] + rnd.nextInt(length);
            int p = (i == 0) ? 0 : (i == SEEDS - 1) ? text.length - 1 : 220 * i + rnd.nextInt(60);
            seeds[i] = new int[]{p, q, e};
            int n = rnd.nextInt(20) == 0 ? 3000 : rnd.nextInt(200);
            int from0 = Math.max(from[e], q - rnd.nextInt(100));
            int x = p - (q - from0);
            for (int y = from0; y < from[e + 1] - 1 && n > 0; n--) {
                if (rnd.nextDouble() < gaps) {
                    int bases = 1 + rnd.nextInt(rnd.nextInt(4) == 0 ? 16 : 3);
                    x += rnd.nextBoolean() ? bases : 0;
                    y += rnd.nextBoolean() ? bases : 0;
                } else {
                    if (x >= 0 && x < text.length && rnd.nextDouble() >= mutations) {
                        text[x] = lib[y];
                    }
                    x++;
                    y++;
                }
            }
        }
        compare(what, text, lib, from, seeds);
    }

    /** Pieces with more and more bases of lib between them: the alignment leaves the middle of its band step by step. */
    private static void drifting(int seed) {
        Random rnd = new Random(seed);
        int[] from = new int[41];
        byte[] lib = library(rnd, from);
        byte[] text = new byte[SEEDS * 300 + 500];
        for (int i = 0; i < text.length; i++) {
            text[i] = (byte) rnd.nextInt(4);
        }
        int[][] seeds = new int[SEEDS][];
        for (int i = 0; i < SEEDS; i++) {
            int e = 1 + rnd.nextInt(7);
            int x = 300 * i + 20;
            int y = from[e] + rnd.nextInt(from[e + 1] - from[e] - 150);
            seeds[i] = new int[]{x, y, e};
            for (int piece = 0; piece < 6; piece++) {
                for (int n = 6 + rnd.nextInt(14); n > 0 && y < from[e + 1] - 1; n--) {
                    text[x++] = lib[y++];
                }
                y += 1 + rnd.nextInt(12);
            }
        }
        compare("pieces that drift away, " + seed, text, lib, from, seeds);
    }

    /** Where every shift fits nearly as well, more cells are alive than a band holds. */
    private static void simple() {
        Random rnd = new Random(5);
        int[] from = {1, 2002, 2303, 4304};
        byte[] lib = new byte[4304];
        Arrays.fill(lib, (byte) 5);
        for (int e = 0; e < 3; e++) {
            for (int i = from[e]; i < from[e + 1] - 1; i++) {
                lib[i] = (byte) (i % (e + 2));
            }
        }
        byte[] text = new byte[900_000];
        for (int i = 0; i < text.length; i++) {
            text[i] = rnd.nextInt(12) == 0 ? base(rnd) : (byte) (i % (2 + i / 300 % 3));
        }
        int[][] seeds = new int[400][];
        for (int i = 0; i < seeds.length; i++) {
            int e = rnd.nextInt(3);
            seeds[i] = new int[]{2200 * i + rnd.nextInt(1000), from[e] + rnd.nextInt(from[e + 1] - 1 - from[e]), e};
        }
        compare("simple sequences", text, lib, from, seeds);
    }

    private static void compare(String what, byte[] text, byte[] lib, int[] from, int[][] seeds) {
        GappedExtensions many = new GappedExtensions(text, lib, from, seeds.length);
        GappedExtensions single = new GappedExtensions(text, lib, from, seeds.length);
        int bad = 0;
        int together = 0;
        for (int round = 0; round < 2; round++) {          // the second time there are traces of the first
            many.clear();
            single.clear();
            for (int i = 0; i < seeds.length; i += 1 + round) {
                int mid = Math.min(i % 10, Math.min(text.length - 1 - seeds[i][0], from[seeds[i][2] + 1] - 2 - seeds[i][1]));
                many.add(seeds[i][0], seeds[i][1], mid, seeds[i][2]);
                single.add(seeds[i][0], seeds[i][1], mid, seeds[i][2]);
            }
            many.calculate();
            for (int i = 0; i < many.size(); i++) {
                together += many.isKnown(i) ? 1 : 0;
                many.need(i);
                single.need(i);
                bad += text(many, i).equals(text(single, i)) ? 0 : 1;
            }
        }
        TestRunner.eq(what + ": the same as one by one", 0, bad);
        TestRunner.ok(what + ": " + together + " were extended together", together > seeds.length / 2);
    }

    private static String text(GappedExtensions g, int i) {
        return g.score(i) + " " + g.textFrom(i) + " " + g.textTo(i) + " " + g.libFrom(i) + " " + g.libTo(i);
    }

    /** Seeds in one long copy: only the first is extended, those that lie in its alignment wait, and the one beside it does not. */
    private static void few() {
        Random rnd = new Random(6);
        byte[] lib = new byte[200 * 701 + 1];
        int[] from = new int[201];
        lib[0] = 5;
        for (int e = 0; e < 200; e++) {
            from[e] = 1 + 701 * e;
            for (int i = 0; i < 700; i++) {
                lib[from[e] + i] = (byte) rnd.nextInt(4);
            }
            lib[from[e] + 700] = 5;
        }
        from[200] = lib.length;
        byte[] text = Arrays.copyOfRange(lib, 1, lib.length);
        for (int i = 0; i < text.length; i++) {
            text[i] = text[i] > 3 ? 0 : text[i];
        }
        GappedExtensions g = new GappedExtensions(text, lib, from, 600);
        boolean room = true;
        for (int e = 0; e < 200; e++) {
            g.add(701 * e + 10, from[e] + 10, 5, e);
            g.add(701 * e + 300, from[e] + 300, 5, e);
            room = g.add(701 * e + 690, from[e] + 20, 5, e);       // far from the diagonal
        }
        TestRunner.ok("the last one fills it", !room);
        g.calculate();
        int first = 0;
        int inside = 0;
        for (int i = 0; i < g.size(); i++) {
            first += i % 3 == 0 && g.isKnown(i) ? 1 : 0;
            inside += i % 3 != 0 && g.isKnown(i) ? 1 : 0;
        }
        TestRunner.eq("the first seed of each copy", 200, first);
        TestRunner.eq("those in its alignment are left out", 0, inside);
    }

    private static byte[] library(Random rnd, int[] from) {
        byte[] lib = new byte[from.length * 4000];
        lib[0] = 5;
        int at = 1;
        for (int e = 0; e < from.length - 1; e++) {
            from[e] = at;
            for (int n = (e % 8 == 0) ? 15 + rnd.nextInt(60) : 200 + rnd.nextInt(3600); n > 0; n--) {
                lib[at++] = base(rnd);
            }
            lib[at++] = 5;
        }
        from[from.length - 1] = at;
        return Arrays.copyOf(lib, at);
    }

    /** One in 300 is unknown. */
    private static byte base(Random rnd) {
        return (byte) (rnd.nextInt(300) == 0 ? 4 : rnd.nextInt(4));
    }
}
