import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

/** The step of -split: where blocks are cut, and which pieces are joined again. */
final class BlockSplitterTest {

    private BlockSplitterTest() {
    }

    private static final Random RND = new Random(41);
    private static final String FREQUENT = dna(600);
    private static final String RARE = dna(500);

    static void run() {
        TestRunner.suite("BlockSplitter");
        borders();
        whole();
        joining();
        doubtful();
    }

    /** Forty copies of one element and three of the other, two of them side by side with it. */
    private static void borders() {
        near("a rare element before a frequent one", RARE + FREQUENT, 500);
        near("behind it", FREQUENT + RARE, 600);
        near("the reverse complement", Dna.ComplementDNA(RARE + FREQUENT), 600);
        near("one within the other", RARE.substring(0, 250) + FREQUENT + RARE.substring(250), 250, 850);
        near("unknown bases beside the border", RARE.substring(0, 490) + "n".repeat(10) + FREQUENT, 500);
        near("diverged copies", mutate(RARE + FREQUENT, 0.03), 500);

        // all threads give the same
        long[] blocks = blocks(RARE + FREQUENT);
        TestRunner.eq("the same on one thread", Arrays.toString(new BlockSplitter(store, 80, true).cut(blocks)),
                Arrays.toString(new BlockSplitter(store, 80, false).cut(blocks)));
        long[] pieces = new BlockSplitter(store, 80, false).cut(blocks);
        boolean tiled = true;
        int j = 0;
        for (int i = 0; i < blocks.length; i += 2) {
            long at = blocks[i];
            while (at < blocks[i] + blocks[i + 1]) {
                tiled &= pieces[j] == at && pieces[j + 1] >= 100;
                at += pieces[j + 1];
                j += 2;
            }
            tiled &= at == blocks[i] + blocks[i + 1];
        }
        TestRunner.ok("the pieces cover the blocks without gaps", tiled && j == pieces.length);
    }

    private static void whole() {
        near("an element alone", FREQUENT);
        near("a rare element alone", RARE);
        near("a piece shorter than a window is not cut off", RARE.substring(0, 60) + FREQUENT);
        near("elements with as many copies stay together", RARE + dna(500));
        near("a block of unknown bases", "n".repeat(700));
        near("a short block", RARE.substring(0, 60) + FREQUENT.substring(0, 60));
        near("a tandem array", "acgtcatgcatctagcat".repeat(60));

        blocks(RARE + FREQUENT);
        long[] composite = {store.length() - 1100, 1100};
        TestRunner.eq("no piece is shorter than the shortest block", 2, new BlockSplitter(store, 550, false).cut(composite).length);
        TestRunner.eq("no blocks", 0, new BlockSplitter(store, 80, true).cut(new long[0]).length);
    }

    private static SeqStore store;

    /** Blocks in a sequence with the copies of both elements; the last one is the text. */
    private static long[] blocks(String text) {
        StringBuilder s = new StringBuilder();
        List<Long> z = new ArrayList<>();
        for (int i = 0; i < 40; i++) {
            add(s, z, i % 2 == 0 ? FREQUENT : Dna.ComplementDNA(FREQUENT));
        }
        add(s, z, RARE);
        add(s, z, text);
        store = new SeqStore(new String[]{dna(300), s.toString()});
        return z.stream().mapToLong(v -> v).toArray();
    }

    private static void add(StringBuilder s, List<Long> z, String block) {
        s.append(dna(50));
        z.add(300L + s.length());
        z.add((long) block.length());
        s.append(block);
    }

    /** The cuts of the last block are within 12 bases of the places, and no other block is cut. */
    private static void near(String what, String text, int... places) {
        long[] z = blocks(text);
        long[] pieces = new BlockSplitter(store, 80, false).cut(z);
        long begin = z[z.length - 2];
        List<Long> cuts = new ArrayList<>();
        int others = 0;
        for (int i = 0; i < pieces.length; i += 2) {
            if (pieces[i] > begin) {
                cuts.add(pieces[i] - begin);
            } else {
                others++;
            }
        }
        boolean ok = cuts.size() == places.length && others == z.length / 2;
        for (int i = 0; ok && i < places.length; i++) {
            ok = Math.abs(cuts.get(i) - places[i]) <= 12;
        }
        TestRunner.eq(what, Arrays.toString(places), ok ? Arrays.toString(places) : cuts + ", other blocks " + others);
    }

    /** A block 300+1100 or 300+1350 is cut at 800 (and 1400); then the rows of the clusters are given. */
    private static void joining() {
        long[] z = blocks(RARE.substring(0, 240) + FREQUENT + RARE.substring(240));
        BlockSplitter s = new BlockSplitter(store, 80, false);
        long[] p = s.cut(z);
        int n = p.length;
        long a = p[n - 6], x = p[n - 5], b = p[n - 4], y = p[n - 3], c = p[n - 2], w = p[n - 1];
        rows("pieces of one family are joined", s, new long[][]{{}, {5, 9000, a, x, b, y, c, w}}, new long[][]{{}, {5, 9000, a, x + y + w}});
        rows("a block alone is no family", s, new long[][]{{}, {a, x, b, y, c, w}}, new long[][]{{a, x + y + w}, {}});
        rows("in any order", s, new long[][]{{}, {b, y, c, w, a, x, 5, 90}}, new long[][]{{}, {a, x + y + w, 5, 90}});
        rows("not on different strands", s, new long[][]{{}, {b, y, a, -x, c, -w}}, new long[][]{{}, {b, y, c, -w, a, -x}});
        rows("pieces of the other strand", s, new long[][]{{}, {5, 9000, b, -y, a, -x}}, new long[][]{{}, {5, 9000, a, -x - y}});
        rows("the strand is that of the longest block", s, new long[][]{{}, {5, 700, b, -y, a, -x}}, new long[][]{{}, {a, x + y, 5, -700}});
        rows("not in different families", s, new long[][]{{}, {b, y}, {a, x, c, w}}, new long[][]{{}, {b, y}, {c, w, a, x}});
        rows("unclustered pieces", s, new long[][]{{a, x, b, y}, {c, w}}, new long[][]{{a, x + y}, {c, w}});
        rows("blocks that were never one stay apart", s, new long[][]{{}, {5, 200, 205, 100}}, new long[][]{{}, {5, 200, 205, 100}});
        rows("an empty row stays", s, new long[][]{{}, {}, {5, 200}}, new long[][]{{}, {}, {5, 200}});
    }

    /** An old copy, the end of which has many more mutations than the rest: the abundance changes, but the copies go on. */
    private static void doubtful() {
        final String old = mutate(FREQUENT.substring(0, 420), 0.02) + mutate(FREQUENT.substring(420), 0.2);
        long[] z = blocks(old);
        BlockSplitter s = new BlockSplitter(store, 80, false);
        long[] p = s.cut(z);
        int n = p.length;
        TestRunner.eq("an old copy is in doubt, not whole", z.length + 2, n);
        long a = p[n - 4], x = p[n - 3], b = p[n - 2], y = p[n - 1];
        long[] big = {5, 700, 800, 600, 1500, 600};
        rows("its rest comes into the family from the unclustered blocks", s, new long[][]{{b, y}, {5, 700, 800, 600, a, x}},
                new long[][]{{}, {5, 700, 800, 600, a, x + y}});
        rows("and from another family, on the strand of the larger one", s, new long[][]{{}, {5, 700, 800, 600, 1400, 80, a, -x}, {b, y, 1500, 90, 1700, 90}},
                new long[][]{{}, {5, 700, 800, 600, a, -x - y, 1400, 80}, {1500, 90, 1700, 90}});
        rows("a family with one block left is none", s, new long[][]{{}, {5, 700, 800, 600, a, x}, {b, y, 1500, 90}},
                new long[][]{{1500, 90}, {5, 700, 800, 600, a, x + y}, {}});
        rows("but a named one stays", s, new long[][]{{}, {5, 700, 800, 600, a, x}, {}, {b, y, 1500, 90}},
                new long[][]{{}, {5, 700, 800, 600, a, x + y}, {}, {1500, 90}});
        rows("no block in doubt becomes the longest one", s, new long[][]{{b, y}, {5, 500, 800, 500, a, x}},
                new long[][]{{b, y}, {5, 500, 800, 500, a, x}});
        rows("both pieces unclustered", s, new long[][]{{a, x, b, y}, big}, new long[][]{{a, x + y}, big});

        // a true border is never in doubt: the pieces stay in their families
        z = blocks(mutate(RARE + FREQUENT, 0.03));
        s = new BlockSplitter(store, 80, false);
        p = s.cut(z);
        n = p.length;
        long[][] rows = {{}, {5, 9000, p[n - 2], p[n - 1]}, {11000, 8000, p[n - 4], p[n - 3]}};
        rows("the pieces at a border stay apart", s, rows, rows);
    }

    private static void rows(String what, BlockSplitter s, long[][] rows, long[][] want) {
        TestRunner.eq(what, Arrays.deepToString(want), Arrays.deepToString(s.join(rows, r -> r == 3)));
    }

    private static String dna(int n) {
        StringBuilder s = new StringBuilder();
        for (int i = 0; i < n; i++) {
            s.append("acgt".charAt(RND.nextInt(4)));
        }
        return s.toString();
    }

    private static String mutate(String s, double share) {
        StringBuilder t = new StringBuilder(s);
        for (int i = 0; i < t.length(); i++) {
            if (RND.nextDouble() < share) {
                t.setCharAt(i, "acgt".charAt(RND.nextInt(4)));
            }
        }
        return t.toString();
    }
}
