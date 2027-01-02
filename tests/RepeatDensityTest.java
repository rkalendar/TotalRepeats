import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Random;
import static java.nio.charset.StandardCharsets.UTF_8;

/** The windows of -density against a count letter by letter: overlapping blocks, gaps, short records, several records and files. */
final class RepeatDensityTest {

    private RepeatDensityTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("RepeatDensity");
        plan();
        known();
        families();
        largest();
        random();
        large();
    }

    private static void plan() {
        String[] text = {"50000", "50k", "50K", "1m", "2Mb", "500bp", " 100 ", "99", "0", "", "k", "-5", "1.5k", "50 000", "3000m", "9999999999", "99999999999999999999", "abc",
            "50k/10", "1m,3", "/5", "200 / 0", "10k/100", "10k/101", "10k/", "/", "10/5", "10k/5/5", "10k/-1", "2147483647"};
        String[] want = {"50000 0", "50000 0", "50000 0", "1000000 0", "2000000 0", "500 0", "100 0", "", "", "", "", "", "", "", "", "", "", "",
            "50000 10", "1000000 3", "100000 5", "200 0", "10000 100", "", "", "", "", "", "", "2147483647 0"};
        TestRunner.eq("lengths of the windows and numbers of families", String.join("|", want), String.join("|", Arrays.stream(text).map(RepeatDensity::plan)
                .map(p -> p == null ? "" : p.window() + " " + p.families()).toList()));
        String[] names = {"a.fa.density.bedgraph", "A.FA.DENSITY.BEDGRAPH", "a.fa.density.STR.bedgraph", "a.fa_2.density.family_31.bedgraph",
            "a.bedgraph", "a.density.fa", "a.density.family_x.bedgraph", "a.density.other.bedgraph"};
        TestRunner.eq("names of the files", "11110000", String.join("", Arrays.stream(names).map(n -> RepeatDensity.isFile(n) ? "1" : "0").toList()));
    }

    /** A record of which every value can be read off. */
    private static void known() throws Exception {
        Path dir = Files.createTempDirectory("totalrepeats-density");
        try {
            String base = dir.resolve("g").toString();
            String s = "a".repeat(200) + "N".repeat(130) + "ACGT".repeat(30) + "c".repeat(40);      // 490 letters
            List<int[]> clusters = List.of(
                    new int[]{390, 20},                         // STR; its first 10 bases are in the next one, too
                    new int[0],
                    new int[]{0, 50, 380, -20},
                    new int[]{20, 31, 320, 30});                // 31 of 20..50, one behind the former; 320..349 begins in the gap
            try (RepeatDensity d = new RepeatDensity(new RepeatDensity.Plan(100, 0), true)) {
                d.add(base, base + "_1", "chr 1", s, clusters, null, null);
                d.add(base, base + "_2", "empty", "", List.of(), null, null);
                d.add(base, base + "_3", "short", "acgtn", List.<int[]>of(new int[]{1, 2}), null, null);
                d.add(base, base + "_4", "gap", "n".repeat(300), List.<int[]>of(new int[]{0, 300}), null, null);
                d.add(dir.resolve("h").toString(), "", "other", "ACGT".repeat(25), List.<int[]>of(new int[]{0, 1}, new int[]{1, 2}), null, null);
            }
            TestRunner.eq("percent of the known bases; blocks that overlap count once; no line for a gap", String.join("\n",
                    "chr_1\t0\t100\t51.00",
                    "chr_1\t100\t200\t0.00",
                    "chr_1\t300\t400\t57.14",                   // 330..349 and 380..399 of 70 bases
                    "chr_1\t400\t490\t11.11",
                    "short\t0\t5\t50.00", ""), Files.readString(Path.of(base + RepeatDensity.SUFFIX), UTF_8));
            TestRunner.eq("the next file", "other\t0\t100\t3.00\n", Files.readString(dir.resolve("h" + RepeatDensity.SUFFIX), UTF_8));
            TestRunner.eq("no files of families if none are asked for", "g.density.bedgraph h.density.bedgraph", names(dir));
        } finally {
            CliTest.deleteTree(dir);
        }
    }

    /** Two files of two records: the files of the STRs and the families, for each record on its own and for all together. */
    private static void families() throws Exception {
        String s = "acgtacgtac".repeat(20);                     // two windows
        List<int[]> first = List.of(new int[]{0, 10}, new int[]{50, 50}, new int[]{10, 5}, new int[]{20, 10, 120, -10}, new int[]{150, 15});
        List<int[]> second = List.of(new int[0], new int[0], new int[]{100, 60}, new int[]{60, 1}, new int[0]);
        int[] refclust = {0, 0, 0, 0, 1, 0};
        String[] library = {"L1\tLINE"};
        for (boolean combined : new boolean[]{false, true}) {
            Path dir = Files.createTempDirectory("totalrepeats-density");
            try {
                for (String old : new String[]{"g.density.family_9.bedgraph", "g_1.density.family_9.bedgraph", "g_x.density.family_9.bedgraph", "xg.density.family_9.bedgraph"}) {
                    Files.writeString(dir.resolve(old), "old", UTF_8);
                }
                java.io.PrintStream out = System.out;
                java.io.ByteArrayOutputStream log = new java.io.ByteArrayOutputStream();
                System.setOut(new java.io.PrintStream(log, true, UTF_8));
                try (RepeatDensity d = new RepeatDensity(new RepeatDensity.Plan(100, 2), true)) {
                    if (combined) {
                        d.share(List.of(new long[]{0, 500}, new long[]{0, 500}, new long[]{10, 5, 300, 60}, new long[]{20, 10, 120, -10, 460, 1}, new long[]{150, 15}));
                    }
                    for (String file : new String[]{"g", "h"}) {
                        String base = dir.resolve(file).toString();
                        d.add(base, base + "_1", "a", s, first, refclust, library);
                        d.add(base, base + "_2", "b", s, second, refclust, library);
                    }
                } finally {
                    System.setOut(out);
                }
                TestRunner.eq("the STRs of both records", "a\t0\t100\t10.00\na\t100\t200\t0.00\nb\t0\t100\t0.00\nb\t100\t200\t0.00\n",
                        Files.readString(dir.resolve("g" + RepeatDensity.STR_SUFFIX), UTF_8));
                if (combined) {                                 // families 3 (65 bp) and 4 (21 bp) of all
                    TestRunner.eq("the largest families of all, the files of other ones removed", "g.density.STR.bedgraph g.density.bedgraph g.density.family_3.bedgraph"
                            + " g.density.family_4.bedgraph g_1.density.family_9.bedgraph g_x.density.family_9.bedgraph h.density.STR.bedgraph h.density.bedgraph"
                            + " h.density.family_3.bedgraph h.density.family_4.bedgraph xg.density.family_9.bedgraph", names(dir));
                    TestRunner.eq("a family in both records", "a\t0\t100\t5.00\na\t100\t200\t0.00\nb\t0\t100\t0.00\nb\t100\t200\t60.00\n",
                            Files.readString(dir.resolve("g.density.family_3.bedgraph"), UTF_8));
                } else {                                        // 4 (20 bp) and 5 (15 bp) of the first, 3 (60 bp) and 4 (1 bp) of the second
                    TestRunner.eq("the largest families of each record, the files of other ones removed", "g.density.STR.bedgraph g.density.bedgraph g.density.family_9.bedgraph"
                            + " g_1.density.family_4.bedgraph g_1.density.family_5.bedgraph g_2.density.family_3.bedgraph g_2.density.family_4.bedgraph g_x.density.family_9.bedgraph"
                            + " h.density.STR.bedgraph h.density.bedgraph h_1.density.family_4.bedgraph h_1.density.family_5.bedgraph h_2.density.family_3.bedgraph"
                            + " h_2.density.family_4.bedgraph xg.density.family_9.bedgraph", names(dir));
                    TestRunner.eq("a family of the first record", "a\t0\t100\t10.00\na\t100\t200\t10.00\n", Files.readString(dir.resolve("g_1.density.family_4.bedgraph"), UTF_8));
                    TestRunner.eq("another one of the same number", "b\t0\t100\t1.00\nb\t100\t200\t0.00\n", Files.readString(dir.resolve("h_2.density.family_4.bedgraph"), UTF_8));
                }
                TestRunner.ok("the name of the library is printed", log.toString(UTF_8).contains(combined ? "  family_4, 1:L1 LINE: mean 5.25%, highest 10.00% (a:1-100)"
                        : "  family_4, 1:L1 LINE: mean 10.00%, highest 10.00% (a:1-100)"));
            } finally {
                CliTest.deleteTree(dir);
            }
        }
        Path dir = Files.createTempDirectory("totalrepeats-density");
        try {
            String base = dir.resolve("g").toString();
            Files.writeString(Path.of(base + RepeatDensity.STR_SUFFIX), "old", UTF_8);
            try (RepeatDensity d = new RepeatDensity(new RepeatDensity.Plan(100, 9), false)) {
                d.add(base, base + "_1", "a", s, List.of(new int[0], new int[]{1, 2}, new int[0], new int[]{3, 4}), null, null);
            }
            TestRunner.eq("no file of STRs that were not looked for, nor of a family without a block", "g.density.bedgraph g_1.density.family_4.bedgraph", names(dir));
        } finally {
            CliTest.deleteTree(dir);
        }
    }

    private static String names(Path dir) throws Exception {
        try (var files = Files.list(dir)) {
            return String.join(" ", files.map(f -> f.getFileName().toString()).sorted().toList());
        }
    }

    private static void largest() {
        long[] bp = {900, 800, 5, 70, 0, 70, 80};
        TestRunner.eq("the families with most bases, the lower number first", new int[]{6, 3, 5, 2}, RepeatDensity.largest(bp, 10));
        TestRunner.eq("some of them", new int[]{6, 3}, RepeatDensity.largest(bp, 2));
        TestRunner.eq("none", new int[0], RepeatDensity.largest(new long[]{7}, 2));
    }

    private static void random() {
        Random r = new Random(41);
        int wrong = 0, apart = 0;
        for (int t = 0; t < 3000; t++) {
            int l = r.nextInt(600);
            String s = sequence(r, l);
            List<int[]> clusters = blocks(r, l, r.nextInt(12), 1 + r.nextInt(120));
            int window = 1 + r.nextInt(r.nextBoolean() ? 20 : 700);
            int[] covered = RepeatDensity.covered(clusters);
            for (int j = 2; j < covered.length; j += 2) {
                apart += covered[j] > covered[j - 1] ? 0 : 1;
            }
            wrong += Arrays.deepEquals(plain(s, clusters, window), counts(s, covered, window)) ? 0 : 1;
        }
        TestRunner.eq("3000 random records counted as letter by letter", 0, wrong);
        TestRunner.eq("the stretches are in order and apart", 0, apart);
    }

    /** A record that several threads count. */
    private static void large() throws Exception {
        Random r = new Random(42);
        int l = (1 << 20) + 12345;
        String s = sequence(r, l);
        List<int[]> clusters = blocks(r, l, 3000, 900);
        int wrong = 0;
        for (int window : new int[]{100, 4096, 99_999, l - 1, l, l + 1, Integer.MAX_VALUE}) {
            wrong += Arrays.deepEquals(plain(s, clusters, window), counts(s, RepeatDensity.covered(clusters), window)) ? 0 : 1;
        }
        TestRunner.eq("a long record in windows of seven lengths", 0, wrong);

        Path dir = Files.createTempDirectory("totalrepeats-density");
        Path file = dir.resolve("x" + RepeatDensity.SUFFIX);
        java.io.PrintStream old = System.out;
        java.io.ByteArrayOutputStream log = new java.io.ByteArrayOutputStream();
        try {
            System.setOut(new java.io.PrintStream(log, true, UTF_8));
            try (RepeatDensity d = new RepeatDensity(new RepeatDensity.Plan(1000, 0), true)) {
                d.add(dir.resolve("x").toString(), "", "x", s, clusters, null, null);
            } finally {
                System.setOut(old);
            }
            int[][] n = plain(s, clusters, 1000);
            List<String> want = new ArrayList<>();
            List<Double> values = new ArrayList<>();
            long known = 0, covered = 0;
            int highest = -1;
            for (int i = 0; i < n[0].length; i++) {
                if (n[0][i] > 0) {
                    want.add(String.format(Locale.ROOT, "x\t%d\t%d\t%.2f", i * 1000, Math.min(l, (i + 1) * 1000), 100.0 * n[1][i] / n[0][i]));
                    values.add(Math.round(10000.0 * n[1][i] / n[0][i]) / 100.0);
                    known += n[0][i];
                    covered += n[1][i];
                    if (n[0][i] >= 500 && (highest < 0 || Math.round(10000.0 * n[1][i] / n[0][i]) > Math.round(10000.0 * n[1][highest] / n[0][highest]))) {
                        highest = i;
                    }
                }
            }
            List<String> lines = Files.readAllLines(file, UTF_8);
            int near = 0;                                       // the last digit may be rounded the other way
            for (int i = 0; i < Math.min(want.size(), lines.size()); i++) {
                String[] a = want.get(i).split("\t"), b = lines.get(i).split("\t");
                near += a[1].equals(b[1]) && a[2].equals(b[2]) && Math.abs(Double.parseDouble(a[3]) - Double.parseDouble(b[3])) < 0.0101 ? 1 : 0;
            }
            TestRunner.eq("the lines of the file", want.size(), lines.size() == want.size() ? near : -1);
            values.sort(null);
            TestRunner.ok("the summary", log.toString(UTF_8).contains(String.format(Locale.ROOT,
                    "Repeat density: %d windows of 1000 bp; mean %.2f%%, median %.2f%%, highest %.2f%% (x:%d-%d)", want.size(), 100.0 * covered / known,
                    values.get((values.size() - 1) / 2), 100.0 * n[1][highest] / n[0][highest], highest * 1000 + 1, (highest + 1) * 1000)));
        } finally {
            Files.deleteIfExists(file);
            Files.deleteIfExists(dir);
        }
    }

    private static int[][] counts(String s, int[] covered, int window) {
        return new int[][]{RepeatDensity.known(s, window), RepeatDensity.count(s, covered, window)};
    }

    private static int[][] plain(String s, List<int[]> clusters, int window) {
        boolean[] in = new boolean[s.length()];
        for (int[] z : clusters) {
            for (int j = 0; j < z.length; j += 2) {
                Arrays.fill(in, z[j], z[j] + Math.abs(z[j + 1]), true);
            }
        }
        int windows = 0;
        for (long from = 0; from < s.length(); from += window) {
            windows++;
        }
        int[][] n = new int[2][windows];
        for (int p = 0; p < s.length(); p++) {
            if ("acgtACGT".indexOf(s.charAt(p)) >= 0) {
                n[0][p / window]++;
                n[1][p / window] += in[p] ? 1 : 0;
            }
        }
        return n;
    }

    /** Letters of both cases with gaps. */
    private static String sequence(Random r, int l) {
        StringBuilder b = new StringBuilder(l);
        while (b.length() < l) {
            boolean gap = r.nextInt(4) == 0;
            for (int i = r.nextInt(200); i >= 0 && b.length() < l; i--) {
                b.append(gap ? 'n' : "acgtACGT".charAt(r.nextInt(8)));
            }
        }
        return b.toString();
    }

    private static List<int[]> blocks(Random r, int l, int n, int longest) {
        List<int[]> clusters = new ArrayList<>();
        for (int c = 0; c < 4; c++) {
            List<int[]> row = new ArrayList<>();
            for (int i = 0; i < n && l > 0; i++) {
                int start = r.nextInt(l);
                int length = Math.min(l - start, 1 + r.nextInt(longest));
                row.add(new int[]{start, r.nextBoolean() ? length : -length});
            }
            clusters.add(row.stream().flatMapToInt(Arrays::stream).toArray());
        }
        return clusters;
    }
}
