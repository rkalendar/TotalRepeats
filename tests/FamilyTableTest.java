import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Random;
import static java.nio.charset.StandardCharsets.UTF_8;

/** The family table: its rows against sums made by hand, names, gaps and number format. */
final class FamilyTableTest {

    private FamilyTableTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("FamilyTable");
        Random rnd = new Random(3);
        StringBuilder b = new StringBuilder();
        for (int i = 0; i < 10_000; i++) {
            b.append("ACGT".charAt(rnd.nextInt(4)));
        }
        String m = b.substring(9000, 9100);
        b.replace(4000, 5000, m.repeat(10));             // an array of 100 bp units
        b.replace(6000, 6500, m.repeat(5));
        b.replace(9500, 9800, b.substring(8000, 8060).repeat(5));   // an array among the unclustered blocks
        SeqStore store = new SeqStore(new String[]{b.toString()});

        List<long[]> rows = new ArrayList<>();
        rows.add(new long[]{10, 50, 100, 71});                       // STR
        rows.add(new long[]{8500, 200, 9500, 300});                  // UCRP
        rows.add(new long[]{0, 100, 1000, -300, 2000, 200, 3000, 401});
        rows.add(new long[0]);                                       // a cluster without blocks
        rows.add(new long[]{4000, 1000, 6000, 500, 9000, 100});
        int[] refclust = {0, 0, 0, 0, 0, 2};
        FamilyTable table = new FamilyTable(store, refclust, new String[]{"one", "two"}, 2000, true);

        Path dir = Files.createTempDirectory("totalrepeats-families");
        Path file = dir.resolve("r" + FamilyTable.SUFFIX);
        Locale before = Locale.getDefault();
        try {
            Locale.setDefault(Locale.of("ru", "RU"));                // a comma in numbers of this locale
            table.write(dir.resolve("r").toString(), rows);
            List<String> lines = Files.readAllLines(file, UTF_8);
            TestRunner.eq("header", FamilyTable.HEADER, lines.get(0));
            TestRunner.eq("a cluster without blocks has no row", 5, lines.size());
            TestRunner.eq("STR row", "1\tSTR\t2\t121\t1.5125\t60.5\t60\t71\t-\t-\t-\t-\t-", lines.get(1));
            TestRunner.eq("UCRP row: arrays are found, but there is no common unit",
                    "2\tUCRP\t2\t500\t6.2500\t250.0\t250\t300\t300\t60.00\t-\t-\t-", lines.get(2));
            TestRunner.eq("dispersed family", "3\tCRP\t4\t1001\t12.5125\t250.3\t250\t401\t0\t0.00\t-\t-\t-", lines.get(3));
            TestRunner.eq("tandem family with a library name",
                    "5\t2:two\t3\t1600\t20.0000\t533.3\t500\t1000\t1500\t93.75\t100\t15.0\t-", lines.get(4));
            int columns = FamilyTable.HEADER.split("\t").length;
            TestRunner.ok("every row has all columns", lines.stream().allMatch(l -> l.split("\t", -1).length == columns));
            TestRunner.eq("one thread gives the same rows", table.rows(rows).toString(),
                    new FamilyTable(store, refclust, new String[]{"one", "two"}, 2000, false).rows(rows).toString());
            TestRunner.noThrow("a sequence of gaps only", () -> new FamilyTable(new SeqStore(new String[]{"NNNN"}),
                    null, null, 4, true).rows(List.of(new long[0], new long[0])));
        } finally {
            Locale.setDefault(before);
            Files.deleteIfExists(file);
            Files.deleteIfExists(dir);
        }
    }
}
