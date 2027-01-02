import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

/** The blocks of each record of a combined run, against a search through all blocks for every record. */
final class RecordBlocksTest {

    private RecordBlocksTest() {
    }

    static void run() {
        TestRunner.suite("RecordBlocks");
        final long[] ends = {100, 100, 250, 3_000_000_000L, 5_000_000_000L};
        final List<long[]> rows = List.of(new long[]{0, 100, 100, -20, 249, 50, 3_000_000_005L, 7}, new long[0], new long[]{2_999_999_990L, -40, 99, 1, 120, 0});
        final RecordBlocks b = new RecordBlocks(rows, ends);
        TestRunner.eq("a record has all rows in their order", "[[0, 100], [], [99, 1]]", text(b.of(0)));
        TestRunner.eq("an empty record has empty ones", "[[], [], []]", text(b.of(1)));
        TestRunner.eq("a block ends with its record, one without bases is left out", "[[0, -20, 149, 1], [], []]", text(b.of(2)));
        TestRunner.eq("positions beyond 2.1 Gb, on the other strand", "[[], [], [1999999740, -10]]",
                text(new RecordBlocks(rows, new long[]{100, 1_000_000_250L, 3_000_000_000L}).of(2)));
        TestRunner.eq("the last record", "[5, 7]", Arrays.toString(b.firstOf(4)));
        TestRunner.eq("no blocks at all", "[]", Arrays.toString(new RecordBlocks(new long[0], ends).firstOf(3)));

        final Random r = new Random(6);
        int wrong = 0;
        for (int t = 0; t < 300; t++) {
            final long[] e = new long[1 + r.nextInt(20)];
            long n = 0;
            for (int i = 0; i < e.length; i++) {
                e[i] = n += r.nextInt(4) == 0 ? 0 : r.nextInt(300);
            }
            final List<long[]> z = new ArrayList<>();
            for (int i = r.nextInt(6); i >= 0; i--) {
                final long[] row = new long[2 * r.nextInt(30)];
                for (int j = 0; j < row.length; j += 2) {
                    row[j] = r.nextLong(n + 20);
                    row[j + 1] = r.nextInt(120) - 60;
                }
                z.add(row);
            }
            final RecordBlocks all = new RecordBlocks(z, e);
            for (int i = 0; i < e.length; i++) {
                wrong += text(all.of(i)).equals(text(plain(z, i == 0 ? 0 : e[i - 1], e[i]))) ? 0 : 1;
            }
        }
        TestRunner.eq("random blocks of random records", 0, wrong);
    }

    private static List<int[]> plain(List<long[]> rows, long from, long to) {
        final List<int[]> local = new ArrayList<>();
        for (long[] z : rows) {
            final List<Integer> out = new ArrayList<>();
            for (int j = 0; j < z.length; j += 2) {
                final long bp = Math.min(Math.abs(z[j + 1]), to - z[j]);
                if (z[j] >= from && z[j] < to && bp > 0) {
                    out.add((int) (z[j] - from));
                    out.add((int) (z[j + 1] < 0 ? -bp : bp));
                }
            }
            local.add(out.stream().mapToInt(Integer::intValue).toArray());
        }
        return local;
    }

    private static String text(List<int[]> rows) {
        return rows.stream().map(Arrays::toString).toList().toString();
    }
}
