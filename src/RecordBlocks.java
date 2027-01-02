import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * The blocks of a combined run by record, found in one pass however many records there are.
 *
 * <p>Blocks are rows of start, length, start, length ...; a length is negative on the other strand.
 * They come in the GLOBAL coordinates of all records together and leave in the LOCAL ones of a record,
 * which is never longer than an array.
 */
final class RecordBlocks {

    private static final int[] NONE = {};

    private final int rows;
    private final int[] first;      // of each record, in the next three
    private final int[] row;
    private final int[] start;
    private final int[] length;

    /** @param ends where each record ends in global coordinates */
    RecordBlocks(List<long[]> blocks, long[] ends) {
        rows = blocks.size();
        first = new int[ends.length + 1];
        for (long[] z : blocks) {
            for (int j = 0; j + 1 < z.length; j += 2) {
                first[recordOf(z[j], ends)]++;
            }
        }
        int n = 0;
        for (int r = 0; r <= ends.length; r++) {       // the last counts what lies behind all records
            final int k = first[r];
            first[r] = n;
            n += k;
        }
        row = new int[n];
        start = new int[n];
        length = new int[n];
        final int[] at = first.clone();
        for (int i = 0; i < rows; i++) {
            final long[] z = blocks.get(i);
            for (int j = 0; j + 1 < z.length; j += 2) {
                final int r = recordOf(z[j], ends);
                if (r == ends.length) {
                    continue;
                }
                final int k = at[r]++;
                final long bp = Math.min(Math.abs(z[j + 1]), ends[r] - z[j]);      // no further than the record
                row[k] = i;
                start[k] = (int) (z[j] - (r == 0 ? 0 : ends[r - 1]));
                length[k] = (int) (z[j + 1] < 0 ? -bp : bp);
            }
        }
    }

    /** The same for a single row. */
    RecordBlocks(long[] blocks, long[] ends) {
        this(List.of(blocks), ends);
    }

    /** The record that holds a position; an empty one holds none. */
    private static int recordOf(long position, long[] ends) {
        final int i = Arrays.binarySearch(ends, position + 1);
        if (i < 0) {
            return -i - 1;
        }
        int r = i;
        while (r > 0 && ends[r - 1] == ends[r]) {
            r--;
        }
        return r;
    }

    /** All rows of a record, also the empty ones, in their order. */
    ArrayList<int[]> of(int record) {
        final ArrayList<int[]> local = new ArrayList<>(rows);
        int k = first[record];
        for (int i = 0; i < rows; i++) {
            final int from = k;
            int size = 0;
            for (; k < first[record + 1] && row[k] == i; k++) {
                size += length[k] == 0 ? 0 : 2;
            }
            local.add(size == 0 ? NONE : cut(from, k, size));
        }
        return local;
    }

    /** The first row of a record. */
    int[] firstOf(int record) {
        return of(record).getFirst();
    }

    private int[] cut(int from, int to, int size) {
        final int[] z = new int[size];
        for (int k = from, j = 0; k < to; k++) {
            if (length[k] != 0) {
                z[j++] = start[k];
                z[j++] = length[k];
            }
        }
        return z;
    }
}
