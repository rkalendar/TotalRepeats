/**
 * Compressed rows of a PNG image that are all as the row above them: the filter byte 2 ("Up") and then only
 * zeros. A figure can have thousands between two families that are drawn, and to put them through the
 * compressor byte by byte took most of its time.
 *
 * <p>The result is one deflate block (RFC 1951) with a Huffman code made for such rows, of the size
 * that {@link java.util.zip.Deflater} reaches: two bits for 258 zeros. It is followed by an empty stored block, so that
 * it ends with a whole byte and the output of another compressor can follow.
 */
final class BlankRows {

    private static final int ADLER_BASE = 65521;
    /** The longest match, and the symbols that say so and that end the block. */
    private static final int MAX_MATCH = 258, LONGEST = 285, END = 256;
    /** The codes of the lengths of the codes (of 1, 3, and of none, singly or many in a row), first bit lowest: value, bits. */
    private static final int[] NONE = {0b00, 2}, ONE = {0b10, 2}, THREE = {0b01, 2}, SEVERAL = {0b011, 3}, MANY = {0b111, 3};
    /** The codes of the bytes 0 and 2, of the end, and of the length of the rest of a row, first bit lowest. */
    private static final int ZERO = 0b001, UP = 0b101, STOP = 0b011, REST = 0b111;

    private final byte[] out;
    private long at;                                          // in bits

    private BlankRows(int bytes) {
        out = new byte[bytes];
    }

    /** @param length bytes of a row with its filter byte, at least 2 */
    static byte[] compressed(int length, int rows) {
        final int matches = (length - 2) / MAX_MATCH;         // behind the filter byte and the first zero
        final int rest = (length - 2) % MAX_MATCH;
        int symbol = END + 1, base = 3, extra = 0;            // of the match for the rest, which has three bytes or more
        while (base + (1 << extra) <= rest) {
            base += 1 << extra;
            extra = Math.max(0, (++symbol - 261) / 4);
        }

        final int perRow = 6 + 2 * matches + (rest < 3 ? 3 * rest : 4 + extra);
        final BlankRows b = new BlankRows((int) ((200 + (long) perRow * rows) / 8 + 6));
        b.header(symbol);
        for (int y = 0; y < rows; y++) {
            b.put(UP, 3);
            b.put(ZERO, 3);
            b.at += 2L * matches;                             // the code of the longest match is 0, that of the distance 1 too
            if (rest < 3) {
                for (int i = 0; i < rest; i++) {
                    b.put(ZERO, 3);
                }
            } else {
                b.put(REST, 3);
                b.put(rest - base, extra);
                b.at++;
            }
        }
        b.put(STOP, 3);
        b.at = (b.at + 3 + 7) / 8 * 8 + 16;                   // a stored block of the length 0 ...
        b.put(0xFFFF, 16);                                    // ... and its complement
        return java.util.Arrays.copyOf(b.out, (int) (b.at / 8));
    }

    /** The Adler-32 checksum of these rows before they are compressed. */
    static long adler(int length, int rows) {
        final long n = rows % ADLER_BASE;
        final long sum = (1 + 2 * n) % ADLER_BASE;            // 1 and the filter bytes; the other sum is that of this one at each byte
        return length % ADLER_BASE * (n * (n + 2) % ADLER_BASE) % ADLER_BASE << 16 | sum;
    }

    /** Begins a block with one bit for the longest match and three for 0, 2, the end and {@code symbol}; the distance is always 1. */
    private void header(int symbol) {
        put(0b100, 3);                                        // not the last block; its own Huffman code
        put(LONGEST + 1 - 257, 5);                            // symbols
        put(0, 5);                                            // one distance
        put(18 - 4, 4);                                       // lengths of the codes of the code lengths 16, 17, 18, 0, 8, 7 ... 1
        for (int bits : new int[]{0, 3, 3, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 2}) {
            put(bits, 3);
        }
        put(THREE);                                           // 0
        put(NONE);
        put(THREE);                                           // 2
        none(END - 3);
        put(THREE);
        none(symbol - END - 1);
        put(THREE);
        none(LONGEST - symbol - 1);
        put(ONE);
        put(ONE);                                             // the distance
    }

    /** So many symbols in a row that do not occur. */
    private void none(int n) {
        while (n > 0) {
            final int k = Math.min(n, 138);
            if (k < 3) {
                put(NONE);
                n--;
            } else if (k < 11) {
                put(SEVERAL);
                put(k - 3, 3);
                n -= k;
            } else {
                put(MANY);
                put(k - 11, 7);
                n -= k;
            }
        }
    }

    private void put(int[] code) {
        put(code[0], code[1]);
    }

    /** Adds {@code bits} bits, at most 16, the lowest first. */
    private void put(int value, int bits) {
        final int v = value << (at & 7);
        int i = (int) (at >>> 3);
        for (int k = 0; v >>> k != 0; k += 8) {
            out[i++] |= (byte) (v >>> k);
        }
        at += bits;
    }
}
