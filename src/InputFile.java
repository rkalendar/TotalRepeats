import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.ByteBuffer;
import java.nio.charset.CharacterCodingException;
import java.nio.charset.Charset;
import java.nio.charset.CharsetDecoder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPInputStream;

/**
 * Opens an input file, gzip-compressed or not. What it is, is told by its first two bytes and
 * not by its name, so a {@code .gz} that was already unpacked, or a compressed file without the
 * extension, is read as well. Files of {@code bgzip}, a series of gzip members, are read whole.
 */
final class InputFile {

    private static final int BUFFER = 1 << 16;
    private static final Charset LOCAL = local();

    private InputFile() {
    }

    /** The bytes of {@code file}, unpacked if it is compressed. */
    static InputStream open(Path file) throws IOException {
        final InputStream in = new BufferedInputStream(Files.newInputStream(file), BUFFER);
        try {
            in.mark(2);
            final boolean gzip = in.read() == 0x1f && in.read() == 0x8b;
            in.reset();
            return gzip ? new GZIPInputStream(in, BUFFER) : in;
        } catch (IOException | RuntimeException e) {
            in.close();
            throw e;
        }
    }

    /** The text of {@code file}; what {@code decoder} does with malformed bytes is up to it. */
    static BufferedReader reader(Path file, CharsetDecoder decoder) throws IOException {
        return new BufferedReader(new InputStreamReader(open(file), decoder));
    }

    /**
     * The lines of a sequence file, every byte as the character of the same number: sequences
     * are ASCII and are read fastest so. The lines with names are for {@link #text}.
     */
    static BufferedReader lines(Path file) throws IOException {
        return lines(open(file));
    }

    static BufferedReader lines(InputStream in) throws IOException {
        return new BufferedReader(new InputStreamReader(sequences(in), StandardCharsets.ISO_8859_1));
    }

    /** The bytes of a sequence file, from its first line on; {@code in} is closed if they cannot be read. */
    static InputStream sequences(InputStream in) throws IOException {
        final InputStream s = in.markSupported() ? in : new BufferedInputStream(in, BUFFER);
        try {
            s.mark(3);
            final int a = s.read();
            final int b = s.read();
            if ((a == 0xFF && b == 0xFE) || (a == 0xFE && b == 0xFF)) {
                throw new IOException("the file is in UTF-16; save it as UTF-8");
            }
            if (a != 0xEF || b != 0xBB || s.read() != 0xBF) {     // the mark of UTF-8 is no part of the first line
                s.reset();
            }
            return s;
        } catch (IOException | RuntimeException e) {
            s.close();
            throw e;
        }
    }

    /** The text of a line of {@link #lines}: UTF-8 or, if it is not that, in the encoding of this computer. */
    static String text(String line) {
        if (isAscii(line)) {
            return line;
        }
        final byte[] bytes = line.getBytes(StandardCharsets.ISO_8859_1);
        try {
            return StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(bytes)).toString();
        } catch (CharacterCodingException e) {
            return new String(bytes, LOCAL);
        }
    }

    static boolean isAscii(String s) {
        for (int i = 0; i < s.length(); i++) {
            if (s.charAt(i) > 127) {
                return false;
            }
        }
        return true;
    }

    /** That of old text files, for instance windows-1251; where it is UTF-8 itself, Latin-1. */
    private static Charset local() {
        final String name = System.getProperty("native.encoding", "");
        try {
            final Charset c = Charset.forName(name);
            return c.equals(StandardCharsets.UTF_8) || c.equals(StandardCharsets.US_ASCII) ? StandardCharsets.ISO_8859_1 : c;
        } catch (IllegalArgumentException e) {
            return StandardCharsets.ISO_8859_1;
        }
    }

    /** What is thrown for a line of a sequence that is not ASCII; so are files that are no text. */
    static IOException foreign(long line) {
        return new IOException("line " + line + " of the file has characters that are not Latin letters; only names, after \">\", may have them");
    }

    /** {@code name} without the extension of a compressed file and of its index. */
    static String plainName(String name) {
        return name.replaceFirst("(?i)\\.gz(\\.(tbi|csi|gzi))?$", "");
    }
}
