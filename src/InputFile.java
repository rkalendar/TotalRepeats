import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.CharsetDecoder;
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

    /** {@code name} without the extension of a compressed file and of its index. */
    static String plainName(String name) {
        return name.replaceFirst("(?i)\\.gz(\\.(tbi|csi|gzi))?$", "");
    }
}
