import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Random;
import java.util.zip.GZIPOutputStream;
import static java.nio.charset.StandardCharsets.US_ASCII;

/** Reading of gzip files: told by their content, in one member or in many, damaged ones reported. */
final class InputFileTest {

    private InputFileTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("InputFile");
        Random rnd = new Random(5);
        StringBuilder sb = new StringBuilder(">r\n");
        for (int i = 0; i < 300_000; i++) {
            sb.append("ACGT".charAt(rnd.nextInt(4))).append(i % 60 == 59 ? "\n" : "");
        }
        byte[] text = sb.toString().getBytes(US_ASCII);
        Path file = Files.createTempFile("totalrepeats-input", ".gz");
        try {
            TestRunner.ok("a plain file, whatever its name", Arrays.equals(text, read(file, text)));
            byte[] one = gzip(text, 0, text.length);
            TestRunner.ok("a compressed file", Arrays.equals(text, read(file, one)));

            // as bgzip writes them: a series of members, the last one empty
            for (int step : new int[]{997, 65280}) {
                ByteArrayOutputStream many = new ByteArrayOutputStream();
                for (int i = 0; i < text.length; i += step) {
                    many.write(gzip(text, i, Math.min(step, text.length - i)));
                }
                many.write(gzip(text, 0, 0));
                TestRunner.ok("members of " + step + " bytes", Arrays.equals(text, read(file, many.toByteArray())));
            }

            for (byte[] small : new byte[][]{{}, {0x1f}, {'A'}, {'\n', '>'}}) {
                TestRunner.ok("a file of " + small.length + " bytes", Arrays.equals(small, read(file, small)));
            }
            Files.write(file, Arrays.copyOf(one, one.length / 2));
            TestRunner.ok("half of a compressed file is an error", fails(file));
            byte[] damaged = one.clone();
            damaged[damaged.length - 6] ^= 1;                    // in the checksum
            Files.write(file, damaged);
            TestRunner.ok("a wrong checksum is an error", fails(file));
        } finally {
            Files.deleteIfExists(file);
        }
        TestRunner.eq("plain name", "a.fa a.gff3 a.bed a.gzip gz a.gz.fa", String.join(" ", InputFile.plainName("a.fa.gz"),
                InputFile.plainName("a.gff3.gz.tbi"), InputFile.plainName("a.bed.GZ"), InputFile.plainName("a.gzip"),
                InputFile.plainName("gz"), InputFile.plainName("a.gz.fa")));
    }

    private static boolean fails(Path file) {
        try {
            FastaReader.fromPath(file);
            return false;
        } catch (IOException e) {
            return true;
        }
    }

    private static byte[] read(Path file, byte[] content) throws IOException {
        Files.write(file, content);
        try (InputStream in = InputFile.open(file)) {
            return in.readAllBytes();
        }
    }

    static byte[] gzip(byte[] b, int from, int length) throws IOException {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        try (GZIPOutputStream z = new GZIPOutputStream(out)) {
            z.write(b, from, length);
        }
        return out.toByteArray();
    }
}
