import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import static java.nio.charset.StandardCharsets.UTF_8;

/** GFF3 and BED lines of a few known blocks: coordinates, strands, order, names and escapes. */
final class BrowserTracksTest {

    private BrowserTracksTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("BrowserTracks");
        List<int[]> clusters = List.of(
                new int[]{500, 20},                    // STR
                new int[]{0, 100},                     // UCRP
                new int[]{900, 100, 200, -50},         // family 3
                new int[0],                            // family 4 has no block here
                new int[]{200, 40},                    // family 5, named by the library
                new int[]{200, 50});                   // family 6, whose entry has no usable name
        int[] refclust = {0, 0, 0, 0, 0, 2, 3};
        String[] library = {"other", "L1;x=1,50%\tLINE Homo sapiens", " "};
        Path dir = Files.createTempDirectory("totalrepeats-tracks");
        String base = dir.resolve("r").toString();
        try {
            BrowserTracks t = new BrowserTracks("gi|1 ы", 1000, clusters, refclust, library);
            t.writeGff3(base);
            t.writeBed(base);
            String id = "gi|1%20%D1%8B";
            String repeat = id + "\tTotalRepeats\trepeat_region\t";
            TestRunner.eq("GFF3", String.join("\n",
                    "##gff-version 3",
                    "#TotalRepeats " + TotalRepeats.VERSION,
                    "##sequence-region " + id + " 1 1000",
                    repeat + "1\t100\t.\t.\t.\tName=UCRP;class=UCRP",
                    repeat + "201\t240\t.\t+\t.\tName=L1%3Bx%3D1%2C50%25;class=CRP;cluster=5",
                    repeat + "201\t250\t.\t-\t.\tName=family_3;class=CRP;cluster=3",
                    repeat + "201\t250\t.\t+\t.\tName=family_6;class=CRP;cluster=6",
                    id + "\tTotalRepeats\ttandem_repeat\t501\t520\t.\t.\t.\tName=STR;class=STR",
                    repeat + "901\t1000\t.\t+\t.\tName=family_3;class=CRP;cluster=3", ""),
                    Files.readString(Path.of(base + ".gff3"), UTF_8));
            String chrom = "gi|1_ы\t";
            TestRunner.eq("BED", String.join("\n",
                    chrom + "0\t100\tUCRP\t0\t.\t0\t100\t102,102,102",
                    chrom + "200\t240\tL1;x=1,50%\t0\t+\t200\t240\t0,0,255",
                    chrom + "200\t250\tfamily_3\t0\t-\t200\t250\t255,0,0",
                    chrom + "200\t250\tfamily_6\t0\t+\t200\t250\t0,0,255",
                    chrom + "500\t520\tSTR\t0\t.\t500\t520\t0,102,0",
                    chrom + "900\t1000\tfamily_3\t0\t+\t900\t1000\t0,0,255", ""),
                    Files.readString(Path.of(base + ".bed"), UTF_8));
        } finally {
            Files.deleteIfExists(Path.of(base + ".gff3"));
            Files.deleteIfExists(Path.of(base + ".bed"));
            Files.deleteIfExists(dir);
        }
    }
}
