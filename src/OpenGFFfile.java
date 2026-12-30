import java.io.BufferedReader;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;
import java.util.TreeMap;

public class OpenGFFfile {

    private static final String LENGTH_KEY = "Sequence length (bp)=";   // '#' in front since release 4

    private final ArrayList<int[]> bb;
    private int seqlen;
    private String name;

    public int getSeqLen() {
        return seqlen;
    }

    public String getName() {
        return name;
    }

    public ArrayList<int[]> getData() {
        return bb;
    }

    public OpenGFFfile(String gfffile) throws IOException {
        // Pairs (start, ±length) by ClusterID; TreeMap so that the last key is the row count
        TreeMap<Integer, List<Integer>> buckets = new TreeMap<>();
        long length = -1;
        long lastStop = 0;
        try (BufferedReader br = InputFile.reader(Paths.get(gfffile), StandardCharsets.UTF_8.newDecoder())) {
            String line;
            name = "";
            while ((line = br.readLine()) != null) {
                if (line.isEmpty()) {
                    continue;
                }

                if (line.startsWith(LENGTH_KEY, line.startsWith("#") ? 1 : 0)) {
                    length = Long.parseLong(line.substring(line.indexOf('=') + 1).trim());
                    if (length > Integer.MAX_VALUE) {
                        throw new IOException("a sequence of " + length + " bp is too long to redraw from its table");
                    }
                    continue;
                }
                if (line.startsWith("#")) {
                    continue;
                }

//Repeats search for:
//Seqid	Repeat	ClusterID	Start	Stop	Length	Strand	Phase
//NC_017854.1 Pyricularia oryzae 70-15 chromosome 7, whole genome shotgun sequence	STR	1	1	170	170	+	
                if (line.startsWith("Seqid")) {
                    continue;
                }

                String[] d = line.split("\t");
                if (d.length < 7) {
                    continue;  
                }
                // Columns (0-based):
                // 0: Seqid, 1: Repeat, 2: ClusterID, 3: Start, 4: Stop, 5: Length, 6: Strand, 7: Phase (optional)
                boolean plusStrand = "+".equals(d[6].trim());
                int clusterId = Integer.parseInt(d[2].trim());
                if (clusterId < 1) {
                    throw new IOException("invalid ClusterID " + clusterId);
                }
                int x = Integer.parseInt(d[3].trim()) - 1;     // 0-based start originally
                int ln = Integer.parseInt(d[5].trim());        // length              
                int signedStop = plusStrand ? ln : -ln;
                if ("".equals(name)) {
                    name = d[0];
                }

                lastStop = Math.max(lastStop, (long) x + ln);

                List<Integer> bucket = buckets.computeIfAbsent(clusterId, k -> new ArrayList<>());
                bucket.add(x);
                bucket.add(signedStop);
            }
        }

        if (length < 0 && buckets.isEmpty()) {
            throw new IOException("not an annotation table of TotalRepeats: " + gfffile);
        }
        seqlen = (int) (length >= 0 ? length : lastStop);

        // One row per ClusterID, empty ones included: the figure takes the row number as the
        // family, so a table without STRs must not move the other rows up.
        int rows = buckets.isEmpty() ? 0 : buckets.lastKey();
        bb = new ArrayList<>(rows);
        for (int id = 1; id <= rows; id++) {
            bb.add(buckets.getOrDefault(id, List.of()).stream().mapToInt(Integer::intValue).toArray());
        }
    }
}
