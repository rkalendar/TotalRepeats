import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Random;
import java.util.Set;

/**
 * The simulated genomes of the README benchmark, and the scoring of an annotation table
 * against what was planted in them.
 *
 * <pre>
 * java tools/SimulatedRepeats.java make  dir [seedShift]
 * java tools/SimulatedRepeats.java score genome.fasta.truth table.gff [minOverlap]
 * </pre>
 *
 * <p>{@code make} writes the six genomes, each with a {@code .truth} table of the planted
 * copies. A genome is a random sequence of copies of all its elements, each copy after a
 * unique random spacer of 300-400 bp. Every base of a copy is replaced by one of the other
 * three with the given probability. The seeds are fixed; seedShift gives further genomes
 * of the same design.
 *
 * <p>{@code score} takes the repeat blocks of the table, without the STR rows. A block
 * belongs to the planted copy it overlaps most, and is projected onto the element, with
 * the strand corrected. Two blocks are homologous when they come from the same element and
 * their projections overlap by at least minOverlap (default 0.5) of the shorter one.
 * Recall is the share of homologous pairs that are in one cluster, precision the share of
 * pairs in one cluster that are homologous.
 */
public final class SimulatedRepeats {

    /** One benchmark condition; reversed is the share of copies planted as reverse complement. */
    private record Condition(String name, long seed, int families, int copies, int length,
            double divergence, double reversed) {
    }

    private static final Condition[] CONDITIONS = {
        new Condition("d02", 1, 20, 50, 800, 0.015, 0),
        new Condition("d08", 2, 30, 60, 500, 0.06, 0),
        new Condition("d10", 3, 20, 50, 2000, 0.075, 0),
        new Condition("d10rc", 4, 20, 50, 800, 0.075, 0.5),
        new Condition("d15", 5, 20, 50, 800, 0.1125, 0),
        new Condition("d25", 6, 20, 50, 800, 0.1875, 0)};

    private SimulatedRepeats() {
    }

    public static void main(String[] args) throws IOException {
        if (args.length >= 2 && args[0].equals("make")) {
            Path dir = Files.createDirectories(Path.of(args[1]));
            long shift = args.length > 2 ? Long.parseLong(args[2]) : 0;
            for (Condition c : CONDITIONS) {
                make(c, c.seed() + shift, dir.resolve(c.name() + ".fasta"));
            }
        } else if (args.length >= 3 && args[0].equals("score")) {
            score(Path.of(args[1]), Path.of(args[2]), args.length > 3 ? Double.parseDouble(args[3]) : 0.5);
        } else {
            System.err.println("SimulatedRepeats make dir [seedShift] | score genome.fasta.truth table.gff [minOverlap]");
            System.exit(2);
        }
    }

    private static void make(Condition c, long seed, Path file) throws IOException {
        Random rnd = new Random(seed);
        char[][] element = new char[c.families()][];
        List<Integer> order = new ArrayList<>();
        for (int f = 0; f < c.families(); f++) {
            element[f] = dna(rnd, c.length());
            order.addAll(Collections.nCopies(c.copies(), f));
        }
        Collections.shuffle(order, rnd);

        StringBuilder seq = new StringBuilder();
        StringBuilder truth = new StringBuilder("#Start\tStop\tFamily\tStrand\n");
        for (int f : order) {
            seq.append(dna(rnd, 300 + rnd.nextInt(101)));
            char[] copy = element[f].clone();
            for (int i = 0; i < copy.length; i++) {
                if (rnd.nextDouble() < c.divergence()) {
                    char old = copy[i];
                    do {
                        copy[i] = "acgt".charAt(rnd.nextInt(4));
                    } while (copy[i] == old);
                }
            }
            boolean reverse = rnd.nextDouble() < c.reversed();
            if (reverse) {
                char[] rc = new char[copy.length];
                for (int i = 0; i < rc.length; i++) {
                    rc[i] = "tgca".charAt("acgt".indexOf(copy[copy.length - 1 - i]));
                }
                copy = rc;
            }
            truth.append(seq.length() + 1).append('\t').append(seq.length() + copy.length).append('\t')
                    .append(f + 1).append('\t').append(reverse ? '-' : '+').append('\n');
            seq.append(copy);
        }
        seq.append(dna(rnd, 350));

        StringBuilder fasta = new StringBuilder(">" + file.getFileName() + "\n");
        for (int i = 0; i < seq.length(); i += 80) {
            fasta.append(seq, i, Math.min(seq.length(), i + 80)).append('\n');
        }
        Files.writeString(file, fasta);
        Files.writeString(Path.of(file + ".truth"), truth);
    }

    private static char[] dna(Random rnd, int n) {
        char[] c = new char[n];
        for (int i = 0; i < n; i++) {
            c[i] = "acgt".charAt(rnd.nextInt(4));
        }
        return c;
    }

    private static void score(Path truthFile, Path table, double minOverlap) throws IOException {
        List<int[]> copies = new ArrayList<>();          // start, stop, family, reversed; ascending
        for (String line : Files.readAllLines(truthFile)) {
            if (!line.startsWith("#")) {
                String[] t = line.split("\t");
                copies.add(new int[]{Integer.parseInt(t[0]), Integer.parseInt(t[1]), Integer.parseInt(t[2]),
                    t[3].equals("-") ? 1 : 0});
            }
        }
        List<int[]> blocks = new ArrayList<>();          // family (0 = none), from, to, cluster (0 = none)
        Set<Integer> clusters = new HashSet<>();
        int clustered = 0;
        for (String line : Files.readAllLines(table)) {
            String[] t = line.split("\t");
            if (line.startsWith("#") || t.length < 6 || t[2].equals("ClusterID") || t[1].contains("STR")) {
                continue;
            }
            int cluster = Integer.parseInt(t[2]);
            if (cluster >= 3) {
                clustered++;
                clusters.add(cluster);
            }
            blocks.add(project(copies, Integer.parseInt(t[3]), Integer.parseInt(t[4]), cluster >= 3 ? cluster : 0));
        }

        long homologous = 0, together = 0, both = 0;
        for (int i = 0; i < blocks.size(); i++) {
            int[] a = blocks.get(i);
            for (int j = i + 1; j < blocks.size(); j++) {
                int[] b = blocks.get(j);
                int overlap = Math.min(a[2], b[2]) - Math.max(a[1], b[1]) + 1;
                boolean h = a[0] != 0 && a[0] == b[0] && overlap > 0
                        && overlap >= minOverlap * (Math.min(a[2] - a[1], b[2] - b[1]) + 1);
                boolean same = a[3] != 0 && a[3] == b[3];
                homologous += h ? 1 : 0;
                together += same ? 1 : 0;
                both += h && same ? 1 : 0;
            }
        }
        System.out.printf(Locale.ROOT, "blocks %d  clustered %.1f%%  precision %.3f  recall %.3f  clusters %d%n",
                blocks.size(), 100.0 * clustered / Math.max(1, blocks.size()),
                (double) both / Math.max(1, together), (double) both / Math.max(1, homologous), clusters.size());
    }

    /** The part of the element that a block covers, by the planted copy it overlaps most. */
    private static int[] project(List<int[]> copies, int start, int stop, int cluster) {
        int[] best = null;
        int most = 0;
        for (int[] c : copies) {
            int overlap = Math.min(stop, c[1]) - Math.max(start, c[0]) + 1;
            if (overlap > most) {
                most = overlap;
                best = c;
            }
        }
        if (best == null) {
            return new int[]{0, 0, -1, cluster};
        }
        int from = Math.max(start, best[0]) - best[0], to = Math.min(stop, best[1]) - best[0];
        int last = best[1] - best[0];
        return best[3] == 0 ? new int[]{best[2], from, to, cluster}
                : new int[]{best[2], last - to, last - from, cluster};
    }
}
