import java.io.File;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import java.util.concurrent.atomic.AtomicInteger;
import javax.imageio.ImageIO;
import java.awt.image.BufferedImage;
import java.nio.file.Files;

/** The files written while the run goes on, and the figures of short records among them. */
final class FileQueueTest {

    private FileQueueTest() {
    }

    static void run() throws Exception {
        TestRunner.suite("FileQueue");
        queue();
        otherThreads();
        figures();
    }

    private static void queue() throws Exception {
        AtomicInteger written = new AtomicInteger();
        Thread[] by = new Thread[1];
        try (FileQueue q = new FileQueue()) {
            for (int i = 0; i < 500; i++) {
                q.add(100, () -> {
                    Thread.yield();
                    written.incrementAndGet();
                });
            }
            q.add(FileQueue.LARGE + 1, () -> by[0] = Thread.currentThread());
            TestRunner.ok("the files of a large record are written at once by the caller", by[0] == Thread.currentThread());
        }
        TestRunner.eq("when the queue is closed all files are written", 500, written.get());

        String thrown = "nothing";
        written.set(0);
        try (FileQueue q = new FileQueue()) {
            q.add(100, () -> {
                throw new IOException("disk full");
            });
        } catch (IOException e) {
            thrown = e.getMessage();
        }
        TestRunner.eq("a failure is thrown to the caller", "disk full", thrown);

        thrown = "nothing";
        try (FileQueue q = new FileQueue()) {
            q.add(100, () -> {
                throw new OutOfMemoryError("of a figure");
            });
            for (int i = 0; i < 20; i++) {
                q.add(100, written::incrementAndGet);
            }
        } catch (OutOfMemoryError e) {
            thrown = e.getMessage();
        }
        TestRunner.eq("so is an error, which the run reports", "of a figure", thrown);
    }

    /** What another thread fails with reaches the run as it was, which tells the user what to do about it. */
    private static void otherThreads() {
        RuntimeException mine = new IllegalStateException("odd letter");
        OutOfMemoryError memory = new OutOfMemoryError("heap");
        String seen = "";
        for (Throwable t : new Throwable[]{mine, memory}) {
            try {
                TotalRepeatsSearching.resultOf(java.util.concurrent.CompletableFuture.supplyAsync(() -> {
                    if (t instanceof Error e) {
                        throw e;
                    }
                    throw (RuntimeException) t;
                }));
            } catch (Throwable x) {
                seen += (x == t) ? "same " : x + " ";
            }
        }
        TestRunner.eq("what another thread fails with is thrown as it was", "same same ", seen);
        TestRunner.eq("and its result is the result", "done",
                TotalRepeatsSearching.resultOf(java.util.concurrent.CompletableFuture.supplyAsync(() -> "done")));
    }

    /** Figures of 500 families of which a record has a few: every block is there and nothing else. */
    private static void figures() throws Exception {
        Random rnd = new Random(4);
        File dir = Files.createTempDirectory("totalrepeats").toFile();
        int lost = 0;
        int foreign = 0;
        try {
            List<List<Integer>> filled = new ArrayList<>();
            java.io.PrintStream out = System.out;
            System.setOut(new java.io.PrintStream(java.io.OutputStream.nullOutputStream()));
            try (FileQueue q = new FileQueue()) {
                for (int f = 0; f < 12; f++) {
                    ArrayList<int[]> rows = new ArrayList<>();
                    List<Integer> with = new ArrayList<>();
                    for (int i = 0; i < 500; i++) {
                        boolean has = f > 0 && rnd.nextInt(100) == 0;
                        rows.add(has ? new int[]{4000, i % 2 == 0 ? 2000 : -2000} : new int[0]);
                        if (has) {
                            with.add(i);
                        }
                    }
                    filled.add(with);
                    q.add(10_000, new RepeatFigure(rows, new String[]{"x"}, "", 1).png(dir + "/" + f, 10, 0, 10_000, 0, 0, new int[0]));
                }
            } finally {
                System.setOut(out);
            }
            for (int f = 0; f < 12; f++) {
                BufferedImage image = ImageIO.read(new File(dir, f + ".png"));
                boolean[] near = new boolean[image.getHeight()];
                for (int i : filled.get(f)) {
                    int y = (i == 0) ? 90 : (i == 1) ? 130 : 180 + 11 * i;      // 11 pixels a row for 500 families
                    lost += (image.getRGB(2000, y) & 0xFFFFFF) == 0xFFFFFF ? 1 : 0;
                    for (int d = -20; d <= 20; d++) {
                        near[y + d] = true;
                    }
                }
                for (int y = 72; y < near.length; y++) {
                    for (int x = 0; !near[y] && x < image.getWidth(); x += 7) {
                        foreign += (image.getRGB(x, y) & 0xFFFFFF) == 0xFFFFFF ? 0 : 1;
                    }
                }
            }
        } finally {
            for (File f : dir.listFiles()) {
                f.delete();
            }
            dir.delete();
        }
        TestRunner.eq("figures of short records: no block is lost in a blank strip", 0, lost);
        TestRunner.eq("and nothing else is drawn", 0, foreign);
    }
}
