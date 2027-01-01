import java.io.IOException;
import java.util.concurrent.ForkJoinPool;
import java.util.concurrent.Semaphore;
import java.util.concurrent.atomic.AtomicReference;

/**
 * Writes files on other threads while the run goes on. An assembly of
 * thousands of contigs has several files for each, and to open and write them one after the
 * other took longer than to find the repeats.
 *
 * <p>What is printed about a file is printed before it is added, so the console shows the
 * same lines in the same order. The PNG figure of a large record is written at once by the
 * caller: it uses all threads itself. Files that take one thread and little memory are
 * added with the length 0, however large their record is.
 *
 * <p>{@link #close} waits for all files. A failure to write one stops the run as before: it
 * is thrown by the next call.
 */
final class FileQueue implements AutoCloseable {

    /** One file still to be written; it must not depend on anything the run changes later. */
    interface Output {

        void write() throws IOException;
    }

    /** Records longer than this are not queued, bp. */
    static final int LARGE = 2_000_000;

    private final int places = 4 * Math.max(1, ForkJoinPool.getCommonPoolParallelism());
    private final boolean threads = ForkJoinPool.getCommonPoolParallelism() > 0;
    private final Semaphore free = new Semaphore(places);
    private final AtomicReference<Throwable> failure = new AtomicReference<>();

    /** @param length of the record the file belongs to, bp; 0 if that does not matter */
    void add(int length, Output file) throws IOException {
        check();
        if (length > LARGE || !threads || !free.tryAcquire()) {
            file.write();                                     // also when the others are busy
            return;
        }
        ForkJoinPool.commonPool().execute(() -> {
            try {
                file.write();
            } catch (Throwable t) {
                failure.compareAndSet(null, t);
            } finally {
                free.release();
            }
        });
    }

    @Override
    public void close() throws IOException {
        free.acquireUninterruptibly(places);
        free.release(places);
        check();
    }

    private void check() throws IOException {
        switch (failure.getAndSet(null)) {
            case null -> {
            }
            case IOException e -> throw e;
            case Error e -> throw e;
            case RuntimeException e -> throw e;
            case Throwable t -> throw new IllegalStateException(t);
        }
    }
}
