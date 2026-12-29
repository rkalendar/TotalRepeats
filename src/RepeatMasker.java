/**
 * Finds the repeated blocks of sequences. Two maskers implement it: k-mer coverage
 * ({@link MaskingSequence}, the default) and pairwise extension of shared k-mers
 * ({@link MaskingPairwiseAlignmentSequence}, {@code -amask}).
 *
 * <p>In both, bases of {@code ssrmsk} other than 0 are short tandem repeats and belong to
 * no block, runs separated by at most {@code gap} bases are one block, and a block is
 * reported when it is longer than {@code minLenSeq}.
 */
public interface RepeatMasker {

    /** The repeat blocks of one sequence (lower case, as FastaReader delivers it), as [start, length, start, length, ...]. */
    int[] mask(String seq, byte[] ssrmsk, int kmer, int minLenSeq, int gap);

    /**
     * The repeat blocks of several sequences, in which a copy in one sequence makes a
     * repeat of a copy in another. The starts count through all sequences in turn; no
     * block crosses from one sequence into the next.
     */
    long[] maskCombined(String[] seqs, byte[][] ssrmsk, int kmer, int minLenSeq, int gap);

    /** Bases in the blocks of the last call. */
    long repeatLength();

    /** Gap and ambiguous bases in the sequences of the last call. */
    long gapsLength();
}
