TotalRepeats 4.13.0
Self-calibrated, alignment-free discovery and pangenome comparison of repeat families.
An integrated genome-wide platform for rapid de novo identification, classification,
annotation, comparative (pangenome) analysis and visualization of repetitive elements.

Author:  Ruslan Kalendar (ruslan.kalendar@helsinki.fi)
Source:  https://github.com/rkalendar/TotalRepeats
Online:  https://digitalgens.org/repeats.html
License: GNU GPL v3.0 or later (LICENSE.txt)

Full documentation: README.md (this folder) and TotalRepeats_Run_Guide.docx.


REQUIREMENTS
  Java 26 or later (https://www.oracle.com/java/technologies/downloads/).
  Nothing else: TotalRepeats is a single JAR with no external dependencies,
  no database and no build step. Windows, Linux and macOS.


BASIC USAGE
  java -jar TotalRepeats.jar <input_file_or_folder> [options]

  The input (a FASTA file, or a folder of FASTA files; .gz files are read as they
  are) is always the first argument. Options follow in any order; names are
  case-insensitive and the leading dash is optional (kmer=19, -kmer=19 and
  --KMER=19 are equivalent).
  Run with no arguments or with -help for the full usage guide.

  Large inputs: give the JVM enough heap, e.g.
  java -Xms16g -Xmx32g -jar TotalRepeats.jar genome.fasta


EXAMPLES
  java -jar TotalRepeats.jar genome.fasta
  java -jar TotalRepeats.jar genome.fasta -seqshow -flanks=100
  java -jar TotalRepeats.jar genome.fasta -kmer=18 -sln=100
  java -jar TotalRepeats.jar genome.fasta -lib=/path/to/library.fasta
  java -jar TotalRepeats.jar /path/to/genomes/ -collate -out=/path/to/report/
  java -jar TotalRepeats.jar /path/to/genomes/ -homology


COMMON OPTIONS                                            default
  -kmer=N        k-mer size for repeat detection (9-21)   19
  -sln=N         minimum repeat block length, bp          80
  -gap=N         largest gap bridged inside a block       2 x kmer
  -flanks=N      flank length added to -seqshow output    0
  -seqshow       write repeat sequences into the table    off
  -msa, -msa=N   align each family to its seed, write aligned   off
                 FASTA and consensus (500 / N longest copies, 0 = all)
  -sensitive     after clustering, find old copies with the family       off
                 consensuses and the elements of -lib, and add them to
                 the mask and all reports
  -split         cut blocks that hold different elements side by      off
                 side, so that each comes into its own family
  -landscape     divergence of the copies of each family (their age):    off
                 tables and a figure (-landscape=N copies, 0 = all)
  -gff3, -bed    also write the repeat blocks for genome browsers       off
  -density       share of repeats in windows of 100 kb along the         off
                 sequences, <input>.density.bedgraph, for genome browsers
                 (-density=50k, 1m: windows of another length;
                 -density=100k/10: also files for the STRs and for each
                 of the 10 largest families, best together with -joint)
  -microsat      table of the microsatellites, <input>.microsat.tsv:     off
                 motif, number of units, place, repeat beside it;
                 with -joint, -collate, -combinemask also the units
                 in every genome, <report>_alleles.tsv
                 (-microsat=10/6/5/5/5/5: fewest units of 1-6 bp)
  -nossr         disable short tandem repeat detection    detection on
  -maskonly      soft-masked FASTA only                   off
  -lib=<path>    annotate families against a FASTA library (Repbase, Dfam, custom)
  -out=<path>    output folder                            folder of the input
  -image=WxH     figure size in pixels                    automatic
  -imgx=N        figure width scale (1-30)                10
  -contain       cluster by shared k-mers whatever their number (default: by
                 4-mer composition above 2.1 billion k-mers)
  -normal        single-threaded clustering               multithreaded

COMPARATIVE MODES (the input must be a folder; -joint also takes one file)
  -collate       mask each file on its own, cluster all files jointly
  -joint         one shared k-mer table over all files, then joint clustering;
                 with a single file, over all its sequences (chromosomes, contigs)
  -combinemask   joint clustering of previously masked (.msk) files
  -homology      mask everything homologous within or between the files;
                 what remains is unique to each sequence
  -homology=between  mask only what other files have too; repeats within
                 one file stay unmasked
  -insertions    with -joint, -collate or -combinemask: list the repeats that
                 one genome has and another lacks at the same place
  Every comparative run writes per-file reports, a combined report and a
  pangenome report (core / accessory / unique families, rarefaction and
  Heaps' law, genomic fluidity, Jaccard and Bray-Curtis distances with a UPGMA
  tree and its bootstrap support, presence patterns, copy-number variation,
  matrices and an SVG figure).

OTHER UTILITIES
  -readmask      re-cluster and redraw an existing soft-masked FASTA
  -readgff       redraw figures from an existing annotation table
  -extract       split a multi-record FASTA into one file per record
  -extunique     write the unmasked (unique) stretches of a masked FASTA
  -maskscomp     compare masks produced by different tools
  -version       print the release identifier


OUTPUT
  <input>.gff    tab-delimited repeat annotation table (one row per block)
  <input>.msk    soft-masked FASTA (repeats in lower case)
  <input>.png    repeat landscape, raster
  <input>.svg    repeat landscape, vector
  <input>_N_msa/family_<ClusterID>.fasta, <input>_N.consensus.fasta
                 family alignments and consensus sequences (with -msa)
  report_pangenome.txt / .tsv / _bp.tsv / _distance.tsv / .nwk / .svg
                 pangenome report of a comparative run
  A multi-record FASTA gets one set of outputs per record (<input>_N.*).
