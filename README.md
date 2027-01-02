# TotalRepeats

**an integrated genome-wide platform for rapid de novo identification, classification, annotation, comparative analysis (pangenome), and visualization of repetitive elements**

[![Java](https://img.shields.io/badge/Java-26+-orange.svg?logo=openjdk)](https://www.oracle.com/java/technologies/downloads/)
[![Platform](https://img.shields.io/badge/Platform-Windows%20%7C%20Linux%20%7C%20macOS-blue.svg)]()
[![Online Tool](https://img.shields.io/badge/Try%20Online-TotalRepeats-green.svg)](https://digitalgens.org/repeats.html)
[![License](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE.txt)

Documentation: this file · [TotalRepeats_overview.md](TotalRepeats_overview.md) (one-page summary with the workflow figure `TotalRepeats_workflow.svg`) · `TotalRepeats_Run_Guide.docx` (the same documentation as a Word document, generated from this file with `tools/md2docx.py`).

---

## TotalRepeats at a glance

TotalRepeats is *self-calibrated, alignment-free discovery and pangenome comparison of repeat families* in one program. One command takes a FASTA file, or a folder of genomes, through the whole repeat analysis and leaves nothing to a second tool:

- **One tool for the whole task.** Short tandem repeat detection, *de novo* repeat discovery, soft-masking, clustering of copies into families, strand assignment, optional naming against a library, publication-ready figures, and — for several genomes — a complete pangenome analysis, all from a single run. There is no pipeline of third-party programs to install, configure or keep compatible.
- **Nothing to install but Java.** A single JAR with no external dependencies, no database and no build step. The same file runs on Windows, Linux and macOS, on a laptop or an HPC node.
- **No repeat library required.** Repeats are discovered from the sequence itself by k-mer frequency, so TotalRepeats finds the repeats that are actually in the genome — including those absent from every curated database — and works for any organism. A library (Repbase, Dfam/FamDB or your own FASTA) is optional: it names the families found and, with `-sensitive`, adds the copies of its elements.
- **Alignment-free identification and clustering, and therefore fast.** By default, neither step performs any alignment: detection finds the k-mers that occur at least twice on the two strands, and families are built from the k-mers that the copies share and from their order. On a 4-core laptop a bacterial genome takes seconds and a repeat-rich 15 Mb eukaryotic chromosome about four seconds end to end, human chromosome 1 (249 Mb) ten seconds (see [Measured runtimes](#measured-runtimes)). Multiple sequence alignment is a special case, used only once the families have been found: the optional [`-msa`](#-msa--family-alignments-and-consensus-sequences) step collects the copies of each family, aligns them and derives a consensus for further analysis.
- **Self-calibrated thresholds.** A copy joins a family when what it shares with the family seed clears a chance level that is *computed for the two blocks* from their lengths, instead of a fixed sequence-identity cutoff. Checked against local alignment on seven real genomes, the alignment covers at least half of the member in 94–99 % of the seed–member pairs the default measure groups (see [Clustering measures](#clustering-measures)).
- **Deterministic and reproducible.** Clustering runs on all CPU cores by default, and its output is byte-identical whatever the thread count. Pangenome rarefaction curves are computed exactly, not by random permutation. Every output file carries the release identifier that produced it.
- **Pangenome scale.** The comparative modes address all input files with 64-bit coordinates over a virtual concatenation, so the combined input is limited by RAM, not by Java's 2.1 Gb single-sequence cap. The pangenome report gives core / soft-core / shell / cloud families, rarefaction with a Heaps' law openness estimate, Jaccard and Bray–Curtis genome distances with a UPGMA tree, presence patterns and copy-number variation.
- **The inverse question too.** `-homology` masks everything that is homologous within or between genomes and leaves the sequence that is *unique* to each, and `-extunique` writes those regions out — the same engine answers "what is repeated?" and "what is single-copy?".

---

## Table of Contents

- [TotalRepeats at a glance](#totalrepeats-at-a-glance)
- [Overview](#overview)
- [Key Features](#key-features)
- [How It Works](#how-it-works)
- [Requirements](#requirements)
- [Installation](#installation)
  - [Running the test suite](#running-the-test-suite)
- [Quick Start](#quick-start)
- [Usage](#usage)
  - [Basic Syntax](#basic-syntax)
  - [Memory Configuration](#memory-configuration)
  - [Common Options](#common-options)
  - [Advanced Options](#advanced-options)
- [Detailed Option Reference](#detailed-option-reference)
  - [`-msa` — family alignments and consensus sequences](#-msa--family-alignments-and-consensus-sequences)
  - [`-sensitive` — finding old copies](#-sensitive--finding-old-copies)
  - [`-split` — separating composite blocks](#-split--separating-composite-blocks)
  - [`-landscape` — age of the repeats](#-landscape--age-of-the-repeats)
  - [`-gff3` and `-bed` — files for genome browsers](#-gff3-and--bed--files-for-genome-browsers)
  - [`-density` — share of repeats along the sequences](#-density--share-of-repeats-along-the-sequences)
  - [`-microsat` — table of microsatellites](#-microsat--table-of-microsatellites)
  - [Microsatellites in several genomes](#microsatellites-in-several-genomes)
  - [Clustering measures](#clustering-measures)
  - [Benchmark: sensitivity and speed on simulated genomes](#benchmark-sensitivity-and-speed-on-simulated-genomes)
  - [Measured runtimes](#measured-runtimes)
  - [Choosing a measure](#choosing-a-measure)
  - [Comparing the comparative modes](#comparing-the-comparative-modes)
  - [`-joint` with one file of many sequences](#-joint-with-one-file-of-many-sequences)
  - [Pangenome report](#pangenome-report)
  - [`-insertions` — repeats that another genome lacks](#-insertions--repeats-that-another-genome-lacks)
- [Input/Output Formats](#inputoutput-formats)
- [Example Workflows](#example-workflows)
- [Troubleshooting](#troubleshooting)
- [FAQ](#faq)
- [Release notes](#release-notes)
- [Author & Contact](#author--contact)
- [Citation](#citation)
- [License](#license)
- [Related Tools](#related-tools)

---

## Overview

TotalRepeats is a *de novo* tool for the genome-wide identification, classification, annotation, visualization, and pangenomic comparison of repetitive DNA elements. It detects a broad spectrum of repeat types, including:

- **Mobile genetic elements** — retrotransposons (LINEs, SINEs, LTR elements) and DNA transposons
- **Tandem arrays** — microsatellites (SSRs), minisatellites, telomeric repeats, centromeric satellite DNA
- **Gene duplication** — duplicated genes and copy-number variants
- **Large-scale structural variations** — segmental duplications, rearrangements

The tool is intended for comparative genomics, evolutionary biology, structural-variation studies, and general bioinformatics analysis. It scales from a single locus to a pangenome: the same command analyses one sequence, every record of a multi-record FASTA, every file of a folder, or a folder of assemblies compared jointly. Repeat detection is a single streaming k-mer pass over both strands; family clustering and library annotation are **multithreaded** and run across the available CPU cores on workstation and HPC hardware alike. Measured runtimes are given under [Benchmark](#benchmark-sensitivity-and-speed-on-simulated-genomes) and [Measured runtimes](#measured-runtimes).

In addition, the `-homology` mode inverts the search to report **unique (single-copy) sequence** — regions occurring only once across the whole genome or within an individual chromosome (see [`-homology`](#-homology--homology-masking)).

---

## Key Features

| Feature | Description |
|---|---|
| 🔍 ***De novo* detection** | k-mer-based identification of every repeat class listed in the [Overview](#overview) — no prior repeat library required, no taxon-specific assumptions |
| 🧪 **Self-calibrated clustering** | Copies are grouped into families against a chance floor measured from the run's own data per length class, not a fixed identity cutoff; 98–100 % of grouped pairs confirmed by alignment on real genomes |
| 🧾 **Family alignments** | Optional (`-msa`): every family aligned to its seed, with a consensus sequence per family, ready for tree building or for use as a library |
| 🧮 **Family summary** | For every family: copies, length, share of the sequence and, when it stands in tandem, the length of the unit and of the higher-order repeat — satellites are seen without a separate program (see [Repeat Family Table](#repeat-family-table)) |
| 🧬 **Comparative analysis** | Analyse multiple genomes or assemblies simultaneously with synchronized repeat clustering: the same family keeps the same `ClusterID`, colour and label in every per-file and combined report |
| 🔀 **Polymorphism detection** | Repeats that one genome has and another lacks at the same place, with exact ends and target site duplications (`-insertions`), without whole-genome alignment |
| 🧩 **Pangenome analysis** | Core / soft-core / shell / cloud family classification, exact rarefaction curves with a Heaps' law openness estimate, Jaccard and Bray–Curtis genome distances with a UPGMA tree, presence patterns, copy-number variation, copy-number and bp matrices and a summary figure — from every comparative mode (`-collate`, `-joint`, `-combinemask`) |
| 🗄️ **Pangenome-scale inputs** | Comparative analysis is not limited by the ~2.1 GB single-sequence cap — inputs are concatenated virtually and addressed with 64-bit coordinates |
| 📚 **External annotation** | Name repeat families against Repbase, Dfam/FamDB, or a custom species-specific library (optional) |
| 🔎 **Unique sequence** | `-homology` masks all homologous sequence within and between genomes and keeps what is single-copy; `-extunique` extracts those regions |
| 📊 **Vector and raster visualization** | PNG and SVG repeat landscapes, annotated maps, and comparative views, with adjustable dimensions (`image=`, `imgx=`) |
| ⚡ **Deterministic multithreading** | Clustering and annotation run on all cores by default (`-normal` forces one thread) and give **identical, reproducible** output on every run, whatever the thread count |
| 🔬 **Microsatellite table** | Motif, number of units, place and purity of every microsatellite, and whether a repeat lies beside it, which matters for PCR markers; in a comparison of genomes the number of units in each, which shows the polymorphic loci (`-microsat`) |
| 📦 **Zero dependencies** | One JAR, Java 26+, nothing else; the test suite (1739 checks) needs only a JDK |
| 🏷️ **Provenance** | The release identifier is printed by `-version`, at the start of every run and in the header of every annotation table |

---

## How It Works

```
┌──────────────────────────────────────────────────────────────────────────┐
│                       TotalRepeats Pipeline                              │
├──────────────────────────────────────────────────────────────────────────┤
│                                                                          │
│  1. INPUT                    2. MASKING                                  │
│  ┌────────────────┐          ┌─────────────────────────────┐             │
│  │ FASTA files    │────────▶ │ STR / low-complexity scan   │             │
│  │ (single or dir)│          │ k-mer counting, both strands│             │
│  └────────────────┘          │ Coverage → repeat blocks    │             │
│                              └─────────────┬───────────────┘             │
│                                            │                             │
│  3. CLUSTERING                             ▼                             │
│  ┌──────────────────────────────────────────────────────────┐            │
│  │ • Group repeat copies into families by similarity        │            │
│  │ • Classify: tandem (STR), unclustered (UCRP),            │            │
│  │   clustered family (CRP), with strand                    │            │
│  │ • Multithreaded comparison: k-mers that blocks share and │            │
│  │   the order in which they stand                          │            │
│  └─────────────────────────┬────────────────────────────────┘            │
│                            │                                             │
│  4. ANNOTATION             ▼               5. OUTPUT                     │
│  ┌──────────────────────────┐    ┌──────────────────────────┐            │
│  │ Name families against    │───▶│ Repeat annotation tables │            │
│  │ Repbase / Dfam / custom  │    │ Soft-masked FASTA        │            │
│  │ library (optional)       │    │ PNG / SVG visualizations │            │
│  └──────────────────────────┘    │ Summary statistics       │            │
│                                  │ Pangenome report         │            │
│                                  └──────────────────────────┘            │
│                                                                          │
└──────────────────────────────────────────────────────────────────────────┘
```

1. **Input** — Reads one or more FASTA files (or an entire directory of genomes). Each record of a multi-record file is analysed on its own.
2. **Masking** — Finds short tandem / low-complexity repeats with a sliding diversity score, then counts all k-mers on both strands, marks per-base coverage by k-mers that occur at least twice, and merges covered runs into repeat blocks. The result is a soft-masked sequence and the block coordinates.
3. **Clustering** — Groups repeat blocks into families by sequence similarity in both orientations and records the strand of every copy; each block ends up as a tandem repeat (`STR`), an unclustered dispersed repeat (`UCRP`) or a member of a clustered family (`CRP`).
4. **Annotation** *(optional)* — Matches each family against Repbase, Dfam/FamDB, or a custom library and labels it with the matching entry.
5. **Output** — Produces repeat annotation tables, soft-masked FASTA, PNG and SVG images, summary statistics and, for a comparative run, the pangenome report.

---

## Requirements

| Requirement | Details |
|---|---|
| **Java** | Version **26** or higher ([download](https://www.oracle.com/java/technologies/downloads/)); tested with JDK 26 |
| **OS** | Windows, Linux, or macOS — platform-independent |
| **RAM** | Depends on genome size (see [Memory Configuration](#memory-configuration)) |
| **Anything else** | Nothing: no libraries, databases, Python/R packages or external programs |

> **Verify your Java version:**
> ```bash
> java -version
> ```
> If you see a version below 26, update Java or install via [Conda](#option-2-using-conda).

**Setting `JAVA_HOME` / `PATH`:** <https://www.java.com/en/download/help/path.html>

---

## Installation

### Option 1: Direct Download

```bash
# 1. Clone the repository (or download the JAR directly)
git clone https://github.com/rkalendar/TotalRepeats.git
cd TotalRepeats

# 2. Confirm Java 26+ is available
java -version

# 3. Run — no build step required
java -jar dist/TotalRepeats.jar genome.fasta -out=/path/to/results/
```

### Option 2: Using Conda

If Java 26 is not installed system-wide:

```bash
# Create a dedicated environment
conda config --add channels conda-forge
conda config --set channel_priority strict
conda create -n java26 openjdk=26
conda activate java26

# Verify
java -version
```

### Running the test suite

The repository carries a self-contained test suite covering the sequence reader, the
k-mer maps, the virtual-concatenation coordinate arithmetic, mask-block extraction,
the pangenome statistics, and command-line handling. It needs nothing but a JDK —
there is no JUnit or other external dependency to install:

```bash
./run-tests.sh          # Linux/macOS
run-tests.bat           # Windows
```

The script compiles `src/` together with `tests/` and runs `TestRunner`, which prints
each check and exits non-zero if any fails, so it can gate a build or a CI job:

```
PASSED  1739 checks in 70 s
```

| Suite | Checks | Covers |
|---|---|---|
| `DnaTest` | 27 | complement / reverse-complement, IUPAC codes, normalisation, shared-table stability |
| `InputFileTest` | 11 | compressed files: told by their content, one gzip member or many, cut and damaged files |
| `FastaReaderTest` | 39 | record parsing, IUPAC normalisation, soft-mask-preserving raw mode, text before the first header, header-less sequences (and prose that is not one), long lines, names in other encodings, files that arrive in pieces ending anywhere, unmodifiable accessors |
| `SeqStoreTest` | 42 | segment boundaries, global-to-local coordinates, substrings spanning segments, stretches read without a copy |
| `LongIntHashMapTest` | 36 | insertion, tombstones, growth, `retainAtLeast`, `mergeInto` |
| `LongCountSetTest` | 33 | saturating counts, the bit-49 packing and its k ≤ 21 bound, pruning |
| `RepeatedKmersTest` | 21 | the windows with repeated k-mers, as the masker marks them, against a plain count of both strands, in one pass and in several; the k-mers that two groups of sequences have in common; thousands of short and empty sequences; very frequent k-mers, and thousands whose hash begins alike; the STR scan against the words counted window by window |
| `MaskResultTest` | 23 | block extraction, length filtering, STR exclusion, the stretches of `-extunique` and the N in them, letter-range boundaries |
| `RecordBlocksTest` | 7 | the blocks of each record of a combined run against a search through all blocks: empty records, blocks at the ends of records, positions beyond 2.1 Gb |
| `MaskWriterTest` | 3 | the mask files of the combined runs against a plain definition of the format, at lengths around a line and around the pieces in which they are written; the masks of short and long sequences with blocks that overlap |
| `MaskingSequenceTest` | 18 | exact block ends, also at the end of a sequence, the effect of `gap=`, agreement with a plain count of both strands for k = 9–21, blocks over the borders of the stretches in which they are built, and STRs that are found while the k-mers are counted |
| `MaskingPairwiseAlignmentSequenceTest` | 22 | the `-amask` masker: exact block ends, inverted and diverged copies in full, extension to both sides, `gap=`, STR exclusion, gap counts, comparison between sequences |
| `KmerIndexTest` | 84 | the k-mer index of `-contain` against plain set intersections, in both orientations, also with unevenly spread k-mers; distinct k-mers without sorting; blocks that leave the index again and again until none is left, the parts of a block, counts above 16 bits, counting in stretches and from any block on; the same lists when the memory is small; all that the index knows of every k-mer of texts with repeats in both orientations, unknown bases and capitals |
| `SharedRunsTest` | 32 | the part of a copy that `-contain` finds in the order of the seed: exact, diverged, with insertions and deletions, partial, unrelated; agreement with the plain definition, also when the search stops early, on both strands of a part of a text, and on tandem arrays in long seeds; the parts of a block exclude nothing that is covered; speed on tandem arrays and with a long seed; short and long containers; long rows of shared k-mers on both strands |
| `SequencesClusteringTest` | 54 | the shared-k-mer screen of the chance floor, the candidate scan with early rejection and `-contain` through its index, each against its plain definition; `-contain` and the default on diverged copies in both orientations, on all threads and on one; the order of the blocks; more blocks than are counted at a time; the table of the families; clustering a part again after blocks were cut, against all of them anew; the vote on the names of the families |
| `PangenomeAnalysisTest` | 116 | the same report from both ways to compare genomes, trees thousands of levels deep, core / accessory / unique and tier classification, exact rarefaction checked against brute-force enumeration of genome subsets, Heaps' law on open and closed pangenomes, Jaccard / Bray–Curtis, UPGMA on a hand-solved matrix, presence patterns, copy-number statistics, record-to-file grouping, genomic fluidity and Chao2, bootstrap support against an exact probability and on tied trees, the fast distance, tree and number-formatting code against plain implementations |
| `PngWriterTest` | 35 | figures read back pixel by pixel at every colour depth, the compressed data and its checksum, colours announced or not, recorded resolution, the first use of a font by several threads; blank rows that are not drawn; wide figures drawn in tiles, each as it is in the whole figure |
| `BlankRowsTest` | 5 | the compressed blank rows of a figure, read back by the JDK for every length of a row, their checksum and size, between other compressed data |
| `FileQueueTest` | 8 | the files written while the run goes on: all of them, a failure reported as it was, the figures complete |
| `FamilyAlignerTest` | 35 | optimal scores checked against brute-force Smith–Waterman, the choice among equal alignments, long gaps, the anchored route, rejection of unrelated sequence, stacking, consensus, coordinates on both strands; the parts of an anchored alignment calculated in full; a seed aligned to itself, told without a calculation and calculated; long pairs |
| `ScoreScanTest` | 15 | the search for the best alignment by antidiagonals against the full calculation: score, ends and way, the first of equal ones; the upper bound of a score; no start of an alignment is passed over; long unrelated sequences and long gaps |
| `TandemUnitTest` | 44 | the unit of exact and diverged arrays, higher-order repeats, both strands; random sequences, elements with two terminal repeats and dispersed copies are no arrays |
| `FamilyTableTest` | 9 | the family table against sums made by hand, library names, shares without gaps, the decimal point in every locale |
| `BrowserTracksTest` | 2 | GFF3 and BED lines of known blocks: coordinates, strands, order, names, escapes |
| `RepeatDensityTest` | 23 | the windows of `-density` against a count letter by letter: overlapping blocks, gaps, short and long records, several files, the files of the STRs and the largest families, the summary |
| `MicrosatellitesTest` | 64 | the search of `-microsat` against a plain search for perfect repeats and a full alignment, units of 1–6 bp with errors of every kind, limits, competing motifs, motif classes, long sequences at the borders of the pieces that the threads search, the repeat block beside a locus, tables of several files |
| `MicrosatelliteAllelesTest` | 63 | the microsatellites of `-microsat` in several genomes: alleles of any length for units of 1–6 bp on both strands, changes within a locus and in a neighbour, gaps, other sequence at the same place, long insertions beside it, the ends of records, loci that not every genome has in its list, random changes in genomes that differ |
| `RepeatInsertionsTest` | 52 | the repeats of `-insertions`: exact ends and duplicated sites on both strands, places at gaps and at the ends of records, other elements at the same place, elements that moved, random insertions in genomes that differ, and the single-copy anchors and their chains |
| `RepeatDivergenceTest` | 39 | divergence of copies: Kimura's formula, families calculated by hand, copies of known age on both strands, samples, the order of the families, arrays of very different length, the figure |
| `FamilySearchTest` | 69 | the search of `-sensitive`: old copies on both strands, scores and ends against brute force, no matches by chance, how blocks are added and extended, the elements of a library and the families they make; many records searched together; many consensuses searched at once or in parts; the index of seeds, and the seeds worth an extension, side by side and one by one |
| `GappedExtensionsTest` | 28 | many alignments with gaps calculated at a time: the same scores and ends as one by one, for unrelated, close, old and simple sequences, at the ends of text and consensuses; seeds in an alignment that the search has forgotten by then |
| `UngappedExtensionsTest` | 5 | many seeds extended without gaps at a time: the same scores and ends as pair by pair, and which of them go on |
| `BlockSplitterTest` | 35 | the cutting of `-split`: the place of the cut on both strands, in diverged copies and beside runs of N, whole elements left alone, pieces of one family joined again, as are those of an old copy |
| `FamilyBordersTest` | 35 | borders that `-split` finds in the members of a family: ends and beginnings at one place, copies that go over it, duplicates, both strands, blocks that end before their element, small families |
| `CliTest` | 605 | names in other alphabets in every mode, lenient integer parsing, token-based option parsing, `-pangroup=`, the directory output filter, per-record outputs of a multi-FASTA (including too-short and empty records), `-seqshow` sequences, `-extract` file naming, `-msa` outputs, the family table, GFF3, BED and the windows of `-density` against the annotation table, the same microsatellites in every mode, their alleles in every comparative mode, the `-landscape` tables against the family table, `-sensitive` against the mask and the coverage in every mode, also with a library, the masks and percentages of `-homology` against `-joint`, `-homology=between`, `-insertions` in every comparative mode, `-joint` on one file against the run of its folder, compressed input in every mode, the same files in every system language, file names, masking times and the coverage of all files in combined runs, `-amask`, `-readmask` and `-readgff` against the original run, best library match, exit status |

A second script, `tools/golden-check.sh`, runs every file-writing mode over deterministic generated genomes and reduces the outputs to a checksum list, so that a refactor can be proven to change no output.

---

## Quick Start

```bash
# Show usage / help (also printed when no input file is given)
java -jar TotalRepeats.jar --help

# Save the usage guide to a file instead
java -jar TotalRepeats.jar --help > help.txt

# Analyse a single genome
java -jar TotalRepeats.jar genome.fasta

# Analyse all genomes in a directory
java -jar TotalRepeats.jar /path/to/genomes/ -out=/path/to/report/

# Large genome with memory allocation
java -Xms32g -Xmx64g -jar TotalRepeats.jar large_genome.fasta

# Annotate repeats with an external library
java -Xms16g -Xmx32g -jar TotalRepeats.jar genome.fasta -lib=/path/to/library.ref

# Compare multiple genomes side by side, with the pangenome report
java -Xms16g -Xmx32g -jar TotalRepeats.jar /path/to/genomes/ -collate
```

---

## Usage

### Basic Syntax

```bash
java [JVM flags] -jar TotalRepeats.jar <input_file_or_directory> [options]
```

- **Input** can be a single FASTA file or a directory containing multiple genomes. It must be the **first** argument. The comparative modes (`-collate`, `-joint`, `-combinemask`, `-homology`) act on a **directory**; only `-joint` also takes a single file of many sequences (see [One file of many sequences](#-joint-with-one-file-of-many-sequences)). Given a single file, the others print a warning and a normal analysis of that file is performed. When the input is a directory, files that TotalRepeats itself produced are skipped rather than re-analysed, so a folder can be re-run safely after an earlier run wrote its results there. The test is mode-aware: `.msk` files are still read by `-readmask`, `-extunique` and `-combinemask`, and `.gff` files by `-readgff`; images and pangenome reports are never treated as input. The number skipped is reported at the start of the run.
- **Options** follow the input path and may be given in any order. Each argument is parsed as a single token and matched exactly: names are case-insensitive and a leading dash is optional (`joint`, `-joint`, and `--joint` are equivalent). An unrecognised option is reported on stderr and skipped. A path that happens to contain an option name (a folder called `joint_genomes`, say) is never mistaken for an option.
- **Output folder** is set with `-out=<path>` (default: the input file's folder). There is no positional output argument.
- No additional dependencies are required.
- **Need help?** Run with `-help`, `--help`, `-h`, `--h`, `-?`, `--?`, `/?`, `/h`, `/help`, `help`, `?`, `-usage`, `--usage`, or `/usage` (case-insensitive), or with no arguments at all, to print the full usage guide and exit. The usage guide is also shown if the supplied input file or folder does not exist.

### Memory Configuration

When working with large genomes, allocate additional heap memory using JVM flags:

| Largest single sequence (bases) | Recommended RAM | JVM flags |
|---|---|---|
| < 100 Mb | JVM default heap | None |
| 100–500 Mb | 16 GB | `-Xms8g -Xmx16g` |
| 500 Mb – 2 Gb | 32 GB | `-Xms16g -Xmx32g` |
| > 2 Gb | 80 GB or more (heap plus OS and JVM overhead) | `-Xms32g -Xmx64g` |

**What the flags mean:**

- **`-Xms`** (initial heap) — Memory pre-allocated at startup. Avoids costly resizing during execution.
- **`-Xmx`** (maximum heap) — Upper memory limit. Prevents `OutOfMemoryError` for large genomes.

> **Tip:** Set `-Xms` to roughly half of `-Xmx`, as in the table above, so the heap is pre-sized close to the working set and costly resizing during the run is avoided.

> **Less is enough.** The table is generous. A complete run on human chromosome 3 (198 Mb) holds at most 1.0 GB and was measured with `-Xmx3500m`; `-joint` on human chromosomes 13–22 (798 Mb) completes with `-Xmx2300m`. A small heap makes the detection slower, not different.

> **Comparative runs (`-collate`, `-joint`, `-combinemask`):** size the heap to the *combined* length of all input files, not the largest single file. The combined length is not subject to the ~2.1 GB single-sequence cap, because the inputs are concatenated virtually and addressed with 64-bit coordinates; available heap is then the main constraint, while each individual sequence remains capped.

### Common Options

| Option | Description | Default |
|---|---|---|
| `kmer=N` | K-mer size for repeat detection (range: 9–21) | `19` |
| `sln=N` | Minimum repeat block length (bp) | `80` |
| `image=WxH` | Output image dimensions (pixels) | Auto |
| `imgx=N` | Image width scaling factor (range: 1–30; 1 = maximum compression, 20–30 = stretched) | `10` |
| `flanks=N` (alias `flangs=N`) | Extend each repeat sequence written with `-seqshow` by N bp on both sides (range: 0–1000; values outside it are clamped) | `0` |
| `gap=N` | Maximum gap (bp) when merging adjacent repeated k-mers into one block | `2 × kmer` |
| `-seqshow` | Include repeat sequences in the annotation table | Off |
| `-msa` (or `-msa=N`) | Align the copies of every family to its seed; write one aligned FASTA per family and the family consensus sequences. `-msa` uses up to 500 longest copies, `-msa=N` the N longest, `-msa=0` all (see [`-msa`](#-msa--family-alignments-and-consensus-sequences)) | Off |
| `-sensitive` | After clustering, look for old, diverged copies with the consensuses of the families and the elements of `-lib=` (see [`-sensitive`](#-sensitive--finding-old-copies)) | Off |
| `-split` | Cut blocks that hold different elements side by side, so that each comes into its own family (see [`-split`](#-split--separating-composite-blocks)) | Off |
| `-landscape`, `-landscape=N` | Measure how far the copies of every family have diverged from its consensus, the measure of their age, and draw it (see [`-landscape`](#-landscape--age-of-the-repeats)); N copies per family, 0 = all | Off (1000) |
| `-gff3` | Also write the repeat blocks as GFF3 for genome browsers (see [`-gff3` and `-bed`](#-gff3-and--bed--files-for-genome-browsers)) | Off |
| `-bed` | The same as BED | Off |
| `-density` | Also write the share of repeats in windows of 100 kb along the sequences, as bedGraph for genome browsers (see [`-density`](#-density--share-of-repeats-along-the-sequences)) | Off |
| `-density=<bp>` | The same in windows of another length, at least 100 bp: `-density=50000`, `50k` or `1m` | `100k` |
| `-density=100k/10` | The same, and [files for the STRs and for each of the 10 largest families](#-density--share-of-repeats-along-the-sequences); at most 100 families | Off |
| `-microsat` | Also write a table of the microsatellites with units of 1–6 bp (see [`-microsat`](#-microsat--table-of-microsatellites)); in a comparison of genomes also [the units of each in every genome](#microsatellites-in-several-genomes) | Off |
| `-microsat=10/6/5/5/5/5` | The same with other limits: the fewest units in a row without an error, for units of 1 to 6 bp | `10/6/5/5/5/5` |
| `-nossr` | Disable short tandem repeat (STR/SSR) detection | On (detection enabled) |
| `-maskonly` | Generate only the masked FASTA (skip clustering/annotation). Also with `-collate` and `-joint`; with `-joint` the files are masked by their shared k-mer table | Off |
| `-normal` | Use single-threaded clustering (multithreaded is the default) | Off |
| `-vector` | The default measure: the k-mers that blocks share and their order. Groups size-disparate homologous blocks (a short element within a longer one), diverged copies and reverse-complement copies. Builds a k-mer index costing ~4 bytes per distinct k-mer per block; above 2.1 billion k-mers the 4-mer composition is compared instead. See [Clustering measures](#clustering-measures) | Default measure |
| `-contain` | The same measure and the same families, but by k-mers whatever their number, which is slow above 2.1 billion. No effect in `-homology`. See [Clustering measures](#clustering-measures) | Not selected |
| `-help` | Show the usage guide and exit (aliases: `--help`, `-h`, `-?`, `/?`, `/h`, `/help`, and others — see [Basic Syntax](#basic-syntax)) | — |
| `-version` | Print the release identifier (e.g. `TotalRepeats 4.13.0`) and exit (aliases: `--version`, `-v`). The same identifier is printed at the start of every run and written into the header of every annotation table | — |

`-vector` and `-contain` are mutually exclusive; if both are supplied, `-contain` takes precedence. The leading dash is optional and names are case-insensitive: `-kmer=19`, `kmer=19` and `--KMER=19` are equivalent.

### Advanced Options

| Option | Description |
|---|---|
| `-collate` 📁 | Comparative analysis — each file is masked on its own, then all files are clustered jointly. Produces per-file reports, a combined report, and a pangenome report (see [Comparing the comparative modes](#comparing-the-comparative-modes)) |
| `-joint` 📁 | Comparative analysis where all files share one k-mer table — a repeat whose copies lie in different files is detected — then clustered jointly. Produces per-file reports, a combined report and a pangenome report. With a single file, the same for its sequences (see [One file of many sequences](#-joint-with-one-file-of-many-sequences)) |
| `-combinemask` 📁 | Comparative analysis starting from previously soft-masked (`.msk`) files — synchronized clustering across files for masking-mode comparison and pangenome studies. Produces per-file reports, a combined report, and a pangenome report; no per-file masked FASTA |
| `-homology` 📁 | Mask all homologous regions within and between the files to reveal the sequence unique to each |
| `-homology=between` 📁 | Mask only what other files have too; the repeats of one genome stay unmasked (see [`-homology`](#-homology--homology-masking)) |
| `-insertions` 📁 | With `-joint`, `-collate` or `-combinemask`: list the repeats that one genome has and another lacks at the same place (see [`-insertions`](#-insertions--repeats-that-another-genome-lacks)) |
| `-pangroup=<file\|record>` | What one *genome* is for `-insertions`, for the alleles of `-microsat` and in the pangenome report of the three comparative modes: all records of an input file together (`file`, the default — a multi-chromosome assembly stays one genome) or every FASTA record on its own (`record`). See [Pangenome report](#pangenome-report) |
| `-amask` | Mask by seed-and-extend pairwise comparison of repeated k-mer occurrences instead of k-mer coverage: diverged copies are masked in full, not only where they share k-mers (slower). Also with `-collate`, `-joint` and `-homology`. With `-contain` the copies masked in full are also gathered best (see [Benchmark](#benchmark-sensitivity-and-speed-on-simulated-genomes)). Compares at most 2.1 Gb at once |
| `-readmask` | Import an existing soft-masked FASTA (one or more records) for clustering, annotation, and visualization without re-masking |
| `-readgff` | Import an annotation table written by TotalRepeats and redraw the figures |
| `-extract` | Split a multi-entry FASTA into individual files (one per sequence) |
| `-extunique` | Extract the unmasked (UPPERCASE) blocks of a masked sequence — the unique, non-repetitive regions left by a previous run (see [`-extunique`](#-extunique--extract-unique-regions-from-a-mask)) |
| `-maskscomp` | Compare masked outputs from different tools or pipelines |
| `-out=<path>` | Path to output folder (default: the input file's folder) |
| `-lib=<path>` (alias `-ref=<path>`) | Annotate repeat families with an external library (Repbase, Dfam, or custom FASTA); with `-sensitive`, also find its elements |

> 📁 **These modes require a directory as input**, except `-joint`. If the first argument is a single file, the flag is ignored with a warning and an ordinary single-file analysis is run, in which every FASTA record is searched on its own. With `-joint` the records of one file are searched together (see [One file of many sequences](#-joint-with-one-file-of-many-sequences)). For the other modes, split the file first with `-extract` and point TotalRepeats at the resulting folder.

---

## Detailed Option Reference

### `kmer=` — K-mer Size

Sets the k-mer length for repeat masking (range: 9–21). Shorter k-mers detect shorter repeats but increase runtime and noise; longer k-mers are more specific but miss short elements.

| K-mer Range | Best For | Examples |
|---|---|---|
| 9–12 | Very short repeats | CRISPR spacers |
| 13–17 | Small chromosomes, organellar genomes | Mitochondria, plastids, bacteria |
| 18–21 | Eukaryotic chromosomes (recommended) | Human, plant, fungal genomes |

```bash
java -Xms16g -Xmx32g -jar TotalRepeats.jar genome.fasta kmer=21
```

### `sln=` — Minimum Repeat Block Length

Sets the minimum length (bp) for a repeat region to be included in the output. Shorter values capture small elements (e.g., Alu ~300 bp, tRNA-SINEs ~100 bp) at the cost of more fragmented results.

| Value | Effect |
|---|---|
| 20–59 | Captures very short repeats (CRISPR spacers, miniature inverted-repeat transposable elements (MITEs)) |
| 60–80 | Good balance for most analyses (default) |
| 100+ | Filters out short elements; focuses on longer repeats |

```bash
java -Xms16g -Xmx32g -jar TotalRepeats.jar genome.fasta sln=100
```

### Multithreaded Clustering

Clustering is **multithreaded by default** — no flag is required. The heavy parts of the clustering step — building and searching the k-mer index and comparing the blocks — and the matching of families against a library are distributed across the available CPU cores, shortening wall-clock time on genomes with many repeat families (measured timings: see [Benchmark](#benchmark-sensitivity-and-speed-on-simulated-genomes)). This applies to both [clustering measures](#clustering-measures). Repeat detection uses the same threads: it deals the k-mers of the sequence into thousands of parts by their hash and counts every part on its own, so that each fits in the processor cache. When the k-mers would need more than a third of the heap, they are counted in several passes; the result is the same.

The multithreaded clustering is **deterministic**: for a given input and parameter set, repeated runs produce identical cluster assignments and `ClusterID`s, and the result does not depend on the number of worker threads. Determinism follows from the design — the parallel stages write only to private slots and the assignments are made in block order — and was verified by comparing outputs across runs with differing worker-thread counts. The thread count affects runtime only.

```bash
# Multithreaded by default — no flag needed
java -Xms16g -Xmx32g -jar TotalRepeats.jar genome.fasta
```

**`-normal` — single-threaded clustering.** Pass `-normal` to run the clustering on a single thread instead of in parallel. This is slower on large genomes, but is useful for debugging or when you want the single-threaded code path.

```bash
java -Xms16g -Xmx32g -jar TotalRepeats.jar genome.fasta -normal
```

**Capping threads without `-normal`.** To keep multithreading but limit how many worker threads it uses — for example on a shared cluster node, or to leave cores free for other jobs — set the standard JVM property *before* `-jar`. This bounds Java's common Fork/Join pool, which the repeat detection and the parallel clustering use:

```bash
# Keep multithreading, but limit it to 8 worker threads
java -Djava.util.concurrent.ForkJoinPool.common.parallelism=8 -Xms16g -Xmx32g -jar \
    TotalRepeats.jar genome.fasta
```

Setting that value to `1` runs the parallel code path on a single thread; `-normal` instead selects a separate single-threaded code path. Both end up using one thread, so either works when you need to disable parallelism.

### `-msa` — Family Alignments and Consensus Sequences

```bash
java -jar TotalRepeats.jar genome.fasta -msa          # up to 500 longest copies per family
java -jar TotalRepeats.jar genome.fasta -msa=50       # the 50 longest
java -jar TotalRepeats.jar genome.fasta -msa=0        # every copy
```

Repeat identification and clustering are alignment-free; multiple sequence alignment is a special case, applied to the families already found so that their copies can be collected and analysed. It is an optional step after clustering and changes neither the clustering nor any other output. Each copy of a family is aligned locally to the family **seed** (its longest copy), and the pairwise alignments are stacked on the coordinates of the seed (a star alignment).

| Output | Contents |
|---|---|
| `<input>_N_msa/family_<ClusterID>.fasta` | The aligned copies of one family in rows of equal length, the seed first |
| `<input>_N.consensus.fasta` | One consensus record per family, with the number of copies in the family, used, and aligned |

`N` is the record number, as in the annotation table. The comparative modes `-collate`, `-joint` and `-combinemask` write one joint set, `<report>_msa/` and `<report>.consensus.fasta`, in which copies from all genomes are aligned together.

- **Names.** A row is named `Seqid:Start-Stop(strand)`: the *aligned part* of the copy, 1-based, in the coordinates of its own record (in the combined report too).
- **Scoring.** Match +2, mismatch −3, a gap of *n* bases −(5 + 2*n*) — the scheme used under [Clustering measures](#clustering-measures) to validate the families. An alignment is kept when at most 10⁻³ alignments as good are expected by chance (Karlin–Altman statistics solved for the base composition of the pair).
- **Copies left out.** A copy without a significant alignment on either strand does not enter the file; `aligned=` below `used=` in the consensus header shows how many. If a copy aligns only on the strand opposite to the one in the annotation table, it is aligned that way and marked `opposite_strand_in_table`.
- **Only the best local match** of a copy to the seed is used. Parts of a copy outside it are not shown.
- **Insertions.** Bases a copy has in excess of the seed open a column. Such bases are aligned to the seed's position, not to one another.
- **Consensus.** Majority base among the copies spanning a column; a column with gaps in more than half of them is dropped. Upper case marks a base carried by more than half of the spanning copies (at least two); lower case marks weaker columns, including parts of the seed no other copy covers.
- **Long blocks.** Up to 25 million cells (seed × copy) the pairwise alignment is the exact Smith–Waterman optimum; above that it is built by chaining exact 15-mer matches and aligning between them, so it is no longer guaranteed optimal. For very long seeds the number of copies is reduced to keep seed length × copies within 5 × 10⁸.

STR and UCRP blocks are not families and are not aligned. The option has no effect with `-maskonly`, `-homology` and the utility modes, which do not cluster. The consensus file can be passed to another run as a library (`-lib=`).

### `-sensitive` — Finding Old Copies

```bash
java -jar TotalRepeats.jar genome.fasta -sensitive
```

The masker finds repeats by equal k-mers, and two old copies differ from each other twice as much as each of them from their common ancestor. The option adds a step after clustering: the sequence is searched with the consensuses of all families, on both strands, and the copies found are added to the families, to the mask and to all reports. With `-joint`, `-collate` and `-combinemask` the consensuses are looked for in all files at once.

- A new block is not shorter than `-sln`; a piece next to a block of the same family extends it, so the fragments of one copy grow together. Blocks of other families and STRs do not change; a UCRP block that is more than half covered joins the family.
- A match is accepted when chance would give less than 0.001 as good ones in the whole sequence; the score of sequence of simple composition is reduced.
- Without a library no new families are made: one of which the masker saw no piece at all stays unseen (see [below](#-sensitive-with-a-library)). An old element may be divided among several families.
- With `-readmask` and `-combinemask` the copies found are in the tables and figures; the masks given as input are not rewritten.

| Sequence | Coverage without the option | With `-sensitive` | Search time | Found by chance |
|---|---:|---:|---:|---:|
| *Nomada* OX637925.1 (15 Mb) | 60.70 % | 65.02 % | 5 s | 757 bp |
| *Arabidopsis* chromosome 3 (23 Mb) | 12.82 % | 18.25 % | 9 s | 0 |
| Human chromosome 22 (51 Mb) | 33.22 % | 40.62 % | 22 s | 0 |

The times are those of release 4.11.2 on a 4-core desktop computer (Intel Core i5-4570, 3.2 GHz, a 2013 CPU; JDK 26; `-Xmx6g`; median of three runs). Found by chance is what the same consensuses found, in one pass, in the sequence read backwards, which holds no real copies. What is found includes related genes, not only mobile elements.

**Compared with RepeatMasker.** On human chromosome 22, RepeatMasker (the UCSC annotation of GRCh38) also calls 91 % of the added bases repeats; of all bases a default run leaves out, 39 % are. Most of the other 9 % belong to families that RepeatMasker does not have. The share of the annotated bases of mobile elements that is found, by the divergence of the copy from its consensus:

| Divergence | 0–5 % | 5–10 % | 10–15 % | 15–20 % | 20–25 % | 25–30 % | over 30 % |
|---|---:|---:|---:|---:|---:|---:|---:|
| Without the option | 92 % | 87 % | 76 % | 46 % | 16 % | 8 % | 8 % |
| With `-sensitive` | 93 % | 90 % | 87 % | 77 % | 48 % | 21 % | 11 % |

- LINEs (24 → 47 %), LTR elements (26 → 55 %) and DNA transposons (15 → 40 %) gain most; SINEs go from 72 to 76 %.
- The oldest elements stay almost unseen: 7 % of L2 and 17 % of MIR are found.
- A family can be composite when its long blocks hold two different elements. In the families of known mobile elements, 20 % of the added bases belong to another element than most of the family. This does not change the mask or the coverage, but it distorts the composition and the age of such families. [`-split`](#-split--separating-composite-blocks) helps: with it, 5 % do.
- On *Arabidopsis* chromosome 3, 85 % of the added bases lie in the repeat mask of Ensembl, against 26 % of all bases a default run leaves out.

#### `-sensitive` with a library

```bash
java -jar TotalRepeats.jar genome.fasta -sensitive -lib=/path/to/library.ref
```

With `-lib=` the elements of the library are looked for along with the consensuses, by the same rules. An element that covers at least half of the consensus of a family, and is most like that one, adds its copies to it and names it. Any other element makes a family of its own when a copy is found; one copy is enough, so a library of genes also marks and masks genes that are not repeated.

| Sequence | Without options | `-sensitive` | `-sensitive -lib=` | Families found only with the library |
|---|---:|---:|---:|---:|
| Human chromosome 22 | 33.22 % | 40.62 % | 46.51 % | 429 |
| Human chromosome 20, with `-split` | 24.22 % | 32.63 % | 41.40 % | 420 |
| *Arabidopsis* chromosome 3 | 12.82 % | 18.25 % | 21.81 % | 106 |

The library is Repbase 20.12 (`humrep.ref`, 1045 entries; `athrep.ref`, 525). The search takes longer: on the same computer about 25 s instead of 22 s on chromosome 22, and 15 s instead of 9 s on *Arabidopsis*. In 10 Mb of chromosome 22 read backwards no element of the library was found.

The share of the annotated bases of mobile elements found on chromosome 22, as in the table above:

| Divergence | 0–5 % | 5–10 % | 10–15 % | 15–20 % | 20–25 % | 25–30 % | over 30 % |
|---|---:|---:|---:|---:|---:|---:|---:|
| `-sensitive -lib=` | 95 % | 92 % | 91 % | 88 % | 75 % | 51 % | 25 % |

- Of the added bases, 95 % are repeats for RepeatMasker too on chromosome 22, and 97 % on chromosome 20. RepeatMasker also works with a library, so this shows that the elements are found, not that the library is complete.
- LINEs are found to 63 %, LTR elements to 85 %, DNA transposons to 71 %; L2 to 23 % and MIR to 34 %. RepeatMasker remains more complete for the oldest elements.
- With `-split`, 93–98 % of the bases named after a LINE, SINE, LTR element or DNA transposon on chromosome 20 have the same class in RepeatMasker (94–95 % on chromosome 22).
- On *Arabidopsis* the library raises the share of the Ensembl mask that is found from 47 to 57 %; 90 % of the added bases lie in it.

### `-split` — Separating Composite Blocks

```bash
java -jar TotalRepeats.jar genome.fasta -split
```

A family gathers around its longest block. When an Alu and an L1 stand side by side in that block, copies of both come into one family. The option cuts such blocks where one element ends and the other begins, and each piece comes into its own family.

- Most borders show in the k-mers: one element has thousands of copies, the other a few. A block is cut where the abundance of the k-mers in the 100 bases to the left and to the right differs at least 16 times.
- The exact place comes from other copies of the more abundant element: the cut is made where most of them stop to be like the block.
- In an old copy the abundance can also change without a border, where mutations lie close together. The other copies go on there, so the pieces are joined again after the clustering, in the larger of their families.
- Elements with a similar number of copies, such as an L1 and an LTR element, show no such change. They are looked for after the clustering: up to 100 members of each family are laid on its longest block. Where members end or begin and hardly any goes over, the block is cut, and so are the members that go over. Then the pieces and the families whose longest block was cut are clustered again; the other families keep their members. This is done twice.
- Long, nearly identical copies of a whole place (from 400 bases, about 90 % identity) hold its borders too and are not counted as evidence, but they are cut with it.
- Neighbouring pieces of a block that come into the same family are joined again. A family that is left with a single block is counted among the unclustered ones (UCRP), unless the library names it. No piece is shorter than 100 bases or than `-sln`.
- The mask and the coverage stay the same; the blocks and families change in all reports. The option works in all modes that cluster, also with `-sensitive` and `-landscape`.
- A long duplication with mobile elements in it is divided into parts. When the duplications themselves matter, run without this option.

Compared with the annotation of RepeatMasker; the settings were chosen on chromosomes 21 and 22, and chromosomes 19 and 20 are an independent check:

| | Chromosome 22 | Chromosome 20 |
|---|---:|---:|
| Blocks in families | 27,182 → 30,626 | 37,338 → 40,004 |
| Families | 1882 → 2505 | 1958 → 2299 |
| Mobile elements in mixed families, share of the bases | 14.7 → 3.6 % | 29.9 → 2.4 % |
| Share of the Alu bases in the largest Alu family | 50 → 87 % | 42 → 84 % |
| Borders between two mobile elements that are cut | 82 % | 84 % |
| Cuts within one copy, share of all cuts | 13 % | 23 % |

A family is mixed when its main element has less than 80 % of its annotated bases. A run on chromosome 22 takes 13 s instead of 8, and chromosomes 19–22 with `-joint` take 60 s instead of 36. *Arabidopsis* has few such blocks: 142 cuts on chromosome 3.

On chromosomes 19 and 21, 86 and 76 % of the borders are cut, 18 and 15 % of the cuts lie within one copy, and 3.0 and 6.4 % of the bases are in mixed families. The borders of an Alu with another element are cut in 90 % (chromosome 21) to 96 % of the cases. Of the borders between an L1 and an LTR element, 39 % are cut on the four chromosomes together; more than half are still missed.

### `-landscape` — Age of the Repeats

```bash
java -jar TotalRepeats.jar genome.fasta -landscape
```

The copies of an element that was active recently are almost identical; old copies have collected mutations independently of each other. The option measures how far the copies have diverged from the consensus of their family, and shows how much of the genome is young and how much is old.

| File | Contents |
|------|----------|
| `<input>_N.divergence.tsv` | One row per family: its copies, how many were aligned and measured, mean and median divergence (%), transitions and transversions (%), whether the family stands in tandem |
| `<input>_N.landscape.tsv` | Bases and share of the sequence for each 1 % of divergence, dispersed and tandem families apart |
| `<input>_N.landscape.svg` | The figure of that table |

`-collate`, `-joint` and `-combinemask` write one set for all files together, `<report>.divergence.tsv` and so on. No other file changes.

**How it is calculated.** The copies are aligned to the seed and then to the consensus this gives; the distance is that of Kimura's two-parameter model, without insertions and deletions and without a correction for CpG. In a family of two copies the distance between them is divided equally. In large families a sample of 1000 copies, spread evenly over the lengths, stands for all. The age in years is the divergence (as a fraction, not in percent) divided by the substitution rate of the organism per site and year.

**Limitation.** What is measured are the blocks the masker found. Of old repeats it finds only the better preserved parts, so their age is underestimated, and the oldest are not seen at all. On an artificial genome (40 copies of an element of 1500 bp for each age), with the share of the bases found in parentheses:

| True divergence | Default | `-sensitive` | `-amask -sensitive` | `-kmer=12 -sensitive` |
|---:|---:|---:|---:|---:|
| 1 % | 0.99 % (99 %) | 1.03 % (100 %) | 1.03 % (100 %) | 1.03 % (100 %) |
| 3 % | 2.81 % (96 %) | 3.08 % (100 %) | 3.08 % (100 %) | 3.08 % (100 %) |
| 6 % | 4.74 % (76 %) | 5.95 % (99 %) | 6.06 % (100 %) | 6.05 % (100 %) |
| 10 % | 6.11 % (36 %) | 9.40 % (98 %) | 9.55 % (98 %) | 9.51 % (100 %) |
| 15 % | 7.35 % (2 %) | 13.64 % (38 %) | 14.28 % (90 %) | 13.44 % (97 %) |
| 20 % | — | — | 16.80 % (8 %) | 18.53 % (96 %) |
| 25 % | — | — | — | 21.18 % (42 %) |

When repeats older than 3–5 % matter, add `-sensitive`, and for the oldest `-amask` as well; for small sequences a smaller `-kmer` helps. Compare genomes only when they were run with the same options. In families of thousands of copies old blocks are found more easily: on human chromosome 22 the largest dispersed family, Alu with 10,031 blocks, has a mean divergence of 10.9 %.

The copies of a tandem array are kept alike in the course of evolution, so their divergence is not their age; the figure shows them apart. The measurement takes 2 s for *Arabidopsis* chromosome 3 (23 Mb), 6 s for human chromosome 22 (51 Mb) and 20 s for maize chromosome 10 (151 Mb) with release 4.11.5 on a 4-core laptop (Intel Core i7-7700HQ).

### `-gff3` and `-bed` — Files for Genome Browsers

```bash
java -jar TotalRepeats.jar genome.fasta -gff3 -bed
```

The blocks of each annotation table are also written next to it in the formats that IGV, JBrowse, the UCSC Genome Browser and bedtools read: `<input>_N.gff3` and `<input>_N.bed`. With `-collate`, `-joint` and `-combinemask` they are written for each file, `<file>.gff3` and `<file>.bed`, with the family numbers they share. The combined report has none, because it covers several genomes. No other file changes.

- **Order.** The blocks go by increasing position, so the files can be compressed and indexed as they are (`bgzip`, `tabix`).
- **Names.** `STR`, `UCRP`, `family_<ClusterID>` as in the `-msa` files, or the identifier of the `-lib=` library entry. The sequence is named by the first word of its FASTA header; the genome in the browser must use the same name.
- **Strand.** `+` or `-` relative to the family seed. The strand of STR and UCRP blocks is not known, so it is a dot.
- **GFF3.** The type is `tandem_repeat` for STR and `repeat_region` for the rest; the attributes are `Name`, `class` (`STR`, `UCRP`, `CRP`) and `cluster` (ClusterID).
- **BED.** Nine columns, coordinates counted from 0; forward copies are blue, reverse copies red, STR green and UCRP grey.

In an ordinary run the ClusterIDs of different records of one FASTA file are unrelated: `family_3` of the first chromosome and `family_3` of the second are different families. The options have no effect with `-maskonly`, `-homology` and the utility modes, which write no annotation table.

### `-density` — Share of Repeats along the Sequences

```bash
java -jar TotalRepeats.jar genome.fasta -density
```

Shows where repeats are dense, such as around centromeres, and where they are rare. Every sequence is cut into windows of 100 kb that follow each other, and the share of repeats in each is written into one file per input file, `<input>.density.bedgraph`, however many records the file has. IGV, JBrowse and the UCSC Genome Browser show it as a graph along the chromosomes. The option works in every mode that writes annotation tables and changes no other file.

Three windows of *Arabidopsis* chromosome 4, beside the centromere (sequence, start counted from 0, end, percent):

```text
NC_003075.7  3100000  3200000  57.59
NC_003075.7  3200000  3300000  86.29
NC_003075.7  3300000  3400000  50.89
```

- **What is counted.** The bases in the blocks of the annotation table, STRs included: the lower-case letters of the mask. Blocks that overlap count once. The mean printed at the end is therefore about the sum of the two coverages of the report, by repeats and by STRs.
- **Gaps.** The value is the percentage of the known bases (A, C, G, T) of the window. A window without any is left out, so that a gap does not look like a place without repeats.
- **Other windows.** `-density=10k` suits bacteria and single loci, `-density=1m` whole chromosomes of large genomes. The last window ends with the sequence and may be shorter; a contig shorter than a window has one line.
- **A genome of many sequences.** Add [`-joint`](#-joint-with-one-file-of-many-sequences), so that repeats with one copy per chromosome count, too.
- **Names.** The sequence is named by the first word of its FASTA header; the genome in the browser must use the same name.
- **bigWig.** The file has no `track` line, so `bedGraphToBigWig` takes it after sorting: `sort -k1,1 -k2,2n`.
- **Single families.** `-density=100k/10` also gives one file for the STRs, `<input>.density.STR.bedgraph`, and one for each of the 10 families with most bases, `<input>.density.family_<ClusterID>.bedgraph`. All of them have the same windows. The [family table](#repeat-family-table) tells what a family is: its length, its number of copies and its tandem unit.
- **Families of several sequences.** With `-joint`, `-collate` and `-combinemask` a family has the same ClusterID everywhere, so there is one file per family and input file, for the families that are the largest in all genomes together. In an ordinary run every record numbers its families anew and has files of its own, `<input>_N.density.family_<ClusterID>.bedgraph`. For a genome of many sequences use `-joint`. Family files of an earlier run are replaced.
- **Summary.** The number of windows, the mean, the median and the window with the highest share are printed for each file.

In *Arabidopsis* chromosome 4 the mean is 15.6 %, the median 8.0 % and the highest share 86.3 %, at 3.2–3.3 Mb. For human chromosome 1 and all chromosomes of *Arabidopsis*, 4,696 windows in all, the values are those counted from the lower-case letters of the masks.

With `-joint -density=100k/10` single families of the whole genome can be told apart. `family_4`, a satellite with a unit of 178 bp, has 57.2 % of the window at 2.9–3.0 Mb of chromosome 4 and 52.3 % of that at 11.8–11.9 Mb of chromosome 5, both at the centromere, and no more than 1 % of 1,151 of the 1,193 windows. The values of the STRs and of the 10 largest families were compared with the blocks of the BED files for chromosome 10 of two rice cultivars: 5,335 windows, no difference.

A run on human chromosome 1 takes less than half a second longer with the option (4-core laptop, Intel Core i7-7700HQ).

### `-microsat` — Table of Microsatellites

```bash
java -jar TotalRepeats.jar genome.fasta -microsat
```

All microsatellites, tandem repeats with a unit of 1–6 bp, are written into one table per input file, `<input>.microsat.tsv`, however many records the file has. The option works in every mode that writes annotation tables and changes no other file. The STR blocks of the annotation table are something else: stretches of low complexity of 50 bp or more, with or without a clear unit. Most microsatellites are shorter.

| Column | Description |
|---|---|
| **Seqid**, **Start**, **Stop**, **Length** | The place; coordinates are 1-based and inclusive |
| **Unit** | Length of the unit, 1–6 bp |
| **Motif** | The unit as it begins at **Start** |
| **Class** | The same motif whatever its first base and strand: `AC` stands for `AC`, `CA`, `GT` and `TG` |
| **Units** | Length divided by the unit |
| **PerfectUnits** | Whole units in the longest stretch without an error |
| **Purity** | Share of the bases that fit the motif, % |
| **ClusterID**, **Repeat** | The repeat block that holds the microsatellite or lies within 100 bp of it, as in the annotation table; empty if there is none |

Three rows of human chromosome 1:

```
Seqid  Start    Stop     Length  Unit  Motif  Class  Units  PerfectUnits  Purity  ClusterID  Repeat
chr1   54713    54774    62      4     TTTC   AAAG   15.5   15            100.0
chr1   759447   759498   52      2     AC     AC     26.0   21            98.1    322        CRP
chr1   4943723  4943791  69      4     GATA   AGAT   17.3   12            98.6
```

- **What is listed.** A microsatellite has at least 10 units of 1 bp, 6 of 2 bp or 5 of 3–6 bp in a row without an error; these are also the default limits of the program MISA. From there it goes on to both sides over single errors, as long as the bases that fit outweigh them (+1 for a base that fits, −5 for an error). Where two motifs compete for the same bases, the better one is listed; neighbours may share a few bases.
- **Other limits.** `-microsat=12/8/6/5/5/5` sets the fewest units for units of 1, 2, 3, 4, 5 and 6 bp; 0 leaves a length out. The least values are 6/3/3/3/3/3. Commas work as well, but PowerShell then needs quotes around the option.
- **Candidates for markers.** An empty **ClusterID** means that no repeat was found in the microsatellite or within 100 bp of it, so there is place for primers in unique sequence. On human chromosome 1 this is true of 18,567 of the 38,751 microsatellites with units of 2–6 bp. For a whole genome use `-joint`, so that repeats with one copy per chromosome count too. One sequence does not tell how polymorphic a locus is: that takes PCR or [several genomes](#microsatellites-in-several-genomes).
- **Summary.** The number of microsatellites, their density per Mb, their share of the sequence without gaps and the numbers by length of the unit are printed for each file.

**Accuracy.** On human chromosome 22 a plain search finds 23,493 repeats without an error within these limits. All are in the table, 23,485 as loci of their own unit and 8 within a better one. A full alignment of each of the 22,688 loci with its motif gives the same score. The forensic markers D16S539, D18S51 and D22S1045 and the CAG repeat of the *HTT* gene are at their known places with the known motifs.

**Time.** The search takes less than a second for human chromosome 1 (230 Mb) on a 4-core laptop (Intel Core i7-7700HQ); it does not show in the time of a whole run. For an assembly of 1940 contigs (119 Mb) the run takes about 1 s longer.

### Microsatellites in Several Genomes

```bash
java -jar TotalRepeats.jar genomes/ -joint -microsat
```

With `-joint`, `-collate` or `-combinemask`, `-microsat` also finds every microsatellite in the other genomes and writes how many units it has there: `<report>_alleles.tsv`. A genome is what it is in the [pangenome report](#pangenome-report): an input file with all its records, or a record with `-pangroup=record`. Put all chromosomes of a genome into one file.

| Column | Description |
|---|---|
| **ID** | Number of the locus |
| **Genome**, **Seqid**, **Start**, **Stop**, **Length** | The place in the first genome that has the locus in its own table |
| **Unit**, **Motif**, **Class**, **Units**, **Purity**, **ClusterID**, **Repeat** | As in the table of that genome |
| **Known** | Number of genomes in which the place is known |
| **Alleles** | Number of different lengths in these genomes; 1 = not polymorphic here |
| **MinUnits**, **MaxUnits** | The shortest and the longest allele, in units |
| one column per genome | Units of the locus in this genome, `?` if unknown |
| `<genome>:site` | Its place as `record:start-stop`; `record:position`, the last base before it, if nothing of the repeat is there; `-` if unknown |

Three rows for chromosome 10 of four rice cultivars, without some of the columns:

```
Seqid       Start    Stop     Motif  Units  Known  Alleles  MinUnits  MaxUnits  Minghui63  Nipponbare  RPBio226  Shuhui498
CM003931.2  1908294  1908313  CGG    6.7    4      4        4.7       7.7       6.7        5.7         7.7       4.7
CM003931.2  2526494  2526533  CCT    13.3   4      4        9.3       13.3      13.3       9.3         12.3      11.3
CM003931.2  4434512  4434554  AGA    14.3   4      4        9.3       22.3      14.3       9.3         16.3      22.3
```

- **What is listed.** Every microsatellite that at least one genome has in its table, if its place is known in another genome, too. It is listed once. The other genomes may have any number of units there, also fewer than the limits of `-microsat`, or none.
- **How the place is found.** Single-copy sequence that two genomes have in common in the same order, on either strand, leads to the place. There the microsatellite is aligned with 40 bp on both sides of it. In the alignment whole units are gained or lost at a small cost, other gaps at a high one, so that a change of length comes into the repeat that has changed even if two repeats stand side by side.
- **Unknown (`?`).** The genome lacks the surroundings of the locus, they differ too much (less than about three bases in four are alike), there is something else in its place, a gap of the assembly is in it or beside it, or less than 20 bp are left up to the end of the record. Loci longer than about 1900 bp are not compared.
- **Polymorphic markers.** Take rows with **Alleles** above 1 and **Known** equal to the number of genomes; an empty **ClusterID** means that no repeat is within 100 bp. Microsatellites with units of 1 bp differ most, but sequencing errors change their length, too. Differences in length can also come from a change that is not a whole unit; **Units** then has another fraction.
- **Summary.** The number of loci, how many are known in all genomes and how many differ in length, in all and by length of the unit, are printed.

**Accuracy.** In a copy of Arabidopsis chromosome 4 in which 2,936 of 7,558 microsatellites had got longer or shorter by 1–12 units, all loci were found again on either strand, 99.8 % of them with the right length. With 1, 3 and 10 % of other differences between the two sequences the length is right for 99.4, 98.9 and 95.0 %. On chromosome 10 of the rice cultivars the table was compared with the distance between the 30 bp on both sides of a locus, where these occur once in each genome: of 4,182 loci without another repeat beside them 99.2 % have the same length. Most of the others have another base at the edge of the repeat, which the table does not count as part of it.

**Time.** For chromosome 10 of the four cultivars (95 Mb; 10,100 loci, 6,461 of them known in all four and 6,857 with different lengths) the comparison takes 4 of 19 s on the same laptop, for two whole rice genomes (763 Mb; 133,785 loci) 20 s.

### Clustering measures

Repeat blocks are grouped into families by **k-mer containment**, which looks at the exact k-mers two blocks share and at their order. The older measure, the **4-mer composition profile**, was the default up to release 4.5.0 and now serves only when the k-mers do not fit in one index. Both are alignment-free, both are deterministic, and both control for chance with a floor derived from the data rather than a fixed identity cutoff.

| Flag | Measure | Groups |
|---|---|---|
| *(none)* or `-vector` | Asymmetric containment on exact k-mers and on their order; 4-mer composition when the blocks hold more than 2.1 billion k-mers | Blocks of very different length, including a short element inside a long one; **diverged** copies that still share scattered k-mers (up to about 20 % difference between two copies) |
| `-contain` | The same containment, whatever the number of k-mers | The same families |

#### The 4-mer composition profile (for more k-mers than one index can take)

Each block becomes a raw count vector over the 238 canonical 4-mers, and two blocks are compared by the **cosine** of those vectors, in both orientations. A candidate joins a seed when the cosine clears a **chance floor calibrated from the run's own data**, separately for each length scale. Three design elements make the measure self-calibrating:

- **A chance floor, per length scale.** The score that chance alone produces depends strongly on block length, and on the genome: two *unrelated* 250 bp windows of `MF782455` reach a cosine that a single flat threshold cannot tell from real homology, while at 2 kb chance never comes close. Nor is it a constant of the algorithm — at 600 bp the chance level is far higher on a compositionally homogeneous *E. coli* replicon than on `MF782455`. So the floor is **measured per run**, from windows of the input sequence screened for homology, rather than hard-coded.
- **Scale-matched windows.** When a seed is much longer than a candidate, the candidate is compared against the best **window** of the seed at its own scale, instead of against the seed's whole composition. This is what lets it see a short element that is a copy of only *part* of a longer block — real repeat homology is usually partial, and averaging it over the whole block would dilute it away.
- **Cosine over raw counts.** Comparing full count vectors keeps the information in which 4-mers are **absent** — the main signal for a short block — and gives every block, however short, something to compare.

Up to release 4.5.0 composition did all the work under `-vector`. Containment puts more blocks into families, and more of its pairs stand up to alignment. Offered the blocks that containment had left over on the seven genomes below, composition added 38 seed–member pairs to 8,400, and an alignment covered half of the member in only 4 of them. It is therefore no longer asked, unless the blocks hold more than 2.1 billion k-mers, which one index cannot take. The program then says so, and the families are those of the default measure of release 4.5.0.

| Genome | Blocks | In families, up to 4.5.0 | In families, 4.6.0 | Confirmed, up to 4.5.0 | Confirmed, 4.6.0 |
|---|---|---|---|---|---|
| *Arabidopsis thaliana* chromosome 4 | 5977 | 77 % | **88 %** | 87 % | **98 %** |
| *Nomada hirtipes* chromosome 10 (`OX637925`) | 4281 | 66 % | **91 %** | 90 % | **95 %** |
| *Pyricularia oryzae* chromosome 3 (`ch3_MG8`) | 510 | 88 % | **92 %** | 80 % | **94 %** |
| *Bodo saltans* virus (`MF782455`) | 507 | 54 % | **82 %** | 99 % | 99 % |
| *Shigella flexneri* (`CP058826`) | 312 | 95 % | 95 % | 89 % | **95 %** |
| *Escherichia coli* (`NC_000913`) | 289 | 90 % | **91 %** | 85 % | **97 %** |
| `NC_014649` | 107 | 46 % | **72 %** | 100 % | 98 % |

Blocks are those that are not STRs. "Confirmed" is the share of seed–member pairs, all or a random 300, in which a local alignment covers at least half of the member.

> **Which release was measured.** All figures between here and the Benchmark, and the table above are those of release 4.6.0; later releases give the same families. The times under [Measured runtimes](#measured-runtimes) are those of releases 4.8.1 and 4.8.2; default runs of 4.9.0 to 4.11.1 take as long as one of 4.8.2. The rest of the [Benchmark](#benchmark-sensitivity-and-speed-on-simulated-genomes) was measured with release 4.4.0, except the scores of `-contain`, which are those of release 4.5.0.

**Validation against alignment.** Grouping more blocks is not by itself a measure of quality — a loose threshold inflates it with noise — so the families were checked against evidence independent of both measures. The first is whether a member shares an exact 25-mer with the seed of its family (the probability that a given 25-mer matches at a given position under a uniform base model is 4⁻²⁵). The second is Smith–Waterman local alignment (match +2, mismatch −3, a gap of *n* bases −(5 + 2*n*), both orientations): a pair is confirmed when it scores at least twice as high as the best of five shuffled copies of the seed. Both measures were given the same blocks, those that are not STRs, found with default parameters (`kmer=19`, `sln=80`):

| Genome | Measure | Blocks in families | Members beside the seed | Members sharing a 25-mer | Pairs confirmed by alignment |
|---|---|---|---|---|---|
| `MF782455`, 507 blocks | composition | 275 | 219 | 217 | 218 of 219 |
| | **containment** | **413** | **357** | 317 | 356 of 357 |
| `NC_014649`, 107 blocks | composition | 49 | 35 | 26 | 35 of 35 |
| | **containment** | **77** | **63** | 45 | 63 of 63 |
| `ch3_MG8`, 510 blocks | composition | 449 | 384 | 337 | 137 of 150 |
| | **containment** | **468** | **404** | 366 | 150 of 150 |

On the two viral genomes all pairs were aligned, on the 6.6 Mb chromosome of *Pyricularia oryzae* (`ch3_MG8`) a random 150 for each measure. Containment finds more members on every genome, and no more of its pairs fail. It also recognises copies that have diverged past sharing a 25-mer: 40 of its 357 members on `MF782455` and 18 of 63 on `NC_014649` share none with their seed, and alignment confirms all of them but one. This test asks only whether two blocks are related. The table of the seven genomes asks more, that the alignment covers half of the member, and its percentages are therefore lower.

#### Asymmetric k-mer containment (the default and `-contain`)

A block is absorbed into a (longer) seed when at least half of its k-mers *occur inside* that seed, in the same or in the reverse-complement orientation, so that a copy inserted in the opposite direction is still found and labelled on the minus strand:

```
C(A, B) = |kmers(A) ∩ kmers(B)| / |kmers(A)|   — how much of A occurs in B
```

Ported from [GeneDistance](https://github.com/rkalendar/GeneDistance). Because it asks "how much of the short block is contained in the long one?" rather than "how similar are their overall compositions?", it places a short element with the longer repeat that contains it.

- The k-mer length is chosen automatically from the median block length (an odd value in the range 11–23), independent of the `kmer=` used for repeat *detection*.
- The share of common k-mers must in any case stand five standard deviations above its own chance level, which keeps chance matches out of the 10⁵–10⁶ candidate tests of a large run.
- **Diverged copies.** Substitutions destroy most k-mers of a copy: at 14 % difference only one 11-mer of five is left, so the share alone would reject it. A block that stands above chance is therefore also accepted when at least half of its *bases* lie in runs of k-mers that the seed holds in the same order and at the same spacing, at most 100 bp apart. An insertion or deletion only starts another run. Chance k-mers do not line up in this way. Pairs with less than 2 % of the k-mers in common beyond chance are not looked at.
- The k-mers of all blocks are kept in one sorted index, so a seed is compared only with the blocks that share a k-mer with it.
- Costs roughly 4 bytes per distinct k-mer per block, so give the JVM enough heap (`-Xmx`) for large combined runs. *Arabidopsis* chromosome 4 and *Nomada* chromosome 10 complete with `-Xmx200m`.

#### The two flags

The default and `-contain` give the same result, byte for byte apart from file paths, on all genomes tested here. They differ only when the k-mers of the blocks exceed one index: the default then turns to composition, `-contain` compares the k-mer sets pair by pair.

```bash
# Default clustering across a pangenome
java -Xms16g -Xmx32g -jar TotalRepeats.jar /path/to/genomes/ -joint

# K-mers even when there are more of them than one index can take (slow)
java -Xms16g -Xmx32g -jar TotalRepeats.jar /path/to/genomes/ -joint -contain
```

Blocks and families with default parameters (`kmer=19`, `sln=80`), STRs not counted, on `MF782455` and on 16 plastid genomes run with `-collate`:

| Measure | `MF782455` | 16 plastid genomes, `-collate` |
|---|---|---|
| Containment: the default and `-contain` | 413 blocks / 56 families | 169 / 26 |
| Composition: the default up to release 4.5.0 | 275 / 56 | 166 / 38 |

#### Benchmark: sensitivity and speed on simulated genomes

> **In this section `-vector` is composition alone**, the default up to release 4.5.0. The present default is the same measure as `-contain`, and its scores are those of `-contain`. Its clustering stage takes 0.25, 0.28, 0.36, 0.26 and 0.18 s and a complete run 1.16, 1.36, 1.69, 1.27 and 1.21 s in the order of the runtime table (medians of three).

The figures above come from real genomes, where the true repeat content is not known exactly. To measure sensitivity directly, the two measures were also run on simulated genomes carrying a planted ground truth: 20–30 families of 500–2000 bp elements (see the tables below), each inserted 50–60 times at a fixed per-base substitution rate and separated by unique random spacers of 300–400 bp drawn with equal base frequencies (≈50% GC). Assembled genome sizes were 1.2–2.4 Mb. The divergence of a condition is the share of the bases of a copy that differ from the element. The seeds are fixed, and `tools/SimulatedRepeats.java` generates the genomes and scores an annotation table against them:

```bash
java tools/SimulatedRepeats.java make sim
java -jar TotalRepeats.jar sim/d08.fasta -out=out
java tools/SimulatedRepeats.java score sim/d08.fasta.truth out/d08.fasta_1.gff
```

Two properties make the comparison between measures controlled. First, repeat **detection is identical** for both measures — only the clustering step differs — so both are scored on precisely the same set of blocks. Second, homology is scored **by position within the element**, corrected for strand: masking fragments an element into pieces, and two non-overlapping pieces of the same element are different sequences that should not be grouped. Scoring on family membership alone would penalise both measures for a decision that is in fact correct.

Scores are pairwise: *recall* is the fraction of truly homologous block pairs placed in one cluster, and *precision* the fraction of pairs placed in one cluster that are truly homologous. Two blocks count as homologous when they come from the same element and overlap on it by at least half of the shorter block.

**Runtime** (seconds, wall clock, median of five runs per condition, JVM start-up included; Intel Core i7-7700HQ laptop, 4 cores / 8 threads, JDK 26, default parameters. `-maskonly` isolates the shared detection stage. The clustering columns are the time spent in the clustering stage itself, taken with a timer around it; the rest of a complete run is detection, the annotation table and the figures):

| Condition | Blocks | `-maskonly` | `-vector`, total | `-contain`, total | Clustering, `-vector` | Clustering, `-contain` |
|---|---|---|---|---|---|---|
| 1.5% divergence, 800 bp | 1058 | 0.59 | 1.23 | 1.10 | 0.40 | **0.24** |
| 6% divergence, 500 bp | 2596 | 0.72 | 1.88 | 1.50 | 0.68 | **0.29** |
| 7.5% divergence, 2000 bp | 5328 | 0.84 | 3.51 | 1.97 | 1.99 | **0.43** |
| 7.5% divergence, 50% reverse-complement, 800 bp | 2274 | 0.60 | 1.90 | 1.39 | 0.77 | **0.28** |
| 11.25% divergence, 800 bp | 1392 | 0.66 | 1.54 | 1.11 | 0.50 | **0.16** |

Earlier versions of this file gave the same conditions as 2%, 8%, 10%, 15% and 25%. The original genomes were not kept, but the published block counts are reproduced by release 4.1.3 only when three quarters of these rates are taken as the real divergence (1551 blocks against 1556, 7618 against 7680). This is what results when a substituted base is drawn from all four letters and so stays unchanged in a quarter of cases. The conditions are therefore named by the real divergence here.

**Sensitivity** (position-aware pairwise scores, mean of five genomes per condition that differ only in the random seed, both measures on the same blocks; "clusters" is the number of clusters resolved, against the planted family count):

| Condition | Families | `-vector`: clustered / precision / recall / clusters | `-contain`: clustered / precision / recall / clusters |
|---|---|---|---|
| 1.5% divergence, 800 bp | 20 | 99.7% / 0.99 / 0.99 / 20 | 100.0% / 0.99 / **1.00** / 20 |
| 6% divergence, 500 bp | 30 | 68.3% / 0.98 / 0.155 / 330 | 99.5% / 0.74 / **0.992** / 31 |
| 7.5% divergence, 2000 bp | 20 | 61.1% / 0.67 / 0.066 / 762 | 98.8% / 0.36 / **0.847** / 84 |
| 7.5% divergence, 50% reverse-complement, 800 bp | 20 | 56.8% / 0.77 / 0.076 / 299 | 98.6% / 0.42 / **0.911** / 43 |
| 11.25% divergence, 800 bp | 20 | 42.0% / 0.91 / 0.061 / 215 | 95.0% / 0.54 / **0.656** / 114 |
| 18.75% divergence, 800 bp | 20 | detection recovered only 27 blocks from 1000 insertions | as `-vector` |

The precision of `-contain` needs a word. Its lower values do not come from mixing families: among the 2.7 million block pairs it placed together in these 30 genomes, none joins two different elements. They come from pieces of *different parts* of one element, which are gathered around the longest copy that contains them all and which this score counts as an error. For a family table that is the wanted result; where every cluster has to be alignable from end to end, `-amask` avoids the pieces altogether. With `-amask -contain` at least 99.6% of the pairs of copies at 6% and 7.5% divergence are in one cluster per family (20 or 30 clusters, precision 1.00), and 65% of the pairs at 11.25%; `-amask -vector` gathers 79%, 95% (51% with reversed copies) and 6% (means of two genomes). The scores of `-contain` hardly change from genome to genome. Those of `-vector` vary more, because its chance floor is calibrated on each genome: at 7.5% divergence and 2000 bp its precision ranged from 0.50 to 0.73 and its recall from 0.047 to 0.105.

#### Conclusions

1. **At low divergence both measures recover the planted families, and `-contain` does it faster.** At 1.5% substitution both resolved the 20 planted families as 20 clusters, `-vector` as 21 in one genome of five, with precision 0.99 and pairwise recall of 0.99 for `-vector` and 1.00 for `-contain`. Earlier releases cut blocks short and merged them differently, and there `-vector` split the same families into about 35 clusters.

2. **`-contain` keeps families together as divergence rises.** At 6% substitution it gathers 99% of the homologous pairs in 31 clusters for 30 families, and at 11.25%, where two copies differ in a fifth of their bases, still 66%; `-vector` recovers 16% and 6%. Exact k-mers are rare at that distance, but the remaining ones keep their order along the whole copy. Up to release 4.4.1 `-contain` required half of the k-mers to be intact and recovered 2% and 0.6%.

3. **Reverse-complement copies cost neither measure sensitivity.** With half the insertions reverse-complemented, recall was 0.076 against 0.066 for `-vector` and 0.911 against 0.847 for `-contain` at the same 7.5% divergence (the elements differ in length, 800 and 2000 bp).

4. **The two measures err differently.** `-contain` puts pieces of different parts of one element into its family, `-vector` leaves most related pieces apart. Neither the lower precision of the one nor the lower recall of the other shows families being mixed; the precision figures are lower bounds (see Limitations).

5. **Fragmentation still splits families.** At 7.5% and 11.25% divergence `-contain` resolves 43–114 clusters and `-vector` 215–762 for 20 planted families. In the greedy seed-and-absorb scheme a piece can join only a longer block that contains it. Masking whole copies with `-amask` removes most of the problem.

6. **Above roughly 19% divergence the choice of measure is immaterial**, because detection fails first: k-mer masking at `kmer=19` recovered 27 blocks from 1000 planted insertions. The binding constraint is then upstream, in detection, and the remedy is a smaller `kmer=` rather than a different clustering measure.

7. **`-contain` is faster and scales better with block count.** It took less clustering time in all five conditions, by a factor of 1.7 to 4.6. From the 2596-block to the 5328-block run its clustering time rose 1.5-fold, against 2.9-fold for `-vector`. The reason is that `-contain` looks only at blocks that share a k-mer with the seed, while `-vector` scores every block still unclustered and also calibrates its chance floor in each run. On the 15 Mb chromosome of the next table clustering took 1.1 s with `-contain` and 4.3 s with `-vector`. Releases up to 4.3.0 compared k-mer sets pair by pair, and there `-vector` was the faster measure on large block sets.

#### Measured runtimes

End-to-end wall-clock times of complete default runs — STR detection, k-mer masking, clustering, the annotation table and the PNG and SVG figures — on a 4-core laptop (Intel Core i7-7700HQ, 2.8 GHz, a 2017 CPU; JDK 26; `-Xmx1500m`; median of five runs, both releases in turn, JVM start-up included). The last column isolates detection and masking with `-maskonly`. Blocks and families are counted from the annotation table (`STR` and `UCRP` rows included in the block count; families are `ClusterID` ≥ 3):

| Input | Sequence | Repeat coverage | Blocks / families | Complete run, 4.8.1 | Complete run, 4.8.2 | `-maskonly`, 4.8.1 → 4.8.2 |
|---|---|---|---|---|---|---|
| *Bodo saltans* virus NG1 (`MF782455`) | 1.39 Mb | 23.4 % | 1551 / 56 | 1.3 s | 1.2 s | — |
| *Shigella flexneri* STLE1 chromosome (`CP058826`) | 4.51 Mb | 4.2 % | 328 / 52 | 1.4 s | 1.4 s | — |
| *Pyricularia oryzae* 70-15 chromosome 3 (`NC_017849`, `ch3_MG8`) | 6.61 Mb | 12.4 % | 1978 / 64 | 1.8 s | 1.8 s | 1.1 → 1.1 s |
| *Nomada hirtipes* chromosome 10 (`OX637925`) | 15.36 Mb | 60.7 % | 6243 / 683 | 3.8 s | 3.7 s | 1.6 → 1.6 s |
| 16 plastid genomes, `-collate` (per-file masking, joint clustering, pangenome report) | 2.64 Mb in total | — | 1078 / 26 | 1.9 s | 1.9 s | — |
| 16 plastid genomes, `-joint` (one shared k-mer table over all files) | 2.64 Mb in total | — | 2327 / 104 | 2.3 s | 2.2 s | — |

Detection and masking take about two seconds for the 15 Mb chromosome; the rest of a run is clustering, whose cost grows with the number of repeat blocks rather than with sequence length (the repeat-rich insect chromosome yields 6200 blocks), plus figure rendering. `-joint` reports many more blocks than `-collate` on the same plastid set because a sequence present once in each genome is a repeat across the set, which is exactly what that mode is for. All runs completed within a 1.5 GB heap.

Release 4.8.2 gains on inputs with hundreds of thousands of repeat blocks: it counts their shared k-mers in portions that fit in the processor cache. These are complete runs on human chromosomes (GRCh38), the faster of two with each release, with `-Xmx3500m` for the single chromosome and `-Xmx5g` for `-joint`; memory is the most that was in use after a garbage collection:

| Input | Sequence | Repeat blocks | Time, 4.8.1 → 4.8.2 | Memory, 4.8.1 → 4.8.2 |
|---|---|---|---|---|
| Chromosome 3 | 198 Mb | 211,000 | 22 → 22 s | 1.0 → 1.0 GB |
| Chromosomes 19, 20 and 22, `-joint` | 174 Mb | 139,000 | 20 → 19 s | 1.4 → 1.4 GB |
| Chromosomes 17–22, `-joint` | 384 Mb | 295,000 | 52 → 48 s | 1.9 → 1.9 GB |
| Chromosomes 13–22, `-joint` | 798 Mb | 960,000 | 204 → 143 s | 2.6 → 2.6 GB |

The three `-joint` runs also completed with `-Xmx650m`, `-Xmx1150m` and `-Xmx2300m`, the last in 153 s.

Release 4.11.1 gains on assemblies of many contigs. This is the assembly of *Drosophila eugracilis* (NCBI `GCF_018153835.1`, 2158 contigs, 165 Mb), with `-Xmx5g`; all 8641 files are the same with both releases, but for the version and the times in the reports:

| Run | 4.11.0 | 4.11.1 |
|---|---|---|
| `-joint` | 131 s | 42 s |
| `-joint -sensitive` | 636 s | 199 s |

With `-Xmx1200m` both releases complete `-joint`, with `-Xmx900m` only 4.11.1. These runs were made on another computer than the times of [`-sensitive`](#-sensitive--finding-old-copies).

Release 4.11.3 gains on long chromosomes and with `-landscape`. These are complete runs on the computer of the times of `-sensitive` (Intel Core i5-4570; `-Xmx6g`; median of three, both releases in turn); all files are the same with both releases, but for the version and the times in the reports:

| Run | Sequence | 4.11.2 | 4.11.3 |
|---|---|---|---|
| Human chromosome 1 | 249 Mb | 34 s | 23 s |
| Human chromosome 22, `-landscape` | 51 Mb | 33 s | 18 s |
| *Arabidopsis* chromosome 3, `-landscape` | 23 Mb | 9 s | 7 s |
| *Nomada hirtipes* chromosome 10 | 15 Mb | 4.6 s | 3.9 s |

Release 4.11.4 gains on all sequences. These are complete runs on the laptop of the first table (Intel Core i7-7700HQ; `-Xmx4g`; both releases in turn, JVM start-up included; median of five runs, of three for the last two rows); all files are the same with both releases, but for the version, the times in the reports and the corrected name in the PNG figure of chromosome 1:

| Input | Sequence | 4.11.3 | 4.11.4 |
|---|---|---|---|
| *Bodo saltans* virus NG1 (`MF782455`) | 1.39 Mb | 1.4 s | 1.1 s |
| *Puccinia triticina* chromosome 10A (`CM033301`) | 7.1 Mb | 2.7 s | 1.8 s |
| *Arabidopsis* chromosome 3 | 23 Mb | 3.5 s | 2.4 s |
| Human chromosome 22 | 51 Mb | 6.2 s | 3.9 s |
| Human chromosome 1 | 249 Mb | 24 s | 12 s |
| Human chromosomes 19, 20 and 22, `-joint` | 174 Mb | 18 s | 12 s |

Release 4.11.5 gains on sequences rich in long repeats, and with `-landscape` and `-msa`. These are complete runs on the same laptop (`-Xmx4g`; both releases in turn, JVM start-up included; median of three); all files are the same with both releases, but for the version and the times in the reports:

| Run | Sequence | 4.11.4 | 4.11.5 |
|---|---|---|---|
| Maize chromosome 10 | 151 Mb | 12 s | 9.8 s |
| Maize chromosome 1 | 307 Mb | 26 s | 19 s |
| Human chromosome 22 | 51 Mb | 3.4 s | 3.5 s |
| Human chromosome 1 | 249 Mb | 10.7 s | 9.9 s |
| *Arabidopsis* chromosome 3, `-landscape` | 23 Mb | 4.4 s | 4.4 s |
| Human chromosome 22, `-landscape` | 51 Mb | 11.0 s | 9.2 s |
| Maize chromosome 10, `-landscape` | 151 Mb | 48 s | 30 s |
| Human chromosome 22, `-msa` | 51 Mb | 15.7 s | 9.8 s |

Release 4.13.0 gains on files of many sequences, most of all with `-joint`. These are complete runs on the same laptop (`-Xmx4g`; both releases in turn, JVM start-up included; median of three). All files are the same with both releases, but for the version and the times in the reports; the PNG figures are the same pixel by pixel:

| Run | Sequence | 4.12.0 | 4.13.0 |
|---|---|---|---|
| *Arabidopsis* in 1940 contigs, `-joint` | 119 Mb | 25 s | 13 s |
| *Arabidopsis* in 1940 contigs | 119 Mb | 12.8 s | 12.3 s |
| *Arabidopsis* in 316 contigs, `-joint` | 119 Mb | 12.4 s | 8.1 s |
| *Arabidopsis* in 316 contigs | 119 Mb | 6.6 s | 6.4 s |
| *Arabidopsis*, 5 chromosomes, `-joint` | 119 Mb | 6.6 s | 6.6 s |
| Human chromosome 1 | 249 Mb | 10.7 s | 10.9 s |

#### Choosing a measure

| Situation | Recommended |
|---|---|
| Most runs | The default |
| Diverged copies (6–12% substitution), in either orientation | The default, best together with `-amask` |
| More than 2.1 billion k-mers in the repeats, when time does not matter | `-contain` |
| Divergence ≳19% | Neither; reduce `kmer=` so that detection recovers the copies first |

The k-mer index needs heap, ~4 bytes per k-mer of the blocks, and up to 6 while it is being built.

**Limitations.** These are simulated sequences with uniform substitution and random spacers; real repeats also carry insertions and deletions, nesting and variable copy length, none of which is modelled here. Times were measured on one genome per condition and on one 4-core machine. The five runs of a condition differed by up to 14% in total time. The precision estimate is conservative, since blocks covering slightly offset regions of the same element are scored as non-homologous, so the reported values are lower bounds. Absolute recall depends on how heavily masking fragments an element, and is therefore a property of the detection stage as much as of the clustering measure.

#### Notes for both measures

- Both are deterministic and reproducible, and unaffected by the worker-thread count.
- `-homology` performs no clustering, so none of these flags have any effect in that mode.
- The output shape is the same for either measure — the same `ClusterID`s, strands, colours, per-file and combined reports, and pangenome classification — so downstream reports are unaffected by the choice of measure.
- Each option is matched as a whole token. `-vector` (the default) and `-contain` are the opt-in/opt-out pair; if both are given, `-contain` wins.

### `-lib=` — External Repeat Library

Annotate detected repeat families against a curated database. `-ref=<path>` is accepted as an alias; if both are given, `-lib=` wins. TotalRepeats does **not** ship with libraries — download them separately:

| Source | URL | Notes |
|---|---|---|
| **Dfam / FamDB** | <https://www.dfam.org/releases/current/families/FamDB> | Open access; export consensus sequences in FASTA for use with `-lib=` |
| **Repbase** | <https://www.girinst.org/> | Requires registration; curated consensus sequences |
| **Custom** | — | Build your own FASTA library for a species of interest |

```bash
java -Xms16g -Xmx32g -jar TotalRepeats.jar genome.fasta -lib=/path/to/library.ref
```

A family that matches a library entry is labelled `<n>:<name>` in the `Repeat` column of the annotation table, where *n* is the 1-based position of the entry in the library and *name* its FASTA identifier. The family votes on its name: each copy votes for the entry it is most similar to, with as many votes as it has bases, and the entry with most votes wins. The order of the library matters only for ties. If less than 2 % of the family is similar to any entry, the few copies that are may be strays; such a family and those without a match keep the label `CRP`. Of a family with more than 1000 copies, 1000 spread over all lengths vote. A tab in a name, as in the files of Repbase, is written as a space.

The library only names the families that were found. To find its elements as well, also those with old or single copies, add [`-sensitive`](#-sensitive-with-a-library). In the figures every family row carries its `ClusterID`.

### Comparing the comparative modes

All three comparative modes cluster repeats *jointly* across the input files, and all three produce per-file reports, a combined report, and a pangenome report. All three — like `-homology` — work on a **directory**; `-joint` also takes [one file of many sequences](#-joint-with-one-file-of-many-sequences), while the others print a warning and analyse a single file as usual. They differ mainly in how repeats are detected and in which per-file files are written:

| Mode | Repeat detection | Combined image | Per-file outputs | Pangenome | Typical use |
|---|---|---|---|---|---|
| `-collate` | k-mer masking **per file**, then joint clustering | SVG | Annotation table · PNG · SVG · masked FASTA | ✅ | Compare homologous chromosomes / assemblies |
| `-joint` | **one shared k-mer table** over all files — a repeat whose copies lie in different files is detected — then joint clustering | SVG | Annotation table · PNG · SVG · masked FASTA | ✅ | Treat a set of sequences as a single search space |
| `-combinemask` | repeats read from existing soft-masked (`.msk`) files, then joint clustering | SVG | Annotation table · PNG · SVG | ✅ | Masking-mode comparison / pangenome studies |

> All three handle a *pangenome* input larger than ~2.1 GB — see [Release notes](#release-notes). The combined (cross-file) image is SVG in every mode; per-file images are PNG **and** SVG.

### `-joint` with One File of Many Sequences

```bash
java -Xms8g -Xmx16g -jar TotalRepeats.jar genome.fasta -joint
```

An ordinary run searches every record of a file on its own. A transposon with one copy on each of five chromosomes is then not found, and in a draft assembly of thousands of contigs most repeats are missed. With `-joint` all records of the file are searched with one k-mer table and clustered together: a repeat is found wherever its copies are, and a family has the same `ClusterID` in all records.

| One file | Coverage by repeats, ordinary run | With `-joint` | Time, ordinary run | With `-joint` |
|---|---:|---:|---:|---:|
| *Arabidopsis*, 5 chromosomes (119 Mb) | 12.4 % | 17.9 % | 5 s | 7 s |
| The same, cut into 1940 contigs | 5.4 % | 17.9 % | 12 s | 13 s |
| Rice (Nipponbare), 12 chromosomes (373 Mb) | 31.7 % | 46.0 % | 15 s | 28 s |

Times are those of complete runs on a 4-core laptop (Intel Core i7-7700HQ) with `-Xmx4g`; with thousands of contigs much of the time goes into writing their files.

| File | Description |
|---|---|
| `<file>_N_.gff`, `.png`, `.svg`, `.msk` | Annotation table, figures and mask of record *N* |
| `<file>_report.gff`, `.svg`, `.families.tsv` | The same for all records together, with one family table |

- **Options** such as `-maskonly`, `-sensitive`, `-split`, `-msa`, `-landscape`, `-gff3`, `-density` and `-lib=` work as in a run on a folder.
- **Pangenome.** The file is taken for one genome, so there is no pangenome report. If its records are different genomes, such as strains or plasmids, add `-pangroup=record`. `-insertions` always compares the records.
- **Organelles.** Genomes of plastids and mitochondria are better kept in a file of their own: what has a copy of them in the nucleus is otherwise found as a repeat in both.

### `-collate` — Comparative Analysis

Performs synchronized repeat clustering across multiple sequences. All files in the input directory are processed together, enabling direct cross-genome comparison of repeat families.

**Ideal for:**
- Comparing homologous chromosomes across species or strains
- Detecting repeat polymorphisms without whole-genome alignment
- Analysing long-read assemblies (e.g., ONT, PacBio HiFi)

```bash
java -Xms16g -Xmx32g -jar TotalRepeats.jar /path/to/sequences/ -collate
```

**Output files produced by a `-collate` run:**

| File | Description |
|---|---|
| `<file>.gff`, `<file>.png`, `<file>.svg` | Per-file annotation and images for each input sequence |
| `<file>.msk` | Per-file soft-masked FASTA |
| `<report>.gff`, `<report>.svg` | Combined annotation and image (SVG) across all sequences |
| `<report>.families.tsv` | Summary of the families of all files together (see [Repeat Family Table](#repeat-family-table)) |
| `<report>_pangenome.txt` | Pangenome summary (see [Pangenome report](#pangenome-report)) |
| `<report>_pangenome.tsv` | Repeat-family copy-number matrix (families × genomes) with category, tier, presence pattern and copy-number statistics |
| `<report>_pangenome_bp.tsv` | The same matrix in covered bp |
| `<report>_pangenome_distance.tsv` | Square Jaccard-distance matrix between genomes |
| `<report>_pangenome.nwk` | UPGMA tree of the genomes (Newick, with branch lengths) |
| `<report>_pangenome.svg` | Four-panel pangenome figure |
| `<report>_insertions.tsv` | With `-insertions`: the repeats that a genome lacks (see [`-insertions`](#-insertions--repeats-that-another-genome-lacks)) |
| `<report>_alleles.tsv` | With `-microsat`: the units of every microsatellite in each genome (see [Microsatellites in several genomes](#microsatellites-in-several-genomes)) |

### Pangenome report

Every multi-genome comparative run (`-collate`, `-joint`, `-combinemask`) ends with a pangenome analysis of the jointly clustered repeat families. A **genome** is, by default, one input file: all records of a multi-record FASTA — chromosomes, contigs, plasmids — are counted together, so a folder of assemblies compares assemblies, not chromosomes. Pass `-pangroup=record` to treat every FASTA record as a genome instead (a folder holding a single multi-record file falls back to this automatically, since one file is no pangenome; when the input is a file itself, the report is written only with this option). Each family (`CRP` cluster, with its `ClusterID` as in the `.gff`) is mapped back to the genomes it occurs in, giving a copy-number profile over the genomes; `UCRP` and `STR` content is reported per genome as aggregates. From the profiles the report derives:

- **Classification.** Each family is **core** (present in *all* genomes), **accessory** (in some) or **unique** (in exactly one). Because these three classes get coarse once the genome count grows, every family also carries the four-tier label used by bacterial pangenome tools: **core** ≥ 99 % of genomes, **soft-core** 95–99 %, **shell** 15–95 %, **cloud** < 15 %.
- **Family frequency spectrum** — the number (and bp) of families present in exactly *k* genomes: the classic U-shaped pangenome curve.
- **Rarefaction and openness.** The expected pangenome size and core size when *n* genomes are sampled, for *n* = 1 … *N*. These are computed **exactly** from the frequency spectrum — the average over all *N*! orderings of the genomes — rather than by random permutations, so the curves are reproducible to the last digit. The number of new families contributed by the *n*-th genome is fitted to Heaps' law (Tettelin *et al.* 2008), *n*(*N*) = κ·*N*^−α: **α ≤ 1 marks an open pangenome** (new families keep appearing), **α > 1 a closed one**. The fit needs at least three genomes and is reported as an estimate below five.
- **Fluidity and population size.** **Genomic fluidity** (Kislyuk *et al.* 2011) is the mean, over all genome pairs, of the share of families that only one of the two genomes has: 0 for identical family sets, 1 for disjoint ones. Unlike the pangenome size it does not grow with the number of genomes. **Chao2** estimates from below how many families the whole population holds, from the numbers of families seen in exactly one and in exactly two genomes; it needs at least three genomes.
- **Genome distances and tree.** For every genome pair: shared and union family counts, **Jaccard** similarity over all families and over the accessory families alone (core families are shared by definition and only compress the differences), and **Bray–Curtis** dissimilarity over copy numbers, which is sensitive to family expansions that presence/absence cannot see. A **UPGMA** tree built on the Jaccard distance is written in Newick format for any tree viewer, and the square distance matrix as TSV.
- **Bootstrap support of the tree.** The families are resampled with replacement 1000 times (100 times for more than 100 genomes) and the tree is rebuilt each time; the support of a group of genomes is the percentage of these trees that contain it. It is written as the node label in the Newick file, as a table in the summary and on the tree in the figure. Groups that the data do not resolve, such as a pair picked from several identical genomes, get low support, and the values are the same in every run. The bootstrap treats the families as independent of one another; it measures how consistent they are, not whether the tree is the true phylogeny.
- **Presence patterns.** Families are grouped by the exact set of genomes they occur in (e.g. `1101` over four genomes), with the number of families and bp per pattern — the input of an UpSet plot, and the quickest way to see which genome subsets share lineage-specific repeats.
- **Copy-number variation.** The core families whose copy number varies most between genomes (coefficient of variation, min/max, fold range), and per-genome **expansions**: families with at least twice the mean copy number of the other genomes and at least three extra copies.
- **Per-genome summary** — genome length, families present by class, bp of core / accessory / unique content, and `UCRP` / `STR` counts and bp with the percentage of the genome they cover.

`<report>_pangenome.txt` is the human-readable summary of all of the above. `<report>_pangenome.tsv` is a machine-readable matrix with one row per family (plus an `STR` and a `UCRP` aggregate row) and one column per genome holding the copy number; it keeps the column layout of earlier releases and appends `Tier`, `Pattern`, `MinCopies`, `MaxCopies`, `MeanCopies` and `CV`. `<report>_pangenome_bp.tsv` holds the same matrix in covered bp. The figure `<report>_pangenome.svg` shows the rarefaction curves with the Heaps' exponent, the frequency spectrum, the per-genome composition, and a families × genomes presence/absence map under the UPGMA tree (when there are more families than drawable rows, consecutive families are binned and cell opacity shows the fraction present). All numbers use `.` as the decimal separator regardless of the system locale.

> **What counts as a family.** A repeat is detected only where it has at least two copies in the search space — per record in `-collate` and `-combinemask`, across the whole set in `-joint`. Single-copy sequence that two genomes merely share therefore does not form a family and is not part of this pangenome; use `-homology` to mask shared sequence directly.

### `-insertions` — Repeats That Another Genome Lacks

```bash
java -Xms8g -Xmx16g -jar TotalRepeats.jar /path/to/genomes/ -joint -insertions
```

The pangenome report compares how many copies of a family the genomes have. This option compares the places: it lists every repeat that one genome has where another has nothing, with its exact ends. Recent transposition, lines and strains that differ by single elements, and loci for PCR markers can be read from the table. It works with `-joint`, `-collate` and `-combinemask`; no other file changes. `-joint` is the best choice, because it also finds repeats with a single copy in each genome.

The table `<report>_insertions.tsv` has one row per insertion:

| Column | Description |
|---|---|
| **ID** | Number of the row |
| **Genome**, **Seqid**, **Start**, **Stop**, **Length** | The piece and a genome that has it; the first one if there are several. Coordinates are 1-based and inclusive |
| **ClusterID**, **Repeat**, **Strand** | The family with most bases in the piece, as in the annotation table |
| **RepeatPercent** | Share of the piece that is repeats, STRs not counted; pieces with less than 50 % are not listed |
| **Families** | All families in the piece with their bases, as `ClusterID:bp` |
| **Ends** | `exact`, or `near` where the genomes also differ beside the piece, so that its ends are uncertain |
| **DirectRepeat** | Length of the direct repeat at the two ends of the piece (bp) |
| **TSD** | The direct repeat itself if it has 2 to 30 bases and the ends are exact: the target site duplication. The piece begins after its first copy and ends with the second |
| **Present**, **Absent**, **Unknown** | Number of genomes |
| one column per genome | `1` the genome has the piece, `0` it has the place without the piece, `?` unknown |
| `<genome>:site` | Where the genome has the piece (`seqid:start-stop`, to a few bases), or the last base before the empty place (`seqid:position`) |

A genome is what it is in the [pangenome report](#pangenome-report): an input file with all its records, or a record with `-pangroup=record`. Put all chromosomes of a genome into one file.

**How it works.** Sequences of 25 bases that occur once in each of two genomes, on either strand, show what the two have in common in the same order. Where the neighbours stand at least `sln=` farther apart in one genome, the sequence of the other is aligned with both ends of the stretch. Each piece is then looked up in all genomes.

**How to read it.**

- **Insertion or loss?** The table tells which genome has a piece, not which is the older state. A direct repeat of 4–20 bp speaks for a transposition: 5 bp are typical of LTR retrotransposons, 8 of hAT and 9–11 of Mutator elements. One of 2 or 3 bp may be due to chance. One of hundreds of bases speaks for a loss between two LTRs, which leaves a solo LTR, or for another number of units in a tandem array.
- **Unknown places.** `?` stands where a genome has a gap (more than 10 N), other sequence, or no single-copy sequence nearby. In assemblies with many gaps it is frequent.
- **Limits.** Pieces up to 200 kb are found. When two genomes have different insertions at the same place, these are found only if a third genome has none there. Two elements of one family at the same place, of about the same length, may be taken for one.

**Accuracy.** Three genomes were made from *Arabidopsis* chromosome 4 (18.6 Mb) with 511 insertions of 120–12,000 bp, which are repeats of chromosome 5 with duplicated sites of 3–15 bp. Single letters and short gaps were then changed at random:

| Divergence of the genomes | Insertions found | Both ends within 2 bp, of those found | Other rows in the table |
|---:|---:|---:|---:|
| 0 % | 99.6 % | 97 % | 0 |
| 1 % | 99.4 % | 92 % | 0 |
| 3 % | 99.2 % | 86 % | 0 |
| 6 % | 98.4 % | 75 % | 1 |
| 10 % | 97.7 % | 61 % | 2 |

No genome was given wrongly as having or lacking a piece; at most 7 of about 1500 states were unknown.

The positions of all insertions were given as repeats here, so the detection of repeats is not part of the test.

**Example.** Chromosome 10 of four rice cultivars (96 Mb in all) gives 2506 insertions, 11.6 Mb together. Of the 2086 with exact ends 410 have a direct repeat of 5 bp, by far the most frequent length. The comparison takes 4 s of a run of 15 s on a 4-core laptop (Intel Core i7-7700HQ). Two whole genomes, Nipponbare and Minghui 63 (766 Mb in all), give 18,787 insertions, 73.6 Mb together, in 5 minutes with a heap of 6 GB; the comparison itself takes 15 s.

### `-combinemask` — Mask-Based Comparative Analysis

Performs pangenome-scale comparative analysis starting from existing soft-masked files. Enables synchronized clustering and annotation across assemblies, and supports comparing different masking strategies or parameters — including masks produced by other tools.

Like `-collate`, it writes an **individual annotation table + PNG + SVG per input file**, a **combined table + SVG**, and the full **pangenome report** (see [Pangenome report](#pangenome-report)). It does not write per-file masked FASTA. See [Comparing the comparative modes](#comparing-the-comparative-modes).

```bash
java -Xms16g -Xmx32g -jar TotalRepeats.jar /path/to/sequences/ -combinemask
```

### `-homology` — Homology Masking

Masks all homologous regions (both within and between input sequences) to reveal **unique, non-shared sequence**. This inverts the usual repeat-finding question: instead of "what's repeated?", it answers "what's unique?"

There are two variants:

| | What is masked | What stays unmasked |
|---|---|---|
| `-homology` | everything that occurs at least twice in the set, repeats within one genome included | sequence that is single in the whole set |
| `-homology=between` | what at least two genomes have | everything that only one genome has, together with its own repeats |

**Use cases:**
- Single-copy sequence, for primers and probes for example: `-homology`
- Sequence of one lineage or strain only, its insertions and deletions: `-homology=between`
- Comparing human chromosomes X and Y: `-homology=between`

```bash
java -Xms16g -Xmx32g -jar TotalRepeats.jar /path/to/sequences/ -homology
java -Xms16g -Xmx32g -jar TotalRepeats.jar /path/to/sequences/ -homology=between
```

A genome of `-homology=between` is an input file with all its records. With `-pangroup=record`, and when the folder holds one file, single records are compared.

The output is one soft-masked FASTA per input file; the unmasked (upper-case) stretches are the unique sequence, and `-extunique` writes them out as FASTA records.

What to know about the result:

- **`-homology` also masks repeats within one genome**, even when no other file has them. On the five chromosomes of *Arabidopsis* it masks 17.9 % of the sequence, and `-homology=between` 13.1 %.
- **Short tandem repeats** are always masked by `-homology`, even single ones. With `-nossr` only short ones stay unmasked: a long one consists of repeated k-mers. `-homology=between` masks an STR only beside or within a shared stretch: an STR alone tells nothing of common descent.
- **Shared stretches not longer than `sln=`** (80 bp) stay unmasked, and diverged ones are masked in part. On artificial genomes 91 % of the shared sequence is masked at a divergence of 3 %, 76 % at 5 % and 18 % at 10 %; with `-amask` it is 97, 93 and 77 %.
- **Do not lower `kmer=`.** Short k-mers match by chance: with `kmer=12` nearly all of the unique sequence is masked at 3.4 Mb already.

### `imgx=` — Image Width Scaling

Controls the horizontal resolution of output images (PNG and SVG). Higher values produce wider, more detailed images suitable for zooming into specific regions.

| Value | Effect |
|---|---|
| `1` | Maximum compression — overview of entire genome |
| `10` | Default — good for most chromosome-level views |
| `20–30` | Stretched — detailed inspection of individual regions |

```bash
java -Xms16g -Xmx32g -jar TotalRepeats.jar genome.fasta imgx=20
```

### `-readmask` — Import Existing Masks

Imports pre-computed masking files (e.g., from RepeatMasker or a previous TotalRepeats run) for clustering, annotation, and visualization without re-running the masking step. Lower-case letters are read as repeat; a multi-record file is processed record by record. The repeat coverage in the report is that of the blocks, as in an ordinary run: STRs have a percentage of their own, and lower-case stretches shorter than `sln=` are left out.

```bash
java -Xms16g -Xmx32g -jar TotalRepeats.jar masked_genome.fasta -readmask
```

### `-readgff` — Import an Annotation Table for Visualization

Imports an annotation table written by TotalRepeats and regenerates the figures directly, bypassing repeat detection (useful after changing `image=` or `imgx=`).

```bash
java -jar TotalRepeats.jar annotation.gff -readgff imgx=20
```

### `-extract` — Split Multi-Entry FASTA

Splits a multi-entry FASTA file into separate files (one per sequence record). Useful for preparing input when you need per-chromosome processing.

```bash
java -jar TotalRepeats.jar multi_entry.fasta -extract
```

Each record is written to `<id>.fasta`, where `<id>` is the first word of its header. Characters that are not allowed in file names (such as the `|` of NCBI identifiers) become `_`, and a repeated identifier — or one that would name the input file itself — gets `_2`, `_3`, …, so no record overwrites another; the console lists every record whose file name differs from its identifier. `report.txt` gives each record's length and soft-masked share; a folder run writes one report for all its files.

### `-extunique` — Extract Unique Regions from a Mask

The inverse of the mask: takes a soft-masked FASTA (a `.msk` file from an earlier run, or any sequence where repeats are lowercase) and writes out the **UPPERCASE** stretches — the unique, non-repetitive sequence.

Neighbouring uppercase runs separated by no more than `gap=` bases are merged, and only runs longer than `sln=` are kept, so both parameters control the result. Runs of N are unknown sequence, so they end a region as masked bases do; up to `gap=` N in a row within a region stay in it:

```bash
java -jar TotalRepeats.jar genome.fasta.msk -extunique sln=100 gap=40
```

The output is a FASTA-like file named `<input>.report` (`<input>_N.report` per record for a multi-entry input). Each extracted region carries its coordinates in the header, 1-based and inclusive:

```
>12345-67890
ATCGATCGATCG...
```

Unlike `-homology`, which computes the masking itself, `-extunique` only reads an existing mask.

### `-maskscomp` — Compare Masking Tools

Compares masked outputs from different software tools (e.g., TotalRepeats vs. RepeatMasker). Requires a **tab-delimited** control file listing sequence/mask pairs:

```bash
java -jar TotalRepeats.jar runfiles.txt -maskscomp
```

**Example `runfiles.txt`:**

```
NC_017844.1.fasta	NC_017844.1.fasta.msk
NC_017849.1.fasta	NC_017849.1.fasta.msk
NC_017850.1.fasta	NC_017850.1.fasta.msk
```

---

## Input/Output Formats

### Input: FASTA

TotalRepeats accepts standard FASTA format or plain-text nucleotide sequences. A file with no header line is read as one sequence named after the file, provided at least 90% of its letters are nucleotide codes (so a stray text file in an input folder is not analysed as DNA); text before the first header of a FASTA file is ignored. IUPAC ambiguity codes are accepted, `U` is read as `T` and `I` as `C`. The names after `>` may be in any language: UTF-8, or else the encoding of the computer (for instance windows-1251); reports and masks are written in UTF-8. A character that is not a Latin letter inside a sequence is an error that names the line. Multi-entry FASTA files are supported: each record is analysed on its own and gets its own outputs, numbered by its position in the file — `<input>_N.gff`, `<input>_N.msk`, `<input>_N.png`, `<input>_N.svg` for record *N* (in the comparative modes, `<file>_N_.gff` and so on). A record not longer than `-sln` is skipped with a message on the console, so its number is absent from the outputs. Each individual sequence (chromosome / record) may be up to 2 GB; in the comparative modes (`-collate`, `-joint`, `-combinemask`) the *pangenome* size across all files is not limited by that cap.

The files may be compressed (`genome.fasta.gz`, also by `bgzip`): every mode reads them, and so does `-lib=`, with no need to unpack. Compression is told by the content of the file, not by its extension. Outputs carry the full name of the input (`genome.fasta.gz_1.gff`), and the results are those of the unpacked file. Do not keep both copies in an input folder: they would be analysed as two different files.

```
>sequence_id Optional description
ATCGATCGATCGATCGATCGATCG...
```

### Output Overview

| Output File | Format | Description |
|---|---|---|
| **Repeat annotations** | Tab-delimited table (`.gff`) | Coordinates, classification, strand and family assignment for every repeat block |
| **Family table** | Tab-delimited table (`.families.tsv`) | One row per family: copies, total length, share of the sequence, lengths, tandem unit (see [Repeat Family Table](#repeat-family-table)) |
| **Age of the repeats** *(with `-landscape`)* | TSV, SVG | Divergence of the copies by family, and the bases by divergence (`.divergence.tsv`, `.landscape.tsv`, `.landscape.svg`) |
| **Files for browsers** *(with `-gff3`, `-bed`)* | GFF3, BED | The same repeat blocks for IGV, JBrowse, UCSC and bedtools |
| **Density of repeats** *(with `-density`)* | bedGraph | Percentage of each window along the sequences that is repeats (`.density.bedgraph`); with `-density=100k/10` also that of the STRs and of each of the largest families |
| **Microsatellites** *(with `-microsat`)* | TSV | Motif, number of units, place and purity of every microsatellite of an input file, and the repeat block beside it (`.microsat.tsv`); in comparative runs also its units and place in every genome (`_alleles.tsv`) |
| **Masked genome** | FASTA (`.msk`) | Soft-masked sequence (repeats in lowercase), 70 columns per line; the header records the % repeat coverage |
| **Repeat landscape** | PNG / SVG | Vector and raster visualization of repeat distribution: the all-repeat track, the STR and UCRP tracks, and one row per family with forward copies in blue and reverse-complement copies in red |
| **Family alignments** *(with `-msa`)* | Aligned FASTA + consensus FASTA | One multiple alignment per family (`_msa/family_<ClusterID>.fasta`) and one consensus per family (`.consensus.fasta`) |
| **Summary statistics** | Console and table headers | Genome-wide repeat content, STR content, gap (N) content, masking and total run time, release identifier |
| **Per-file reports** *(comparative modes)* | Annotation table / PNG / SVG | Individual annotation and images for each input file, alongside the combined output |
| **Pangenome report** *(comparative modes)* | Text + TSV + Newick + SVG | Core / soft-core / shell / cloud classification, rarefaction and Heaps' law openness, genome distances with a UPGMA tree, presence patterns, copy-number variation, copy-number and bp matrices, and a four-panel figure (see [Pangenome report](#pangenome-report)) |
| **Insertions** *(comparative modes with `-insertions`)* | TSV | Every repeat that one genome has and another lacks: exact ends, family, target site duplication, and which genomes have it (`_insertions.tsv`) |

### Repeat Annotation Table

Repeat annotations are written as a tab-delimited table with a header line. The layout is GFF3-*like* but is **not** [GFF3](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md)-conformant: the columns carry TotalRepeats-specific fields rather than GFF3's `source`, `type`, `score` and `attributes`, and no `##gff-version 3` pragma is written. For software that reads GFF3 there is the option [`-gff3`](#-gff3-and--bed--files-for-genome-browsers). The file extension remains `.gff` for compatibility with existing workflows.

Comment lines (`#`) at the top record the release, `kmer`, the minimum block length, the sequence length, the repeat / STR / gap percentages and the run time, followed by the column header line.

| Column | Field | Description |
|---|---|---|
| 1 | **Seqid** | Sequence identifier (the first word of the FASTA header) |
| 2 | **Repeat** | Repeat class: `STR` (short tandem / low-complexity), `UCRP` (unclustered dispersed repeat), `CRP` (member of a clustered family), or `<n>:<name>` for a family matched to entry *n* of the `-lib=` library |
| 3 | **ClusterID** | Family identifier: `1` is the STR row, `2` the UCRP row, `3` and above are families |
| 4 | **Start** | Start position (1-based) |
| 5 | **Stop** | End position (1-based, inclusive) |
| 6 | **Length** | Repeat block length (bp) |
| 7 | **Strand** | `+` (forward) or `-` (reverse complement of the family seed); always `+` for STR and UCRP |
| 8 | **Phase** | Always empty (kept for the GFF-like column layout) |
| 9 | **Sequence** | Only with `-seqshow`: the block sequence from Start to Stop, reverse-complemented for `-` strand copies, with `flanks=` bases of flanking sequence in upper case on either side (flanks stop at the record boundary) |

Rows have eight tab-separated fields without `-seqshow` and nine with it; the sequence, when present, is always the last field.

### Repeat Family Table

`<input>_N.families.tsv` is written next to the annotation table and has one row per family. The comparative modes `-collate`, `-joint` and `-combinemask` write one table for all files, `<report>.families.tsv`; the copies in each genome are in the matrix `<report>_pangenome.tsv`. The first line is the header, the decimal separator is always a point, and `-` means none.

| Column | Description |
|---|---|
| **ClusterID**, **Repeat** | As in the annotation table: `1` is all STR blocks, `2` all UCRP blocks, `3` and above are families |
| **Copies** | Number of blocks |
| **TotalBp**, **PercentOfSequence** | Their total length and its share of the sequence without gaps (N) |
| **MeanLength**, **MedianLength**, **LongestLength** | Lengths of the blocks |
| **TandemBp**, **TandemPercent** | Length of the blocks that are tandem arrays, and their share of the family |
| **UnitLength** | Length of the tandem unit (bp) |
| **UnitCopies** | `TandemBp / UnitLength`: the units in all arrays together |
| **HigherOrderLength** | Length of the higher-order repeat, made of several units that differ from each other |

The unit is found without alignment, from the distances at which 9-mers recur within a block. An array is a block at least two units long, so an element with two terminal repeats is not taken for one. Units longer than 12,000 bp are not looked for. On human chromosome 22 (GRCh38) the largest tandem family is the alpha satellite: unit 171 bp, higher-order repeat 1364 bp (8 units).

- **A family can be tandem in part.** Read `TandemPercent` before `UnitLength`: only a few blocks of a dispersed repeat may stand in tandem. The line on the console counts a family as tandem when at least half of its length is.
- **The UCRP row.** Each unclustered block is looked at alone; they have no common unit, so only the length of the arrays is given.
- **Diverged arrays.** In simulation, units of 48 to 5000 bp were found in every array whose units each differ from their ancestor by 10 %; at 15 % in 90–100 % of the arrays with units of 48–700 bp; at 20 % most arrays are missed.

---

## Example Workflows

### Basic Repeat Analysis

<details>
<summary><strong>Windows</strong></summary>

```bash
# Single file
java -jar C:\TotalRepeats\TotalRepeats.jar C:\Genomes\NC_014637.fasta

# Custom k-mer and minimum length
java -jar C:\TotalRepeats\TotalRepeats.jar C:\Genomes\ kmer=16 sln=30

# Extract repeat sequences with 100 bp flanking regions
java -jar C:\TotalRepeats\TotalRepeats.jar C:\Genomes\NC_014637.fasta -seqshow flanks=100
```

</details>

<details>
<summary><strong>Linux / macOS</strong></summary>

```bash
# Single file
java -jar TotalRepeats.jar /data/genomes/NC_014637.fasta

# Custom k-mer and minimum length
java -jar TotalRepeats.jar /data/genomes/ kmer=16 sln=30

# Extract repeat sequences with 100 bp flanking regions
java -jar TotalRepeats.jar /data/genomes/NC_014637.fasta -seqshow flanks=100
```

</details>

### Large Genome Analysis

```bash
# *Homo sapiens* T2T-CHM13v2.0 assembly with Repbase annotation
java -Xms16g -Xmx32g -jar TotalRepeats.jar /data/genomes/T2T-CHM13v2.0/ \
    -lib=/data/libraries/humsub.ref -out=/report/

# *Sarcophilus harrisii* (Tasmanian devil) assembly
java -Xms16g -Xmx64g -jar TotalRepeats.jar /data/genomes/Sarcophilus_harrisii/ -out=/report/

# *Pleurodeles waltl* (Iberian ribbed newt), ~20 Gb assembly — stretched image output
java -Xms16g -Xmx64g -jar TotalRepeats.jar /data/genomes/Pleurodeles_waltl/ imgx=20
```

### Comparative Genomics

```bash
# All chromosomes or contigs of one genome in one file, searched together
java -Xms16g -Xmx32g -jar TotalRepeats.jar /data/genomes/assembly.fasta -joint

# Compare bacterial strains — per-file detection, then joint clustering and the pangenome report
java -Xms16g -Xmx32g -jar TotalRepeats.jar /data/genomes/Shigella/ -collate

# Compare bacterial strains — one shared k-mer table over all strains, then joint clustering
java -Xms16g -Xmx32g -jar TotalRepeats.jar /data/genomes/Shigella/ -joint

# The same, and list the repeats that some strains have and others lack at the same place
java -Xms16g -Xmx32g -jar TotalRepeats.jar /data/genomes/Shigella/ -joint -insertions

# Compare bacterial strains — start from existing masks, then joint clustering (no per-file masked FASTA)
java -Xms16g -Xmx32g -jar TotalRepeats.jar /data/genomes/Shigella/ -combinemask

# Identify unique regions between related *Pyricularia oryzae* isolates
java -Xms16g -Xmx32g -jar TotalRepeats.jar /data/genomes/Pyricularia_oryzae/ -homology
```

### Benchmarking Against Other Tools

```bash
# Compare TotalRepeats masking vs. RepeatMasker output
java -jar TotalRepeats.jar comparison_list.txt -maskscomp
```

---

## Troubleshooting

### Exit status

The program exits with `0` when everything asked for was done, and with `1` when the input, the library or the output folder cannot be used, a file cannot be read or processed, or no sequence is found. After a problem with the library, the output folder or one file of a folder, the rest of the run is still completed. A stray file without sequences in an input folder is skipped and is not an error.

### No input file (usage is printed instead of results)

If you launch TotalRepeats with no arguments, with an explicit help flag, or with a first argument that is not an existing file or folder, the program prints the usage guide and exits without analysing anything:

```bash
# Explicit help request — prints usage and exits
java -jar TotalRepeats.jar --help

# Missing input (options only) — prints usage
java -jar TotalRepeats.jar -kmer=18 -seqshow

# Wrong path — prints "input file or folder not found" + usage
java -jar TotalRepeats.jar /no/such/genome.fasta
```

Make sure the **input file or folder is the first argument**, before any options:

```bash
java -jar TotalRepeats.jar genome.fasta -kmer=18 -seqshow   # correct
```

The recognised help flags are listed under [Basic Syntax](#basic-syntax).

### Java version errors

Ensure Java 26 or higher is installed and active:

```bash
java -version
```

If multiple Java versions are installed, set `JAVA_HOME` explicitly:

```bash
export JAVA_HOME=/path/to/jdk-26
export PATH="$JAVA_HOME/bin:$PATH"
```

### `OutOfMemoryError`

Increase heap allocation according to the [Memory Configuration](#memory-configuration) table:

```bash
java -Xms16g -Xmx64g -jar TotalRepeats.jar genome.fasta
```

> **Tip:** If your machine has limited RAM, try `-maskonly` to skip clustering — the masking step uses significantly less memory.

> **`Requested string length exceeds VM limit` in a comparative run:** this specific error came from the comparative code of releases before 4.0 (`-collate`/`-joint`/`-combinemask`) building a single string of the whole concatenation, which Java caps at ~2.1 GB. It is resolved — these modes now concatenate virtually and use 64-bit coordinates. If you still hit a plain `OutOfMemoryError` (heap), raise `-Xmx` per the table above.

### No repeats detected

- **Check k-mer size:** For small genomes or short repeats, reduce `kmer` (e.g., `kmer=12`).
- **Lower minimum length:** Reduce `sln` (e.g., `sln=30`) to capture shorter elements.
- **Verify input:** Ensure the FASTA file contains valid nucleotide sequence.

### Output images are too small or too compressed

Increase the image scaling factor:

```bash
java -jar TotalRepeats.jar genome.fasta imgx=30
```

Or specify exact dimensions:

```bash
java -jar TotalRepeats.jar genome.fasta image=4000x2000
```

### Slow clustering on large genomes

Clustering is multithreaded by default and already uses all available CPU cores — first make sure you have **not** passed `-normal`, which forces the slower single-threaded path:

```bash
# Multithreaded by default — do NOT add -normal
java -Xms16g -Xmx32g -jar TotalRepeats.jar genome.fasta
```

To cap the worker-thread count (e.g. on a shared node) while keeping multithreading, add `-Djava.util.concurrent.ForkJoinPool.common.parallelism=N` before `-jar`. Multithreaded clustering is deterministic, so the thread count changes only the runtime, not the output.

---

## FAQ

**Q: Does TotalRepeats require a pre-built repeat library?**
No. TotalRepeats performs *de novo* detection using k-mer analysis — no external library is needed. However, you can optionally provide a library (Repbase, Dfam, or custom) via `-lib=` to name the detected repeat families and, with `-sensitive`, to find more copies.

**Q: What organisms does TotalRepeats support?**
Any organism with a DNA sequence. TotalRepeats operates on nucleotide sequence alone and makes no taxon-specific assumptions; it has been applied to viral, bacterial, fungal, plant, and animal genomes.

**Q: How does TotalRepeats compare to RepeatMasker?**
RepeatMasker relies on a curated library (Repbase/Dfam) and performs homology-based detection — it can only find repeats represented in its database. TotalRepeats detects repeats *de novo*, without prior annotation, although sensitivity falls as copies diverge: under simulation, detection at `kmer=19` recovered few copies beyond ~19% substitution (see [Benchmark](#benchmark-sensitivity-and-speed-on-simulated-genomes)). The approaches are complementary: *de novo* detection for discovery, library-based search for classification. The `-maskscomp` option lets you compare their outputs directly, and `-readmask` lets TotalRepeats cluster and draw a mask produced by RepeatMasker.

**Q: What is the difference between TotalRepeats and a de novo pipeline such as RepeatModeler?**
A *de novo* pipeline chains several programs (k-mer or alignment-based discovery, consensus building, classification, masking) each with its own installation and parameters. TotalRepeats performs discovery, STR detection, family clustering, strand assignment, masking, optional naming, figures and the pangenome comparison in one dependency-free program, by default without any alignment in discovery or clustering (`-msa` optionally aligns the finished families and writes their consensus sequences), and its clustering threshold is calibrated from the data rather than fixed.

**Q: Can I process multiple genomes at once?**
Yes. Point TotalRepeats at a directory containing FASTA files, and it will process all of them. Add `-collate` (or `-joint` / `-combinemask`) for synchronized cross-genome repeat clustering — each of these produces a per-file report and image for every input, a combined report and image, and a pangenome report (core / accessory / unique and core / soft-core / shell / cloud families, rarefaction curves with Heaps' law, genome distances and a UPGMA tree, presence patterns, copy-number variation, matrices and a figure). Each input file counts as one genome; `-pangroup=record` compares FASTA records instead. See [Comparing the comparative modes](#comparing-the-comparative-modes) and [Pangenome report](#pangenome-report).

**Q: What is the maximum genome size TotalRepeats can handle?**
TotalRepeats has been tested on genomes exceeding 20 Gb (e.g., *Pleurodeles waltl*). A single sequence (one FASTA record) is capped at 2 GB by Java's array/`String` limit, but in the comparative modes the *combined* size across files is not — those modes concatenate virtually and use 64-bit coordinates. The practical limiting factor is available RAM, so allocate sufficient heap via `-Xms` / `-Xmx`.

**Q: Are the results reproducible?**
Yes. Given the same input and parameters, every mode writes byte-identical output on every run and on any number of threads: the parallel clustering is deterministic by construction, pangenome rarefaction is computed exactly rather than by random permutation, and the two steps that draw at random, the calibration of the chance floor and the bootstrap of the genome tree, start from fixed seeds. The release identifier is written into every annotation table, so the version behind any result can be recovered from the output itself.

**Q: Can I import results from other tools?**
Yes. Use `-readmask` to import masked FASTA files from RepeatMasker or other tools, and `-readgff` to redraw figures from an annotation table written by TotalRepeats.

**Q: What does the `-normal` flag do exactly?**
By default, clustering is multithreaded — the pairwise comparison step runs across all CPU cores, reducing wall-clock clustering time on genomes with many repeat families (measured timings: see [Benchmark](#benchmark-sensitivity-and-speed-on-simulated-genomes)). Passing `-normal` turns that off and runs the clustering on a single thread: slower, but useful for debugging or when you want the single-threaded code path. If you want to keep multithreading but only limit the number of worker threads, add `-Djava.util.concurrent.ForkJoinPool.common.parallelism=N` before `-jar` instead (see [Multithreaded Clustering](#multithreaded-clustering)). The multithreaded path is deterministic: repeated runs produce identical cluster assignments and `ClusterID`s regardless of thread count.

---

## Release notes

**4.13.0** — The share of repeats along the sequences is written for genome browsers, and genomes of thousands of contigs are analysed faster. Runs without the new option give the results of 4.12.0.

- *Density of repeats (`-density`).* A bedGraph file per input file gives the percentage of repeats in windows of 100 kb, or of another length. `-density=100k/10` adds a file for the STRs and one for each of the 10 families with most bases; in a comparison of genomes they are the same families in all of them. See [`-density`](#-density--share-of-repeats-along-the-sequences).
- *Figures of many contigs.* The blank rows of a PNG figure are neither drawn nor put through the compressor. A complete run with `-joint` on *Arabidopsis* cut into 1940 contigs takes 13 s instead of 25 s. Runs on whole chromosomes take the same time as before.
- *What is the same.* All 4366 files of 34 runs in different modes, on *Arabidopsis* and rice sequences, are those of 4.12.0, but for the version and the times in the reports. The PNG figures are the same pixel by pixel; those of contigs are up to a tenth smaller.

**4.12.0** — Genomes can be compared place by place: which repeats one has and another lacks, and how many units a microsatellite has in each. There is a table of the microsatellites, and `-joint` also works on one file with many sequences. Runs without the new options give the results of 4.11.5.

- *Insertions (`-insertions`).* With `-joint`, `-collate` or `-combinemask`, a table lists every repeat that one genome has where another has nothing, with its exact ends and its target site duplication, and the state and place in every genome. In genomes made from *Arabidopsis* chromosome 4 that differ in 1 to 10 % of their letters, 99.4 to 97.7 % of the insertions are found. Two whole rice genomes give 18,787. See [`-insertions`](#-insertions--repeats-that-another-genome-lacks).
- *Microsatellites (`-microsat`).* A table per input file gives motif, number of units, place and purity of every tandem repeat with a unit of 1–6 bp, and the repeat within 100 bp of it, if there is one. The search takes less than a second for human chromosome 1. See [`-microsat`](#-microsat--table-of-microsatellites).
- *Polymorphic microsatellites.* In a comparison of genomes `-microsat` also gives the number of units of every locus in each genome. On chromosome 10 of four rice cultivars 1421 of the 2695 loci with units of 2–6 bp that all four have differ in length. See [Microsatellites in several genomes](#microsatellites-in-several-genomes).
- *`-joint` on one file.* All sequences of a file are searched together, so that repeats with a single copy on each chromosome or contig are found: 17.9 % of *Arabidopsis* instead of 12.4 %, and as much if the genome is cut into 1940 contigs, where an ordinary run finds 5.4 %. **Before, `-joint` had no effect on a file;** a script that passes it gets other results and file names now. See [`-joint` with one file of many sequences](#-joint-with-one-file-of-many-sequences).
- *What is the same.* All 2481 files of 28 runs in different modes, on *Arabidopsis* and rice sequences, are those of 4.11.5, but for the version and the times in the reports.

**4.11.5** — Sequences rich in long repeats are analysed faster, and so are their divergence (`-landscape`) and their alignments (`-msa`). All results are those of 4.11.4.

- *Clustering.* A long block is compared with its container 32 letters at a time where k-mers stand side by side in both, and the k-mer index is built about 2.6 times as fast on maize, without a table of the distinct k-mers of each block. A complete default run on maize chromosome 1 (307 Mb) takes 19 s instead of 26 s. Human chromosomes gain little, short sequences nothing.
- *`-landscape` and `-msa`.* The best alignment of two copies is calculated by antidiagonals, without the parts that cannot reach the best score. A complete run with `-landscape` on maize chromosome 10 (151 Mb) takes 30 s instead of 48 s, and one with `-msa` on human chromosome 22 takes 10 s instead of 16 s.
- *How this was measured.* Both releases ran in turn on one computer (see [Measured runtimes](#measured-runtimes)). All files of 29 runs in different modes, on maize, human, *Arabidopsis* and virus sequences, are the same with both releases, but for the version and the times in the reports.

**4.11.4** — Runs take about two thirds of the time, on human chromosome 1 half of it. All results are those of 4.11.3; the sequence name in the PNG figures of very long sequences is no longer cut off.

- *Repeat detection.* The k-mers that are counted take half the memory and fit better in the processor cache, the STRs are looked for at the same time, and the masks are written while the run goes on.
- *Clustering.* The k-mer index is built and searched by all threads in the order in which it stands in memory, a block that leaves it no longer moves the others, and long tandem arrays are compared about three times faster. The stage takes about half the time on human chromosome 1.
- *Figures.* The PNG and the SVG figure are made at the same time, and the PNG is drawn in tiles that fit in the cache.
- *Correction.* In the PNG figures of very long sequences, such as human chromosomes 1 and 9, releases 4.11.1 to 4.11.3 cut off the top of the sequence name. The repeats in these figures were drawn correctly.
- *How this was measured.* Both releases ran in turn on one computer (see [Measured runtimes](#measured-runtimes)). All files of 34 runs in different modes, on human, *Arabidopsis*, *Puccinia* and virus sequences and on 1798 contigs, are the same with both releases, but for the version, the times in the reports and the corrected names.

**4.11.3** — Long chromosomes and `-landscape` are faster. All results are those of 4.11.2.

- *Repeat detection.* A k-mer is marked as repeated where it was counted and no longer looked up in a table, a FASTA file is read in less than half the time, and the blocks and the masks of long sequences are made by all threads. A complete default run on human chromosome 1 (249 Mb) takes 23 s instead of 34 s.
- *`-landscape`.* Each thread takes the next free family or copy, and the longest copy of a family is no longer aligned to itself where the result is certain beforehand. The measurement takes 10 s instead of 25 s on human chromosome 22, and the complete run 18 s instead of 33 s.
- *How this was measured.* Both releases ran in turn on one computer (see [Measured runtimes](#measured-runtimes)). All files of 21 runs on human, *Arabidopsis*, *Drosophila*, *Nomada* and *Puccinia* sequences, in different modes, are the same with both releases, but for the times in the reports.

**4.11.2** — The search of `-sensitive` is faster. All results are those of 4.11.1.

- *`-sensitive`.* The extensions of the seeds, without and with gaps, are calculated many at a time, and the index of the consensuses is made by all threads from sorted parts. The search takes 22 s instead of 32 s on human chromosome 22 and 9 s instead of 12 s on *Arabidopsis* chromosome 3.
- *`-sensitive` with `-lib=` on many short records.* A run over 60 contigs of *Drosophila melanogaster* (3.4 Mb) with `drorep.ref` of Repbase takes 14 s instead of 32 s.
- *How this was measured.* Both releases ran on one computer (Intel Core i5-4570), on which 4.11.1 is slower than in the times given for it below; those are from another computer. All files of 14 runs on human, *Arabidopsis*, *Drosophila* and *Puccinia* sequences, in different modes, are the same with both releases, but for the times in the reports.

**4.11.1** — Genomes of thousands of contigs are analysed about three times faster, and FASTA files with names in any alphabet are read. All results are those of 4.11.0.

- *Thousands of contigs.* The figures and tables of short records are written on all processor cores while the run goes on, and the pangenome analysis compares only the contigs that have a family in common. `-joint` on the assembly of *Drosophila eugracilis* (2158 contigs, 165 Mb) takes 42 s instead of 131 s and needs less memory (see [Measured runtimes](#measured-runtimes)).
- *`-sensitive`.* The search for old copies is faster, most of all with many records: 153 s instead of 453 s on that assembly, 8 s instead of 10 s on *Arabidopsis* chromosome 3, 23 s instead of 25 s on human chromosome 22.
- *Names in any alphabet.* A FASTA file whose names are not Latin, in UTF-8 or in the encoding of the system (for instance windows-1251), is read in all modes; reports and masks are written in UTF-8. Such a file used to stop the run.

**4.11.0** — `-split` finds more borders and makes fewer false cuts, and the copies of a family vote on its library name. Runs without `-split` and without `-lib=` give the results of 4.10.0.

- *`-split`.* Borders between elements with a similar number of copies are now looked for in the members of the families; of those between an L1 and an LTR element 39 % are cut, more than half are still missed. The exact place of a cut comes from other copies, and pieces of an old copy that was cut in error are joined again. The share of mobile elements in mixed families falls to 3.6 % on human chromosome 22 (5.8 % in 4.10.0) and to 2.4 % on chromosome 20 (4.3 %). Runs with the option take longer: 13 s instead of 8 s without it on chromosome 22 (see [`-split`](#-split--separating-composite-blocks)).
- *Names of the library.* A family was named after its longest copy that is like any entry, even if all others were like another one. Now each copy votes with its bases, and a family of which less than 2 % is like any entry gets no name. On human chromosome 21, 89 % of the named bases of mobile elements have the family that RepeatMasker gives them, instead of 77 %. Names in tables made with `-lib=` by earlier releases can differ; blocks and masks of default runs stay the same.
- *`-sensitive` with `-lib=`.* The library element most like the consensus of a family now names it even if it had another name.
- *Families with a single block.* With `-split`, a family that is left with one block is counted among the unclustered repeats, unless the library names it.

**4.10.0** — Composite families can be separated, a library can be searched for, and the search for old copies is faster. Runs without `-split`, and without `-sensitive` together with `-lib=`, give the results of 4.9.0.

- *`-split`.* A repeat block in which different elements stand side by side is cut where one ends and the other begins, and each piece comes into its own family. On human chromosome 20 the share of mobile elements in mixed families falls from 30 to 4 %; masks and coverage stay the same (see [`-split`](#-split--separating-composite-blocks)).
- *`-sensitive` with `-lib=`* also looks for the elements of the library, so that families with a single or only old copies are found too. The coverage of human chromosome 22 rises from 40.6 to 46.5 % (see [`-sensitive` with a library](#-sensitive-with-a-library)).
- *Speed.* The search of `-sensitive` takes 25 s instead of 39 s on human chromosome 22 and 10 s instead of 17 s on *Arabidopsis* chromosome 3. The alignments of `-msa` on the latter take 2 s instead of 12 s, the distances of `-landscape` 3 s instead of 7 s. The results are the same.
- *Names of the library.* A tab in a name, as in the files of Repbase, shifted the columns of the annotation table and of the table of the families. It is now written as a space. Tables made with such a library by earlier releases should be made again.
- *Documentation.* `-sensitive` is compared with the annotation of RepeatMasker and Ensembl.

**4.9.0** — A search for old copies, the age of the repeats, a table of the families, files for genome browsers, compressed input, and masking of only what genomes share. The blocks, families and masks of a run without the new options are those of 4.8.2; percentages in some reports and the files of `-extunique` have changed.

- *`-sensitive`.* After clustering, the sequence is searched with the consensuses of the families, and the old copies found are added to the families, the mask and the reports. The coverage of human chromosome 22 rises from 33.2 to 40.6 % (see [`-sensitive`](#-sensitive--finding-old-copies)).
- *`-landscape`.* The divergence of the copies of every family from its consensus, as two tables and a figure.
- *Table of the families.* Every run that clusters writes `.families.tsv`: copies, length, share of the sequence and length of the tandem unit of every family.
- *`-gff3` and `-bed`.* The repeat blocks for IGV, JBrowse, UCSC and bedtools.
- *Compressed files.* All modes and `-lib=` read `.gz`.
- *`-homology=between`.* Only what other files have too is masked; the repeats of one genome stay unmasked.
- *Percentages.* The combined report of `-collate` and `-combinemask` counts them over all files, not over the last one. The coverage of `-readmask` and `-combinemask` leaves out the STRs, as in an ordinary run. `-homology` no longer cuts them to whole numbers. Ambiguity codes are gaps also in the percentages of the single files of `-homology` and `-joint`.
- *`-extunique`* no longer passes runs of N off as unique sequence, and its `gap=` is exact: it used to join stretches at most `gap − 2` bases apart.
- *System language.* Numbers are written with a decimal point, and options are recognised, in every system language.
- *Warnings.* The program says so when a mode for folders is given a single file, and when `-lib` has no effect.

**4.8.2** — Corrects the labels of PNG figures; large `-joint` runs are faster. The tables and masks are those of 4.8.1.

- *Labels of the figures.* Release 4.8.1 now and then drew some labels of a PNG figure as empty boxes, because several threads were the first to use the font at the same time. The tables, masks and SVG figures were not affected. A damaged figure can be drawn again from its table with `-readgff`.
- *Clustering.* The shared k-mers of the blocks are counted in portions that fit in the processor cache. `-joint` on human chromosomes 13–22 (798 Mb) takes 143 s instead of 204 s. Small inputs take as long as before.

**4.8.1** — Runs with `-joint` on human chromosomes are 1.6 to 2.3 times faster, and figures are drawn on all processor cores. The results are those of 4.8.0.

- *Masks of `-joint`* are written in large pieces instead of line by line. On human chromosomes 19, 20 and 22 (174 Mb) that takes 0.5 s instead of 21 s, and the complete run 20 s instead of 45 s.
- *Figures.* A PNG figure is drawn and compressed on all cores: about 1 s instead of 3.3 s for a human chromosome. The pixels are the same, but the files are encoded differently, so their checksums differ.
- *Masking time in the reports.* The reports of `-joint` said 0 seconds, and all reports of `-collate` gave the time of the last file. Now each file has its own time, and the combined report has the time of all files.
- FASTA files are read faster.

**4.8.0** — Large comparative runs are up to 2.5 times faster and need up to 44 % less memory. The results are those of 4.7.0.

- *Clustering.* The time grew much faster than the number of repeat blocks. Now many family seeds are compared at a time on all processor cores, most pairs of blocks are decided without reading their sequence, and a comparison no longer costs more when the seed is long. `-joint` on human chromosomes 13–22 (798 Mb, 960,000 blocks) takes 325 s instead of 818 s.
- *Memory.* The k-mer index takes half the memory, and the short tandem repeats no longer take a byte per base. The same run holds at most 2.6 GB instead of 4.6 GB and completes with `-Xmx2300m`.
- *`-maskonly`* now also works with `-collate` and `-joint`, which ignored it without notice and ran in full. With `-joint` the files are masked by their shared k-mer table.
- Short sequences and small sets of genomes take as long as before.

**4.7.0** — Repeats are found on all processor cores and in about half the memory. The results are those of 4.6.1, with one exception given below.

- *Repeat detection.* The k-mers are dealt into thousands of parts that each fit in the processor cache, and the parts are counted in parallel. The STR scan uses all cores too. Masking a chromosome of 180–200 Mb takes about half the time: 28 s instead of 48 s for human chromosome 3, 16 s instead of 34 s for a maize chromosome.
- *Memory.* Human chromosome 3 holds at most 1.4 GB instead of 2.9 GB. When the heap is small, the k-mers are counted in several passes with the same result: the chromosome is masked with `-Xmx1100m`.
- *Very large inputs.* With more than 805 million distinct k-mers the old table was full and dropped k-mers seen once, so repeats could be missed. Now all are counted, and such inputs may give more repeats. This case has not been compared with 4.6.1.
- Genomes of about 1 Mb take 0.1 s longer.

**4.6.1** — Faster clustering; families, masks and all other results are those of 4.6.0.

- *Tandem arrays.* The comparison of two long arrays stops as soon as it is decided, and the longest arrays are taken first, each by the next free thread. On *Nomada hirtipes* chromosome 10 clustering takes 1.6 s instead of 2.8 s and a complete run 7.1 s instead of 8.7 s (medians of five, both releases measured in turn). Genomes without long arrays take as long as before.
- *K-mer index.* A k-mer is found in about half the time, and the k-mers of a block are no longer sorted for it. The heap needed is the same.

**4.6.0** — The default measure also gathers diverged copies. Its families differ from 4.5.0; the families of `-contain` and all masks are the same.

- *Default measure.* `-vector` groups the blocks by the k-mers they share and by their order, as `-contain` does since 4.5.0, and gives the same families. The 4-mer composition is compared only when the blocks hold more than 2.1 billion k-mers. On seven genomes 72–95 % of the blocks are in families instead of 46–95 %, and an alignment confirms 94–99 % of the pairs instead of 80–100 %.
- *Library names* (`-lib`) are given by the same rule.
- *Tandem arrays.* With `-contain`, long arrays are compared without sorting their matches: on *Nomada hirtipes* chromosome 10 clustering takes 2.6 s instead of 17 s in 4.5.0.
- *`-normal`* again keeps the clustering on one thread, also with `-contain`.

**4.5.0** — `-contain` gathers diverged copies. Its families differ from 4.4.1; the results of the default measure and all masks are the same.

- *Diverged copies.* A block also joins a family when the k-mers it still shares with the seed stand in the same order over at least half of its length. On the simulated genomes with 6–11 % divergence it finds 66–99 % of the related block pairs instead of 1–2 %, without mixing families. On chromosome 4 of *Arabidopsis thaliana* 88 % of the blocks are in families instead of 66 %.
- *With `-amask`* the same chromosome has 88 % of its blocks in families instead of 26 %; the warning against this combination is gone.
- *Library names* (`-lib`) are given by the same rule, so diverged families are named as well.
- *Speed* is practically unchanged on most genomes, but long tandem arrays are slow: clustering *Nomada hirtipes* chromosome 10 takes 17 s instead of 1.1 s. Corrected in 4.6.0.

**4.4.1** — Corrects `-amask`. Results without this option are the same as in 4.4.0.

- *Diverged copies.* A match is extended to both sides of the shared k-mer, not only to the right, and a copy is no longer left out because its partner is already masked. On the simulated genomes, copies that differ from each other by about 14 % are masked to 99.8 % (98.0 % before, 48.5 % without `-amask`), and 95 % of the pairs of related copies fall into one family with `-vector` (81 % before, 6 % without `-amask`).
- *Block rules.* `-gap` applies to `-amask`, STRs are no longer reported a second time as repeats, and blocks run about 1 bp past a repeat instead of 3.
- *Statistics.* Gap bases are counted exactly, and the coverage in the header of the masked file is the one printed.
- *Comparative modes.* `-amask` works with `-collate`, `-joint` and `-homology`, where it was ignored without notice.
- *Speed.* *Arabidopsis thaliana* chromosome 4 is masked in 5 s; `-amask` is no longer for small inputs only.
- *Warnings* for `-amask` in a mode that does not mask, and together with `-contain`.

**4.4.0** — Faster, and with a fuller pangenome report. The annotation tables, masks and families are the same as in 4.3.0.

- *Speed.* On a 4-core laptop chromosome 4 of *Arabidopsis thaliana* takes 10 s instead of 59 s, and a `-joint` run of eight files (40 Mb) 28 s instead of 125 s. With `-contain` the same runs take 6 s instead of 27 s and 26 s instead of 178 s.
- *Clustering.* `-contain` keeps the k-mers of all blocks in one sorted index and compares a seed only with the blocks that share a k-mer with it. `-vector` drops a pair as soon as it can no longer reach the chance floor.
- *Memory.* The k-mer table is reduced once the unique k-mers are dropped, and PNG figures are drawn in strips instead of as one image.
- *Pangenome report.* It adds the [genomic fluidity](#pangenome-report) of the set, the Chao2 estimate of the number of families, and bootstrap support for the genome tree: in the summary, on the figure and as node labels of the Newick file. A Newick reader that does not expect node labels may need to be told to ignore them.
- *PNG files* have the same pixels as before but are encoded differently, so their checksums differ.
- *Benchmark.* The run times and the scores on simulated genomes were measured again, and `tools/SimulatedRepeats.java` generates the genomes and scores a table. The conditions are now named by their real divergence.

**4.3.0** — Corrections that change the results: coordinates, masks and families differ from 4.2.0, so do not mix tables of the two releases.

- *Block ends.* A repeat block ends at its last repeated base; it used to run `kmer − 1` bases further (18 bp by default). The same is corrected in `-amask`.
- *`gap=` takes effect.* Runs of repeated k-mers at most `gap` bases apart now form one block, as documented (default `2 × kmer`); the option was ignored before. Repeats are less fragmented: on the five chromosomes of *Arabidopsis thaliana*, analysed one by one with default parameters, there were 29% fewer blocks and 25% fewer families, at the same run time.
- *`-readmask` and `-combinemask`* recover the blocks and families of the run that wrote the mask, given the same parameters.
- *`-readgff`* redraws the figure correctly; every block was drawn at the left edge.
- *`-lib=`* names a family after the best matching entry instead of the first acceptable one.
- *Combined runs.* A file without sequences in the input folder no longer shifts the names of the output files.
- *Figures.* The number beside a family row is its `ClusterID`; it was one too low.
- *[Exit status](#exit-status)* is `1` after an error; it was always `0`.
- *Java 26* or later is required.

**4.2.0** — New option `-msa`: the copies of every repeat family are aligned to the family seed and written as one aligned FASTA per family, together with a consensus sequence for each. Off by default; all other outputs are unchanged.

**4.1.3** — Consistent annotation table and documentation revised for review. The table written with `-seqshow` now carries the sequence in its own ninth column, after the (empty) `Phase` column, so the data rows match the header. `--help` was rewritten: every mode and option is described, `-version` is listed and the examples match the current modes. The documentation (README, overview, workflow figure, plain-text readme, Word run guide) was brought in line with the code and extended with measured runtimes; the Word guide is now generated from the README with `tools/md2docx.py`. Repeat detection, masking, clustering and the comparative modes are unchanged from 4.1.0.

**4.1.2** — Multi-record FASTA files, record by record. Records shorter than the k-mer, empty records and all-gap records no longer crash the comparative modes or report `NaN`; text before the first header is ignored; a header-less nucleotide sequence is read as one record; `-extract` writes valid, distinct file names and never overwrites its input; `-joint` / `-homology` name their masks after the record, as `-collate` does. Repeat detection, masking and clustering are unchanged from 4.1.0.

**4.1.1** — Every record of a multi-entry FASTA gets its own outputs — `<input>_N.gff`, `_N.msk`, `_N.png`, `_N.svg` — with its own name, statistics and sequences; `-seqshow` sequences run exactly from Start to Stop with flanks that stop at the record boundary.

**4.1.0** — Pangenome analysis rebuilt. The report of `-collate`, `-joint` and `-combinemask` treats each input file as one genome (`-pangroup=record` restores one genome per record) and adds the four-tier core / soft-core / shell / cloud classification, exact rarefaction curves with a Heaps' law fit, Jaccard and Bray–Curtis distances with a UPGMA tree in Newick format, presence patterns, copy-number variation and a four-panel SVG figure. New files: `_pangenome_bp.tsv`, `_pangenome_distance.tsv`, `_pangenome.nwk`, `_pangenome.svg`. Numbers are written with a `.` decimal separator whatever the system locale.

**4.0** —
- *Self-calibrated clustering.* The 4-mer composition measure (`-vector`, now the default) compares raw 4-mer counts by cosine against a chance floor calibrated per length scale from the run's own data and matches long seeds window by window; on `MF782455` this raised the share of grouped pairs confirmed by Smith–Waterman from 52 % to 98 % while grouping five times as many verified homologous members, as measured at that time. `-contain` selects exact-k-mer containment instead.
- *Pangenome-scale comparative runs.* `-collate`, `-joint` and `-combinemask` concatenate their inputs virtually and address them with 64-bit coordinates, so the combined input is no longer capped at ~2.1 GB (`Requested string length exceeds VM limit`).
- *Per-file reports in every comparative mode*, as exact slices of the joint clustering, so a family keeps the same `ClusterID`, colour and label in every view; the combined image is written as SVG.
- *Multithreaded clustering by default*, deterministic and independent of the thread count; `-normal` selects the single-threaded path.
- *Token-based command-line parsing*: options are matched as whole words, case-insensitively, with an optional leading dash; a path containing an option name no longer switches that option on, and unrecognised options are reported.
- *Performance*: k-mer counting moved to a value-less open-addressing set (`LongCountSet`), and the STR detector and clustering inner loops were optimised.

---

## Author & Contact

**Ruslan Kalendar**
📧 ruslan.kalendar@helsinki.fi

🌐 **Online version:** <https://digitalgens.org/repeats.html>
💻 **Source code:** <https://github.com/rkalendar/TotalRepeats>

---

## Citation

If you use TotalRepeats in your research, please cite the software release you used. The release identifier is printed by `-version` and written into the header of every annotation table, so the version behind any result can always be recovered from the output itself. Machine-readable metadata are in [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json).

> Kalendar, R. (2027). *TotalRepeats: self-calibrated, alignment-free discovery and pangenome comparison of repeat families* (version 4.13.0) [Computer software]. University of Helsinki. <https://github.com/rkalendar/TotalRepeats>. Archived at Zenodo: <https://doi.org/10.5281/zenodo.23729460> (all versions)

```bibtex
@software{Kalendar_TotalRepeats_2027,
  author  = {Kalendar, Ruslan},
  title   = {{TotalRepeats: self-calibrated, alignment-free discovery and pangenome comparison of repeat families}},
  version = {4.13.0},
  year    = {2027},
  url     = {https://github.com/rkalendar/TotalRepeats},
  doi     = {10.5281/zenodo.23729460},
  note    = {Online version: https://digitalgens.org/repeats.html}
}
```

Once a peer-reviewed description of TotalRepeats has been published, cite that article in preference to the software entry above; the reference will be added to this file on publication.

---

## License

This project is distributed under the terms of the [GNU General Public License v3.0](LICENSE.txt) or, at your option, any later version (GPL-3.0-or-later).

---

## Related Tools

| Tool | Description |
|---|---|
| **[GeneDistance](https://github.com/rkalendar/GeneDistance)** | Alignment-free sequence comparison; the source of the k-mer containment measure used by `-contain` |
| **[Repeater](https://github.com/rkalendar/Repeater)** | Pairwise sequence alignment tool |
| **[NCBI RefSeq GenBank Downloader](https://github.com/rkalendar/genbanktools)** | Batch-download GenBank records by gene or accession |

---

<p align="center">
  <em>TotalRepeats — Genome-wide repeat discovery, from laptop to supercomputer.</em>
</p>
