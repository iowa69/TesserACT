# TesserACT

> **Branch `1.9.3alphaV`, version 1.9.3a1: for validation, not a release.** It holds the program for bacterial isolates alone. The
> metagenome program (`metatesseract`) is not in it: its command and the sources in `src/meta` are left out, except for headers that
> the isolate program includes. What this page says about metagenomes does not apply here,
> and `make check`, the conda recipe and the test programs that need both engines do not run on this branch.
> [1.9.2](https://github.com/iowa69/TesserACT/releases/tag/v1.9.2) stays the stable release.
>
> ```sh
> git clone -b 1.9.3alphaV https://github.com/iowa69/TesserACT.git TesserACT-1.9.3alphaV
> cd TesserACT-1.9.3alphaV && make -j8 tesseract-asm
> ./tesseract -1 R1.fastq.gz -2 R2.fastq.gz -o OUTDIR
> ```

## What it is

TesserACT is a de novo genome assembler for **bacterial isolates** sequenced with
**paired-end Illumina reads**. One command takes your two FASTQ files and returns the
assembled genome:

- it **checks the reads first**: complete files, valid FASTQ, mates in the same order,
  depth, adapters, poly-G tails. Problems are reported before any time is spent assembling;
- it **assembles** them: de Bruijn graphs over a ladder of k-mer sizes, repeat resolution
  with read pairs, gap closing and polishing;
- it **writes circular replicons** (plasmids, sometimes the chromosome) only when the reads
  prove the circle closes;
- it **checks the result**: contiguity (N50, N90), how many reads map back to the assembly,
  what the reads contain that the assembly does not, and tells you in plain language what to
  look at.

A mixture of organisms has a program of its own in the same package, `metatesseract`: see [Metagenomes](#metagenomes-metatesseract).

Its special touch is the **organism models**. For *Klebsiella pneumoniae*, *E. coli*,
*Enterobacter cloacae*, *Acinetobacter baumannii*, *Pseudomonas aeruginosa*,
*Staphylococcus aureus*, *Enterococcus faecium* and *Salmonella enterica*, a model built
from thousands of closed genomes of the species can lay out your chromosome along the
conserved gene order of its relatives, joining pieces that short reads alone cannot place.
Models are optional and used only when you ask.

## What is new in 1.9.3 alpha 0

**This is an alpha: for testing, not for routine work. [1.9.2](https://github.com/iowa69/TesserACT/releases/tag/v1.9.2) stays
the stable release.** When this alpha was made, its check on the full set of genomes was still running; what is known stands in the
[release notes](https://github.com/iowa69/TesserACT/releases/tag/v1.9.3a0). To try it, from source on Linux or macOS:

```sh
git clone -b v1.9.3a0 https://github.com/iowa69/TesserACT.git TesserACT-1.9.3a0
cd TesserACT-1.9.3a0 && ./install.sh
```

- **Uncertain bases are written in lower case, no longer as `N`.** The most probable base is shown, and `base_certainty.tsv`
  says how sure it is. 1.9.2 did this only in stretches that a single read holds and at weak contig ends, and
  wrote `N` for the other doubtful bases.
  `--uncertain-letters N` writes every one of them as `N`.
- **A second look at them.** All reads are placed once more on the finished contigs, and the lowercase bases are asked again.
- **An uncertain base that would break a gene becomes `N`**: where it makes a stop codon in the middle of a gene and is likelier wrong
  than right.
- **Joins at thin places by evidence.** At the contig ends that are still open, read pairs, overlaps and depth are weighed together, and in an
  isolate the last joining steps make a join from 5 to 1 on. 1.9.2 asked for 100 to 1 there.
- **`--mode conservative | normal | bold`** says how far a contig may go; in an isolate these last joins are made from 100, 5 or 3 to 1 on.
- **`metatesseract`** assembles a mixture of organisms. **Experimental**: tested on simulated mixtures only.
- **`--cut-at-n`** cuts the contigs at every `N`, for programs that do not take one.
- **More steps use all threads**, with the same result for any number of threads.

Five *Klebsiella* isolates, their reads thinned to a depth of 8, judged against the finished genomes (sums over the five):

| | 1.9.2 | 1.9.3a0 |
|---|---|---|
| contigs | 7,643 | 6,712 |
| `N` in the contigs | 9,234 | 607 |
| genes exactly right | 15,413 | 18,321 |
| genes with a wrong letter | 648 | **1,035** |
| wrong joins | 29 | **33** |

The last two are worse than in 1.9.2: a base that is shown and not hidden can be wrong, and a lower bar lets a few more wrong joins
through. If that matters to you, take `--uncertain-letters N` or `--mode conservative`, or stay with 1.9.2.
Known fault: `--min-contig` measures the contigs before the last joins, so pieces that would have become one long contig can be lost.

The option tables and the chapter on the output, further down, describe 1.9.3a0. The next chapter and its results are those of 1.9.2.

## What came with 1.9.2, the stable release

**This is the stable release of the 1.9 line. It replaces 1.7.0**, on Linux, macOS (Apple Silicon and Intel) and Windows
([TesserACT-Win](https://github.com/iowa69/TesserACT-Win), a portable program with a window, same version number, same engine).

- **The program chooses its rules by itself.** No switch is needed: the 34 settings of this version
  act on every run, and what they need to know is measured in your own reads. `TESSERACT_RULES=release` turns
  them all off and gives the behaviour of 1.8.0 beta 2. One rule alone is turned off by its own
  name, for example `TESSERACT_ONE_PLACE=0`. The list is in [`src/isolate/isolate_rules.cpp`](src/isolate/isolate_rules.cpp).

New since 1.9.1 beta 1:

- **A second look at thin places** (`TESSERACT_SECOND_LAYER`). Every genome has places with few reads, and a thin library
  has many. When the assembly is finished, three independent solvers look at every open contig end. A join is written only
  when the strictest of them and at least one other name the same neighbour at the same distance, and the raw reads bear it out. Letters that are not proven are
  written as N. Where only the neighbour is certain, `scaffolds.fasta` links the two contigs with N and `contigs.fasta` keeps them apart.
- **Wrong joins are found and opened again** (`TESSERACT_MOSAIC`). Where a sequence stands several times in a genome, a contig
  can start in one copy and go on in another. The reads show it: some leave the contig at one point, others enter it a little
  later, and none goes through. The contig gets the letters of its own copy when the reads give them, and is opened otherwise.
  This prefers precision to length: it also opens places where the two sides do belong together and only the letters between them
  came from another copy. So an assembly can have a few contigs more than with 1.9.1.
- **Circular only with proof of the length** (`TESSERACT_RING_PROOF`). A contig loses the name `_circular` when a part of it can
  come round again within the reach of one read pair, because nobody can say then how often it does. The sequence stays complete.
- **The assembly graph in the report.** `report.html` opens with the result: the numbers, then a picture of the assembly graph
  in several views. Closed circles and plasmids are drawn as circles and marked. The methods stand further down.
- **The same assembly on every system.** The same reads give the same files on Linux, on both kinds of Mac and on Windows.

The rules that 1.9.1 beta 1 already had:

- **A solver for contig ends** (`TESSERACT_END_SOLVER`). Just before the last joining step the program
  asks once more what follows every contig end. The ways through the graph and the sequenced fragments alone, without the
  graph, give one probability for every possible neighbour, and "none of them" is always one of the answers. A join is
  written only at 0.99 or more. When the neighbour is proven but the sequence between is not, `scaffolds.fasta` links the
  two contigs with N and `contigs.fasta` keeps them apart.
- **A solver for the knots of the graph** (`TESSERACT_ROUTE_SOLVER`). Where several contigs meet at the
  same repeats, the solver lists the possible ways through and weighs them with the fragments, the crossing reads
  and the depth. A way is written only when it is found from both of its ends with a probability of at least 0.99. Where
  the same pieces could also be joined in another way, the read pairs alone, without the depth, must speak for it too.
  A stretch that stands twice in a row is written twice; when no fragment spans it, the depth decides how often.
- **The right letters in repeat copies** (`TESSERACT_COPY_BASES`). A letter that belongs to another
  copy of a repeat is replaced only when fragments that are tied to the unique sequence beside it refute it by a million
  to one. In 14 development genomes 16 letters were changed, and none of these changes was wrong.
- **One measure for joins and fills.** The main new rules count a wrong join as bad as 100 missed ones, so
  they join only when the reads speak for it by at least 100 to 1. Otherwise the contigs stay apart.
- **Repeats are solved together** (`TESSERACT_REPEAT_JOINT`). Every repeat with up to 12 entrances
  becomes a table of which entrance goes with which exit. One model, with numbers learned from your
  library, is fitted to all tables at once, and an entrance is joined to an exit only at a probability
  above 100/101.
- **One molecule, one place** (`TESSERACT_ONE_PLACE`), the last joining step, on the finished contigs. A
  sequenced fragment that lies in two contigs says that they are neighbours. A join is written when both
  the neighbour and the sequence between the two contigs are proven, each by 100 to 1. When only the
  neighbour is proven, the contigs stay apart in `contigs.fasta`, and `scaffolds.fasta` links them with
  N of the estimated length.
- **The certainty of every base** (`TESSERACT_BASE_CERTAINTY`). The finished contigs are read against the
  reads once more. A base that is wrong with a probability of at least 5 %, judged on 3 or more
  fragments, is written as N. **`contigs.fasta` can therefore hold single N.** Checked against finished
  genomes in ten assemblies, 42 of 45 such bases were indeed wrong. No base is replaced by another one in this step.
  `base_certainty.tsv` lists every base written as N, every other base in doubt and every base without
  a read, with the most probable base, the probability of an error and the number of fragments.
- **Gap filling that counts copies** (`TESSERACT_GAPFILL_COPY`). A gap is filled
  from its own fragments only: one of the two reads must hold a word of 31 bases that occurs once in the whole
  assembly, beside this gap. All candidate sequences are weighed against each other, also those with
  one repeat copy more or less. A fill is written at a risk of at most 1 in 101 and never on a single fragment.
  The rule is first tested on known stretches of your own library, and where it errs there, the gap stays open.
- **A second organism is kept apart** (`TESSERACT_THIN_ORGANISM`). When the sample holds a second, much thinner organism,
  its contigs go to `thin_contigs.fasta` instead of `contigs.fasta`, and `SUMMARY.txt` says so. This happens only when it
  is certain: contigs below a fifth of the main depth, in at least 100 separate parts of the graph, that together hold
  at least a tenth of the bases of the genome. A plasmid at 0.3 of the main depth stays, and so do closed circles and
  everything called a plasmid. Nothing is deleted.
- **Short pieces of repeats** (`TESSERACT_SHORT_PIECES`). Sequence that stands only in pieces too short for a contig is
  written behind the contigs, marked `_short`, so that a search for a plasmid type or a gene finds it. These records are
  not counted as contigs and are not part of `scaffolds.fasta`, `replicons.tsv` or the statistics. `--min-contig`
  leaves them out.

**Known weaknesses.** Contigs at about 6-fold depth or less are not reliable base by base.
When no fragment spans a stretch that stands several times in a row, the number of copies is decided by the depth, and it can
come out too low. In a library with strong GC bias and many read errors that repeat at the same place, single bases in
collapsed repeats can be those of another copy.
A linear molecule whose two ends repeat each other, as in many phages, is usually marked circular.
A small plasmid with very many copies can stay open or in two or three pieces; its sequence is there, at very high depth.
For single isolates only: a mixture of organisms is not what this version is made for.

### Results

Ten genomes used during the development:

Each cell: SPAdes / this version. Contigs of at least 500 bases, scored with QUAST against the finished genome of the same isolate.
Hidden length errors: 10 bases or more lost or added inside a contig.

| Genome | Contigs | NGA50 | Misassemblies | Mismatches per 100 kb | Hidden length errors |
|---|---|---|---|---|---|
| K1 | 103 / 68 | 179,217 / 239,477 | 1 / 0 | 1.01 / 0.50 | 8 / 2 |
| K2 | 148 / 87 | 135,648 / 230,968 | 1 / 2 | 3.16 / 1.97 | 10 / 6 |
| K3 | 75 / 64 | 276,182 / 302,298 | 2 / 0 | 1.57 / 0.15 | 7 / 0 |
| K4 | 84 / 69 | 270,586 / 291,802 | 1 / 0 | 1.33 / 0.61 | 3 / 0 |
| K5 | 93 / 58 | 141,964 / 289,963 | 0 / 0 | 6.93 / 5.48 | 13 / 4 |
| K6 | 146 / 105 | 129,352 / 185,719 | 0 / 1 | 2.28 / 3.42 | 11 / 8 |
| K7 | 100 / 53 | 159,643 / 378,418 | 0 / 0 | 2.71 / 0.67 | 8 / 5 |
| K8 | 69 / 38 | 209,763 / 398,376 | 0 / 0 | 0.60 / 0.14 | 8 / 1 |
| K9 | 114 / 101 | 246,761 / 326,983 | 4 / 1 | 0.46 / 0.04 | 1 / 1 |
| K10 | 39 / 30 | 468,392 / 468,041 | 0 / 0 | 0.06 / 0.00 | 1 / 0 |
| all | 971 / 673 | mean 221,750 / 311,204 | 9 / 4 | mean 2.01 / 1.30 | 70 / 27 |

Genomes that were kept aside; no rule was developed on them:

Each cell: SPAdes / this version. Contigs of at least 500 bases, scored with QUAST against the finished genome of the same isolate.
Hidden length errors: 10 bases or more lost or added inside a contig.

| Genome | Contigs | NGA50 | Misassemblies | Mismatches per 100 kb | Hidden length errors |
|---|---|---|---|---|---|
| K11 | 161 / 73 | 185,769 / 203,010 | 0 / 0 | 1.08 / 0.86 | 5 / 7 |
| K12 | 75 / 64 | 322,481 / 322,490 | 3 / 4 | 1.59 / 1.53 | 0 / 0 |
| K13 | 114 / 85 | 209,303 / 220,382 | 1 / 0 | 0.76 / 0.36 | 0 / 0 |
| K14 | 26 / 15 | 739,807 / 764,509 | 0 / 0 | 0.97 / 0.10 | 3 / 0 |
| K15 | 64 / 39 | 217,329 / 399,857 | 0 / 0 | 0.34 / 0.17 | 10 / 1 |
| K16 | 54 / 44 | 308,807 / 308,881 | 0 / 0 | 0.04 / 0.05 | 4 / 0 |
| K17 | 34 / 26 | 407,163 / 714,815 | 0 / 0 | 0.59 / 0.00 | 3 / 1 |
| K18 | 163 / 160 | 39,242 / 34,210 | 7 / 5 | 6.51 / 3.83 | 4 / 5 |
| K19 | 18 / 15 | 385,947 / 423,733 | 0 / 0 | 0.25 / 0.00 | 1 / 0 |
| K20 | 172 / 170 | 69,352 / 53,361 | 6 / 0 | 3.87 / 0.53 | 42 / 7 |
| K21 | 62 / 49 | 189,803 / 163,253 | 0 / 1 | 1.69 / 0.80 | 5 / 4 |
| K22 | 190 / 166 | 30,006 / 31,231 | 0 / 0 | 0.44 / 1.69 | 2 / 3 |
| K23 | 253 / 237 | 114,024 / 114,204 | 0 / 1 | 2.11 / 0.16 | 0 / 0 |
| all | 1386 / 1143 | mean 247,617 / 288,764 | 17 / 11 | mean 1.56 / 0.78 | 79 / 28 |

## What came with 1.8.0 beta 2

Beta 2 over beta 1: the gap-nomination step runs in parallel with identical output (about 40%
less wall time on a nine-library panel), and two statistical certificates now cross single-copy
tandem repeats that beta 1 left open (`TESSERACT_TANDEM_CERT=0` and `TESSERACT_LOOP_RIVAL=0` turn
them off and give the beta 1 assembly). The table below was measured with beta 1.

- **GC-biased libraries assemble far more contiguously.** Some libraries (for example NextSeq
  2x300 with short inserts) sequence GC-rich fragments several times deeper than the rest, which
  makes error branches and unique GC-rich sequence look like repeats. The run now measures this
  bias and, when it is 1.8x or more, assembles again with rules that judge branches by local
  rather than genome-wide depth (`--gc-robust auto`, the default; `off` restores 1.7.0).
- **Self-calibration** (`--self-calibration auto`, the default). Before a weak branch is
  removed, the reads that carry it are counted on each strand, and the library's own error model
  is fitted from its clear cases. One-strand branches are sequencing errors and are removed even
  when they are fairly deep; branches both strands support are left to the base rules. The fit
  turns itself off where errors and real sequence do not separate (shallow or strand-skewed
  reads), and report.json shows the formula it used. In auto mode it runs inside the GC-robust
  assembly, so the GC bias check is made exactly as without it; `on` uses it in every assembly,
  `off` never.
- **Evaluation without a reference** (`--evaluate auto`): every junction a contig crosses is
  tested against the read pairs (spanning pairs, which side of a repeat the reads enter and
  leave on), with one integrity verdict in report.html and report.json. Needs minimap2 or bwa.
- **Assembly graph picture** in report.html, drawn by the browser that opens it (nothing to
  install, no network): coloured by depth, by final contig or by GC content, with the contigs
  named as plasmids shaded and drawn larger than to scale, and buttons to save it as PNG or SVG.
  `--graph-figure on` also writes graph.svg (needs [Plastr](https://github.com/iowa69/plaster) with
  its `draw` command and Node.js), `off` leaves the graph out of the report.
- **Decision ledger** (`--ledger`): decisions.tsv records every graph and join decision with the
  numbers it was taken on.

On two GC-biased *E. coli* NextSeq 2x300 libraries, against 1.7.0 and SPAdes 4.2.0 on the same
reads (QUAST against a related-strain reference, contigs >= 500 bp):

| library | 1.7.0 N50 / NGA50 | 1.8.0b1 N50 / NGA50 | SPAdes N50 / NGA50 | read-disputed sites, 1.8.0b1 / SPAdes |
|---|---|---|---|---|
| E. coli library 1 | 32.8 / 28.4 kb | 88.6 / 86.6 kb | 96.2 / 86.9 kb | 5 / 31 |
| E. coli library 2 | 36.2 / 33.7 kb | 95.6 / 86.7 kb | 96.2 / 88.5 kb | 9 / 33 |

Every new join was checked against the read pairs and none was contradicted. On the six unbiased
*Klebsiella*, *A. baumannii* and *Salmonella* libraries tested, the contigs are identical to
1.7.0.

## How to install it

With conda (Linux and macOS):

```sh
conda install -c conda-forge -c bioconda tesseract-assembler
```

The package is called `tesseract-assembler`; the command it installs is `tesseract`.

From source (needs a C++17 compiler, make and zlib):

```sh
git clone https://github.com/iowa69/TesserACT.git
cd TesserACT
./install.sh
```

`install.sh` builds TesserACT, puts `tesseract` on your PATH (it asks where; nothing needs
administrator rights), and offers to download the organism models.

Check it works:

```sh
tesseract --version
```

## How to run it

```sh
tesseract -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz -t 16 -o sample
```

That is a complete, vanilla assembly: built only from your reads, nothing from other
genomes. `-t` is the number of CPU threads (default: all of them); `-o` is a new output
folder. The genome is in **`sample/contigs.fasta`**, and **`sample/SUMMARY.txt`** lists
what was checked and anything worth a look.

To check the reads without assembling:

```sh
tesseract check -1 sample_R1.fastq.gz -2 sample_R2.fastq.gz
```

Many samples:

```sh
for r1 in reads/*_R1.fastq.gz; do
    s=$(basename "$r1" _R1.fastq.gz)
    tesseract -1 "$r1" -2 "reads/${s}_R2.fastq.gz" -t 16 -o "assemblies/$s"
done
```

## How to use the options

### Organism models

Download once (all of them, about 1.7 GB, or only the ones you need):

```sh
tesseract models download                 # all eight
tesseract models download kpneumoniae     # just one
tesseract models list                     # what is available and installed
```

Then name the organism:

```sh
tesseract -1 R1.fastq.gz -2 R2.fastq.gz -t 16 -o sample --organism kpneumoniae
```

| `--organism` | species |
|---|---|
| `kpneumoniae` (or `klebsiella`) | *Klebsiella pneumoniae* |
| `ecoli` | *Escherichia coli* |
| `ecloacae` | *Enterobacter cloacae* complex |
| `abaumannii` | *Acinetobacter baumannii* |
| `paeruginosa` | *Pseudomonas aeruginosa* |
| `saureus` | *Staphylococcus aureus* |
| `efaecium` | *Enterococcus faecium* |
| `senterica` (or `salmonella`) | *Salmonella enterica* |

With a model the chromosome comes out in fewer, longer pieces. The order of some joins
then comes from the species' relatives rather than from your reads, so a few can be wrong
where your isolate differs from them. Use the vanilla assembly when every join must be
backed by your own reads, and the model when contiguity matters most. If the reads look
like one of these species, the vanilla `SUMMARY.txt` says so.

Models go to `~/.tesseract/models`; set `TESSERACT_MODEL_DIR` to keep them elsewhere.

### Everyday options

| option | use it to |
|---|---|
| `-t N` | set the number of threads |
| `--genome-size MB` | give the expected genome size, for better depth and size checks (set automatically by `--organism`) |
| `--min-contig N` | report only contigs of at least N bp (default: about 2 x the largest k) |
| `--max-memory GB` | memory limit (default: 80% of RAM). The run stops when the counting of k-mers goes above it, or when the counted part of its memory forecast is far above it (without this option: far above the free memory and swap). An estimate only warns. With `--meta` the last steps keep the reads in memory, in a packed file in the output folder or not at all, as this leaves room for them, with the same result, and the limit of a memory box or container is seen; without `--meta` it is not: give its size here; `SUMMARY.txt` warns when the run went above the limit |

### Assembly modes

| option | what it does |
|---|---|
| `--mode normal` | the default (`--mode standard` is the same) |
| `--mode conservative` | shorter contigs, fewer wrong joins: open ends are joined from 100 to 1 on; the steps that join on a few read pairs and a short overlap, or lengthen an end by one molecule, are off. In an isolate a base in doubt is `N`; single-read stretches and weak contig ends stay in lower case (all are `N` with `--uncertain-letters N`) |
| `--mode bold` | goes on where the evidence is thin: longer contigs, and more errors in them |
| `--mode fast` | fewer k-mer sizes and no polishing: quicker, a little more fragmented |
| `--mode careful` | more k-mer sizes, more graph simplification, two polishing passes |
| `--mode aggressive` | merges diverged repeat copies for longer contigs, at a risk of about one wrong join per genome |

`conservative` and `bold` work for isolates and with `--meta`. A join by a single read stays in all
three: in five genomes thinned to a depth of 8, 4,732 such joins were right and 8 wrong. `SUMMARY.txt` and the report name
the mode and say how many rules of its own it has; a switch that you set yourself wins over it.

| option | what it does |
|---|---|
| `--map-polish bwa` (or `bowtie2`) | polish the final contigs against a full read alignment (needs the aligner installed) |

`tesseract --help` lists the main options; `tesseract --help-all` lists every assembler
setting (k-mer sizes, cutoffs, repeat resolution, scaffolding, gap filling, polishing).

### What the run does for you

You do not need to tune anything for the usual cases; `tesseract` adapts to the data:

- **any read length** from 2x100 to 2x300: the k-mer sizes follow the read length;
- **very deep data and small multicopy plasmids**: reads from replicons at many times the
  genome depth are thinned before assembly, so small plasmids are recovered whole;
- **very thin data** (about 10x): if the standard k-mer sizes assemble almost nothing, it
  retries with smaller ones and says so;
- **thin data** (8-20x): where a coverage dip breaks the graph, the two dead ends are joined
  again when read pairs link them, even through a 1-3 base error stub (new in 1.7.0;
  `TESSERACT_GAPCLOSE=0` turns it off). For still more contiguity on thin data, at the cost
  of some read-disputed bases, `--help` lists opt-in gap-filler switches
  (`TESSERACT_GAPFILL_FLOOR1=1`, `TESSERACT_GAPFILL_OVERLAP=1`, ...) and `-c 1`;
- **unusual libraries** (mate-pair, wrong orientation): detected, and read-pair joins are
  switched off for that run;
- **PhiX spike-in**: PhiX contigs are labelled `_spikein` so you can remove them.

### The output

| file | content |
|---|---|
| `contigs.fasta` | the assembly; it appears when it is complete (until then, during the last steps, `contigs.first_layer.fasta` holds the contigs as they are before them) |
| `scaffolds.fasta` | contigs joined across gaps (only when such gaps remain) |
| `scaffolds.agp` | how `scaffolds.fasta` is built from the contigs (AGP 2.1). A gap row of type `N` has a length that was estimated or counted; type `U` is a gap whose length is not known, always written as 100 N. Gap type `repeat`: the way from one contig to the next leads through a repeat that the reads do not resolve |
| `gaps.tsv` | one row for each gap row of `scaffolds.agp`: whether its length is `estimated` (with the standard deviation), `counted`, `unknown` or an `overlap`; and for a repeat the contig and the graph segment that show it, its length, and its copies as the depth tells them. `-` means not known |
| `SUMMARY.txt` | every check, as `OK` / `WARN` / `FAIL`, with what to do |
| `assembly_stats.tsv` | contigs, total length, largest, N50/L50, N90/L90, and the share of reads (and of proper pairs) that map back to the assembly |
| `report.html` | the whole run, for a browser; `report.json` for scripts |
| `assembly_graph.gfa` | the assembly graph, for Bandage |
| `replicons.tsv` | each circular candidate and why it was or was not closed |
| `ends.tsv` | why each contig ends where it does |
| `base_certainty.tsv` | every base of `contigs.fasta` written as N or in doubt: its position (counted from 0), the base as assembled (`written`), the most probable base, the probability that the base as assembled is wrong and the number of fragments (only when there are such bases). With `--meta` also the places where two close genomes differ and it is not certain which letter belongs to which (`strain`); `other_genome` is the letter of the other one. There every letter that the reads changed after the graph was made, has a row too, also where it is certain now (`corrected`); it is in lower case where it is not, or where a single molecule lies |
| `thin_contigs.fasta` | the contigs of a second, much thinner organism (only when one is certain) |
| `second_copies.fasta` | isolates only: thin contigs that repeat what other contigs hold, as a second, closely related strain in the sample makes them, kept here whole (only when there are such contigs). What only they have is also in `contigs.fasta` |
| `cut_at_n.tsv` | only with `--cut-at-n`: every contig that held an N, from its first base to its last: its pieces with their names, each N with its row of `base_certainty.tsv`, and the letters of the pieces that were too short |
| `p2_self_qa.tsv` | how much of the read content made it into the assembly |

Contig names end with what TesserACT knows about them: `_circular` (a closed replicon,
verified by reads), `_spikein` (PhiX), and with a model `_chr`, `_plas` or `_unk`
(chromosome, plasmid, unknown). With `--meta` only a closed replicon is ever called `_plas`: in a mixture
a deeper contig is more often a more frequent organism than a plasmid. Lowercase bases at a contig end are bases the reads there
support only weakly. A lowercase base inside a contig is one that the reads do not prove: the most
probable one. `base_certainty.tsv` gives its reads and the chance that it is wrong. An `N` in a
contig means one of two things: no read shows a base there, or (in an isolate) the most probable
base is uncertain and would have broken a gene. `--uncertain-letters N` writes `N` for the bases in
doubt.

With `--uncertain-letters N` (isolates and `--meta`) every one of these lowercase bases is an `N`, and no file
holds a base in lower case:

- This also goes for stretches that a single read holds and for weak contig ends, so a contig may begin or end with `N`,
  and with `--meta` a short contig of which no base is certain is `N` from end to end.
- The assembly is the same: contigs, names, lengths, joins and all bases in capitals are those of the
  run without the option. `contigs.fasta`, `scaffolds.fasta` and `scaffolds.agp` agree on every `N`.
- `base_certainty.tsv` has a row for each: `masked` (or `strain`, where two close genomes differ), with the most
  probable base, its reads and the chance that it is wrong. `report.json` counts them (`letters_n`), and says how many
  would else be in lower case (`letters_n_else_in_lower_case`).
- Two things differ. Records wholly in lower case (`_short` with `--meta`, sequence that one molecule alone shows) are left out,
  because they would hold `N` only. And `p2_edits.tsv` does not list the weak contig ends, which `base_certainty.tsv` does.
- `assembly_graph.gfa` is the graph as it was assembled, in capitals, with this option and without it.
- A run with save points need not be repeated: `--continue-from` its folder with `--uncertain-letters N` does the last steps
  again and gives the same files as a whole run with the option.
- With `--meta` much of the sequence of rare organisms is shown by one read alone, and becomes `N`.
  `--uncertain-letters single-read` keeps it, in lower case, and writes `N` where reads contradict each other.

In 1.9.3a0 the option meant less: single-read stretches and weak contig ends stayed in lower case, a few doubtful bases
in capitals, and with `--meta` the bases that one read alone shows stood there in capitals without a row.

`--mode conservative` writes `N` for the bases in doubt of an isolate, but keeps single-read stretches and weak
contig ends in lower case. The mode and the option are two separate choices: if you want both, give both.
With `single-read` and in this mode the choice also decides about a few joins in a thin sample: where only one read goes on
behind the ends of two contigs, its letters count, and the two can be found to overlap; with `N` they do not
count, and such a pair at most stands in one scaffold with a gap between.

In an isolate all reads are placed once more on the finished text, and its lowercase bases are
asked again: a base in doubt gives way to one that the reads now make likelier, and an `N` to a
base that a read shows there now (`second_look` in the table). Bases in capitals stay as they are,
and so do the places where two genomes differ. Every lowercase base then has its row: also one in a
join that a single read holds, or that this read contradicts (`bridge`), and one at an end that the
reads do not vouch for (`weak_end`), each with the reads that show it and the chance that it is
wrong. `TESSERACT_SECOND_LOOK=0` leaves this step out. (With `--meta` the letters are asked until
nothing changes, in a step of its own.)

One thing is asked more closely in isolates: a base that a single molecule shows and another one
contradicts. The better of the two is written if it is as sure as any other base (`corrected` in the
table), in lower case while one molecule alone shows it or where it stands among the lowercase bases
of a contig end. If neither is, the place is uncertain like the others. A base between two joined
contigs that was open, and on which two molecules agree, is written as any other (`agreed`); so is
the base that the joining step had put there, where the reads show it as surely as other bases
(`kept`). The log names each of these bases, before and after (`[letter-rule]`).

An uncertain base can make a stop codon in the middle of a gene, and the gene looks broken though it
is not. In an isolate such a stop is weighed: how sure the reads are of the base, against what the
genes of this sample look like. Where the stop is likelier wrong than right, its most doubtful base
becomes `N`; no other base is put there. The row (`breaks_gene` in the table) keeps the base that
was taken back, the odds of the reads for it and those of the gene against it. Bases in capitals are
never touched, and lost starts, lost stops and shifted frames are left as they are.
`TESSERACT_GENE_VETO=0` leaves this step out; it is off with `--meta`.

With `TESSERACT_GENE_WITNESS=2` (off by default), where one read shows one base and one read
another, and a base is written in any case, the genes of the sample help to choose between the two:
a base that would end a gene in its middle (`gene_stop` in the table) or make a codon that the genes
hardly use (`gene_codon`) gives way to that of the other read. What a gene looks like is learned
from the contigs themselves, and tested on bases that are certain; without a gain there the genes
are not asked. They never add a base that no read shows, and never touch one that two reads agree
on. The table keeps the base that the reads alone would have given, with both odds.

Some programs do not take an N inside a contig. `--cut-at-n` (off unless you ask for it, for
isolates and with `--meta`) cuts every contig at each N and leaves the N out:

- `NODE_12_length_40310_cov_31.0000_plas_2` becomes `NODE_12_length_8120_cov_31.0000_cut1_plas_2`,
  `NODE_12_length_32189_cov_31.0000_cut2_plas_2`: the number of the contig, its depth and its marks
  stay, the length is that of the piece, and the pieces are counted from the front. A contig
  without an N keeps its name. A circle that is cut is linear, and its pieces lose `_circular`.
- Pieces shorter than `--min-contig` are left out. Without that option the limit is twice the last
  k, and the longest piece of a contig stays however short it is. `SUMMARY.txt` counts what was
  left out, `cut_at_n.tsv` has its letters; its number (`_cut3`) stays free.
- Nothing is cut at a lowercase letter, so there are few cuts: only where no read shows a base, or an
  uncertain one would have broken a gene. The ends of the pieces are judged like every other contig end.
- With `--uncertain-letters N` as well, each of these letters is an `N`, and so a cut. Weak contig ends are taken off.
  The pieces hold capitals only, and they are those of the run without `--cut-at-n`, parted at its `N`.
- `scaffolds.fasta` keeps every letter and every N. `scaffolds.agp` builds it from the pieces, with
  a gap row for each N; `<scaffold>_unlisted_<n>` stands for a piece that was left out, or for N at the very end of a scaffold. All other
  tables name the pieces and count from their first base. In the graph a cut contig has no path.

Exit status 0 means every check passed (warnings are in `SUMMARY.txt`); 1 means a check
failed. If the read check fails, nothing is assembled; `--force` assembles anyway.

## Metagenomes (`metatesseract`)

```sh
metatesseract -1 R1.fastq.gz -2 R2.fastq.gz -t 24 -o sample
```

`metatesseract` is for a mixture of organisms. It is **experimental**: it was tested on simulated data only.

- **A program of its own.** `tesseract` assembles every sample as one isolate and never chooses otherwise; it does not contain the rules for
  mixtures. The options are the same, without the organism models. The call of 1.9.3, `tesseract --meta`, starts `metatesseract` for one version
  more; where this page says `--meta`, it means a run of `metatesseract`.
- **Some steps are different.** Deep reads are not thinned, a thin organism is not moved away, and contigs of a second strain
  are not taken out. There is no automatic second assembly for thin data or for GC bias.
- **Links that no read shows stay open** (`TESSERACT_LINK_SHOWN`). Two sequences can share about twenty letters by chance.
  Inside the ladder of word lengths the program goes from one to the other there only when a read shows the way across,
  or two reads of one pair that overlap. A link that no read shows whole comes back when the reads that go past the shared
  letters speak for it. How much they must say is learned from the sample; with too few examples nothing comes back
  (`TESSERACT_LINK_SHOWN=1`: never). Other such ends are left to the later joining steps.
- **Joins that the reads of a strain deny** (`TESSERACT_ARM_DENIED`; `0` switches it off). Where two strains share a stretch, a contig
  follows one of them through it. If the read pairs of that strain itself go on another way, the contig takes that way or stays open.
- **Shared pieces longer than a read pair** (`TESSERACT_DEPTH_FLOOR`).
  Several strains can share a stretch that no pair reaches across. If one strain there is deeper than everything that branches off,
  part of it must run through the whole stretch. Such contigs are joined (`TESSERACT_DEPTH_FLOOR=0`: never).
  Where the depths of two strains are too close, the contigs stay apart.
- **What it writes.** `contigs.fasta` always has the best letter the program can name, in lower case where it is not sure.
  `N` stands only where no letter is known. `base_certainty.tsv` lists the doubtful places; rows marked `strain` are places
  where two close genomes differ. `--uncertain-letters N` writes `N` for every letter in lower case instead. Records marked `_short`
  behind the contigs hold short sequence, also sequence that only one DNA molecule shows. A search for genes finds it.
- **Ends that are concluded, not read** (`TESSERACT_CERTAIN_ENDS`; `0` switches it off). A contig goes on beyond its end as long as the
  graph has one way only and the chance that its strain has lost something of its own there stays under 1 in 51. Such a stretch is a
  conclusion from the graph: it was not read from this strain itself, and other strains may share it. Its letters are in lower case,
  but for those that two molecules of the contig show. `own_copies.tsv` lists these stretches, one row each: how many letters are
  concluded, and the chance that they are wrong. This chance is an estimate, and it is somewhat too low: on a practice sample it
  foretold 60 wrong joins, and 99 were found, among 15,700. `base_certainty.tsv` does not repeat the letters one by one. A stretch that
  several strains share is written once for each of them that the graph shows, not once for the contig before it and once more for the
  one behind it. A contig that stands whole in another one afterwards, with all its strains, is left out. With `--uncertain-letters N`
  the step is off. Where memory is short the step reads all reads more often; the result is the same.
- **Memory.** The program chooses by itself how the reads are held for the last steps: in memory, in a packed file in the
  output folder, or read again from your files. The assembly is the same in all three cases. After it has counted the reads,
  it warns when the memory may not be enough. It stops at this point only when the need is far too large.
  Keep free disk space in the output folder.

## Save points (`--save-points`)

For long runs and for development. They are off unless you ask for them, and the files are large.

```sh
metatesseract -1 R1.fastq.gz -2 R2.fastq.gz -o sample --save-points all
# after a power cut, the same command and:
#   --continue-from sample
```

There are three points, written as `save_point.NAME` in the output folder:

| name | place in the run |
|---|---|
| `corrected` | after the read correction, before the first graph |
| `graph` | after the last graph, before the repeats are solved |
| `polished` | after the polishing, before the last steps |

Name one or more with commas, or `all`. With `--one-save-point` each new point removes the one before it. A point is not
written when the disk is too small for it; the run goes on and says so.

`--continue-from DIR` takes the latest point in `DIR` that is whole and fits; `--continue-at NAME` takes this one only.

- **Must be the same:** the reads (the content of the files, not only their names), `--meta`, and every option or switch that
  acts before the point.
- **May be different:** `-t`, `--max-memory`, `-o`, and options that act only after the point.
- `-o` can be the same folder if the first run did not finish. If it finished, give a new folder.
- With the same engine the result is that of a run in one piece. Another build of the engine can continue, but it warns you:
  its changes in the earlier steps have no effect. Do not use such a run to compare versions.
- Save points do not work together with `--ledger`.

## Citation and licence

Please cite TesserACT as described in [`CITATION.cff`](CITATION.cff). MIT licence, see
[`LICENSE`](LICENSE).
