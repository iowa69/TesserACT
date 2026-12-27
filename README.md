# TesserACT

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

Its special touch is the **organism models**. For *Klebsiella pneumoniae*, *E. coli*,
*Enterobacter cloacae*, *Acinetobacter baumannii*, *Pseudomonas aeruginosa*,
*Staphylococcus aureus*, *Enterococcus faecium* and *Salmonella enterica*, a model built
from thousands of closed genomes of the species can lay out your chromosome along the
conserved gene order of its relatives, joining pieces that short reads alone cannot place.
Models are optional and used only when you ask.

## What is new in 1.9.2

**This is the stable release of the 1.9 line. It replaces 1.7.0**, on Linux, macOS (Apple Silicon and Intel) and Windows
([TesserACT-Win](https://github.com/iowa69/TesserACT-Win), a portable program with a window, same version number, same engine).

- **The program chooses its rules by itself.** No switch is needed: the 34 settings of this version
  act on every run, and what they need to know is measured in your own reads. `TESSERACT_RULES=release` turns
  them all off and gives the behaviour of 1.8.0 beta 2. One rule alone is turned off by its own
  name, for example `TESSERACT_ONE_PLACE=0`. The list is in [`src/rules.cpp`](src/rules.cpp).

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
| `--max-memory GB` | stop cleanly above this much memory (default: 80% of RAM) |

### Assembly modes

| option | what it does |
|---|---|
| `--mode standard` | the default |
| `--mode fast` | fewer k-mer sizes and no polishing: quicker, a little more fragmented |
| `--mode careful` | more k-mer sizes, more graph simplification, two polishing passes |
| `--mode aggressive` | merges diverged repeat copies for longer contigs, at a risk of about one wrong join per genome |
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
| `contigs.fasta` | the assembly |
| `scaffolds.fasta` | contigs joined across gaps of estimated size (only when such gaps remain) |
| `SUMMARY.txt` | every check, as `OK` / `WARN` / `FAIL`, with what to do |
| `assembly_stats.tsv` | contigs, total length, largest, N50/L50, N90/L90, and the share of reads (and of proper pairs) that map back to the assembly |
| `report.html` | the whole run, for a browser; `report.json` for scripts |
| `assembly_graph.gfa` | the assembly graph, for Bandage |
| `replicons.tsv` | each circular candidate and why it was or was not closed |
| `ends.tsv` | why each contig ends where it does |
| `base_certainty.tsv` | every base written as N or in doubt: position, most probable base, probability of an error, fragments (only when there are such bases) |
| `thin_contigs.fasta` | the contigs of a second, much thinner organism (only when one is certain) |
| `p2_self_qa.tsv` | how much of the read content made it into the assembly |

Contig names end with what TesserACT knows about them: `_circular` (a closed replicon,
verified by reads), `_spikein` (PhiX), and with a model `_chr`, `_plas` or `_unk`
(chromosome, plasmid, unknown). Lowercase bases at a contig end are bases the reads there
support only weakly.

Exit status 0 means every check passed (warnings are in `SUMMARY.txt`); 1 means a check
failed. If the read check fails, nothing is assembled; `--force` assembles anyway.

## Citation and licence

Please cite TesserACT as described in [`CITATION.cff`](CITATION.cff). MIT licence, see
[`LICENSE`](LICENSE).
