# KestrelAsm 0.1.0

A from-scratch metagenome assembler (C++17 + OpenMP, no external libraries,
no GPU).  Entry point: `run.sh <manifest.tsv> <out.fa> <threads>`.
`build.sh` compiles `src/main.cpp` (single translation unit, headers in
`src/`) into `bin/kestrel`, linking libstdc++/libgcc/libgomp statically so the
binary does not depend on the runtime library path.  `run.sh` builds on the
fly if `bin/kestrel` is missing.

## Supported read technologies

| manifest `tech` | mode | notes |
|---|---|---|
| `illumina` | `kestrel sr` | paired (R1,R2) or single; pairs only used by the misassembly guard |
| `ont`, `hifi` | `kestrel lr` | any accuracy; k-list adapts to the measured error rate |

If a manifest mixes technologies the long reads are assembled.  Input is
FASTQ or FASTA, plain or gzip (own RFC 1951/1952 inflate in
`src/inflate.hpp`, since the toolchain has no zlib headers; multi-member /
BGZF files supported).  Multiple rows/files are pooled (co-assembly).

## Algorithm

### Common core: multi-k de Bruijn graph

1. **Input**: one decompression thread + one parser thread per file; reads
   are stored 2-bit packed, split at non-ACGT characters.
2. **k-mer counting**: canonical k-mers (64/128/256-bit integers for
   k<=31/63/127).  A blocked Bloom filter absorbs the first occurrence of
   every k-mer, so singletons (mostly sequencing errors) never reach the
   1024-way partitioned, lock-per-partition open-addressing hash table.
   Solid k-mers: count >= 2.
3. **Mercy k-mers** (short reads only, as in MEGAHIT): inside a read, a run
   of non-solid k-mers between two solid k-mers is added when the left one
   has no solid successor and the right one no solid predecessor (a coverage
   gap rather than an error branch).  Large gain at low coverage.
4. **Unitigs**: per-k-mer 8-bit edge masks, then maximal non-branching paths
   are walked in parallel (each unitig is kept from its canonical end);
   isolated cycles handled separately.  The unitig graph is bidirected.
5. **Graph cleaning** (3 rounds, each followed by compaction), all
   abundance-aware, i.e. relative to the local coverage so that every genome
   is judged against its own depth:
   - tips: dead-end unitigs shorter than 2k whose junction has a competing
     branch of at least the same coverage;
   - bubbles: simple bubbles (same entry/exit, similar length) keep the
     best-covered branch;
   - weak branches: unitigs shorter than 3k with coverage < 0.2x a sibling
     branch at one of their junctions (sibling = other successor of a
     predecessor / other predecessor of a successor);
   - isolated unitigs shorter than 2k (Bloom false positives).
6. **Iterative multi-k** (IDBA/MEGAHIT style): contigs of round k_i are
   inserted as always-kept k-mers into round k_{i+1}; low-coverage regions
   assembled at small k survive while larger k resolves repeats shorter
   than k.
7. **Junction-overlap trimming** (final output): adjacent unitigs share k-1
   bases, which an aligner counts as duplication; a contig end is trimmed by
   (k-1)/2 when all its neighbours at that end are long enough to be
   evaluated (>= 500+k bp) and are not higher-multiplicity repeats
   (coverage <= 1.5x), so each junction is covered exactly once.
8. **Repeats** are not resolved beyond k (contiguity is not scored; every
   experiment with read-based repeat resolution gained less genome fraction
   than it cost in misassemblies): unitigs break at ambiguous junctions.

### Short reads (`sr`)

- Read trimming: adapter read-through (exact TruSeq `AGATCGGAAGAGC` /
  Nextera `CTGTCTCTTATAC` prefix -> cut) and 2-colour poly-G tails.
- k = 21, 33, 55, 77, 99 (a final k=121/127 round created misassemblies in a
  25x genome on simulated data and gained <0.1% GF).
- Misassembly guard: read pairs are placed on the final contigs with unique
  31-mers (2 of 3 probe k-mers must agree); a contig >= 1 kb is cut where
  the number of spanning proper pairs is below max(1, 0.05 x contig median)
  (only when the median is >= 4).  Chimeric-read junctions are spanned by no
  placeable pair.
- Output: contigs >= 300 bp.

### Long reads (`lr`)

- **Abundance-aware subsampling**: each read gets a coverage estimate (median
  count of hash-sampled 19-mers, 1/16 sampling, Bloom-filtered counting).
  Reads are kept with probability min(1, 40 / estimate), i.e. deep genomes
  are capped at ~40x solid-19-mer coverage while all reads of shallow genomes
  are kept.  Within an over-covered stratum the highest mean-quality reads
  are preferred (quality-ranked instead of random).
- **Error-rate estimate** from the solid fraction of sampled 19-mers of
  well-covered reads; k-list = 21, 31, then steps of ~30 up to the largest
  k with >= 30% expected error-free k-mers (capped at 127).  E.g. ~1% error
  -> 21,31,59,87,115; 0.5% -> 21,31,55,79,103,127.
- Same DBG core; error k-mers are mostly singletons absorbed by the Bloom
  filter, recurrent/systematic error paths are low-coverage tips and
  bubbles removed by the local-coverage rules; the DBG path through the
  majority k-mers acts as the consensus (no separate polishing step).
  Mercy k-mers are used only in the first round (k=21) and only from reads
  whose estimated coverage is < 10 (shallow genomes): in deep genomes
  recurrent error k-mers form solid dead-end islands that mercy would bridge
  with error-laden read sequence (tested: duplication 4.7x), while for
  5-10x genomes it raises genome fraction substantially.
- Output: contigs >= 300 bp.

No GPU is used.  All intermediate data stay in memory; nothing is written
except the output FASTA.

## Development results (own evaluator, approximate MetaQUAST metrics)

MetaQUAST is not available in the sandbox; `../tools/eval.cpp` (outside the
tool dir) anchors contigs on the references with unique 23-mers, extends
terminal blocks along the diagonal, counts relocations/translocations/
inversions > 1 kb between >= 1 kb blocks as misassemblies, and computes
GF, duplication ratio, mismatches+indels and the bounded-product accuracy.

| data | GF | dup | misasm/Mbp | mm+indel/100kb | ACC | wall | peak RSS |
|---|---|---|---|---|---|---|---|
| dev mini (real MiSeq, 0.2 Gbp, ~6x) | 0.710 | 1.008 | 0.68 | 13.4 | 0.655 | 65 s | 3.1 GB |
| simulated 2x151, 1.7 Gbp, 8-150x | 0.980 | 1.001 | 0 | 0.3 | 0.979 | 224 s | 9.3 GB |
| simulated ONT 1.5%, 1.5 Gbp, 12-120x | 0.980 | 1.002 | 0 | 0.5 | 0.978 | 198 s | 7.3 GB |
| simulated ONT 1.2%, 7.6 Gbp, 60-600x | 0.983 | 1.001 | 0 | 0.0 | 0.981 | 320 s | 10.6 GB |
| simulated ONT 3%, 0.8 Gbp, 6-60x | 0.866 | 1.006 | 0.04 | 16.8 | 0.851 | 140 s | 4.5 GB |
| simulated ONT 1.2%, 3 genomes at 60/8/5x | 0.954 | 1.007 | 0.41 | 67.5 | 0.882 | 43 s | 2.2 GB |

Things tried and rejected (numbers from the same evaluator):
- long-read repeat resolution by read threading (X-node splitting):
  +0.1-0.6% GF but 2-12 misassemblies on the 1.5% ONT simulation -> off;
- collapsed-repeat copy expansion (`tail(pred) + R` per predecessor):
  +0.22% GF but +0.38% duplication -> off;
- final k = 121/127 for short reads: +0.08% GF, 4 misassemblies -> off;
- Poisson-significance requirement for tip/weak-branch removal: removed the
  misassemblies but left duplicated branches (dup +0.5-1%) -> off;
- long-read selection target 60 instead of 40: identical accuracy, +37% time;
- mercy k-mers for all long reads / all rounds: catastrophic (see above).

The remaining genome-fraction loss is almost entirely collapsed repeat
copies (only one copy of each repeat longer than k is assembled).

## Commands run during development

```
./build.sh
python3 ../tools/simsr.py ../sim/sr 1 150,100,70,50,35,25,15,8 ../dev/mini/refs/*.fna
python3 ../tools/simlr.py ../sim/lr.fastq.gz 7 0.015 120,90,60,45,35,25,18,12 ../dev/mini/refs/*.fna
python3 ../tools/simlr.py ../sim/lr_hard.fastq.gz 11 0.03 60,40,30,25,20,15,10,6 ../dev/mini/refs/*.fna
python3 ../tools/simlr.py ../sim/lr_deep.fastq.gz 23 0.012 600,450,300,220,180,120,90,60 ../dev/mini/refs/*.fna
python3 ../tools/simlr.py ../sim/lr_low.fastq.gz 31 0.012 60,8,5 Listeria.fna Lactobacillus.fna Staphylococcus.fna
run.sh ../dev/mini/manifest.tsv runs/out.fa 8
bin/kestrel sr runs/simsr.fa 8 ../sim/sr_1.fastq.gz ../sim/sr_2.fastq.gz
bin/kestrel lr runs/simlr.fa 8 ../sim/lr.fastq.gz
g++ -O2 -std=c++17 -o ../tools/eval ../tools/eval.cpp
../tools/eval runs/out.fa ../dev/mini/refs/*.fna
```
(the simulators and the evaluator are development-only and live outside the
tool directory; the references are never read by the tool).

Debug/experiment switches (environment variables, all off by default):
`KESTREL_K` (k list), `KESTREL_NOMERCY`, `KESTREL_NOBREAK`, `KESTREL_NOTRIM`,
`KESTREL_LRMERCYCOV` (default 10; 0 disables), `KESTREL_LRMERCYK` (default 21),
`KESTREL_SIG`, `KESTREL_NOJTRIM`,
`KESTREL_LR_TARGET` (default 40), `KESTREL_RESOLVE` (long-read repeat
resolution by read threading, X-node splitting), `KESTREL_EXPAND`
(collapsed-repeat copy expansion), `KESTREL_NOQSEL`, `KESTREL_DUMP`.

## Research notes

Design follows published ideas, re-implemented from the descriptions (no code
copied): iterative multi-k DBG and mercy k-mers (MEGAHIT, Li et al. 2015;
IDBA-UD, Peng et al. 2012), Bloom-filter singleton removal before counting
(BFCounter, Melsted & Pritchard 2011), local-coverage graph simplification
(metaSPAdes, Nurk et al. 2017), digital-normalisation-like subsampling
(Brown et al. 2012).
