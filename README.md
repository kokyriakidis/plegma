# plegma

Fast, accurate partial order alignment (POA) of DNA: consensus sequences, multiple sequence alignments and POA
graphs, as a command line tool and as a library for C, C++, Python and Mojo.

*πλέγμα* (plegma) is Greek for a woven mesh or lattice, which is what a POA graph is: sequences threaded into one
another where they agree.

plegma is built for the consensus problems inside genome tools:

- **Read consensus** (`plegma poa`): abPOA's flags and output, followed by polishing that fixes most of the errors a
  POA consensus makes in tandem repeats and homopolymer runs, and optionally a homopolymer run-length model.
- **Local assembly**: reads fixed at one anchor or both, as an assembler collects them between two anchors, with
  each read's strand fed to the run-length model.
- **Haplotypes**: several consensus sequences of one read set (clustered, or two from reads already phased), with
  each read's CIGAR to its haplotype, for a diploid variant caller.
- **Reference-anchored MSA** (`plegma ref`): a pangenome region's alleles aligned to its reference allele the way
  minimap2 and dipcall write differences, so the MSA's variants match a truth set's representation.

## Results

| Task | Data, truth | plegma | Alternatives |
|---|---|---|---|
| shasta2 local assembly consensus | HG002 ONT R10.4.1 chr21 assembly, errors against HG002 v1.1 (lassen) | **6,746** | msa1 7,353; abPOA (default) 11,302 |
| pgphase het calls in noisy regions | HG002 HiFi chr12, 18, 20 against v1.1: false / wrong / missed hets | **190 / 679 / 527** | abPOA 1,345 / 2,134 / 1,130 |
| Read consensus | 180 read sets simulated from real VNTR haplotypes, errors against truth | **8** | abPOA 357 |
| Pangenome region MSA (`ref -F`) | HPRC graph chr20 / chr18 realigned by pgrealign, HG002 structural F1 | **0.739 / 0.728** | pgrealign's star 0.614 / 0.643 |

Details, versions and how each number was made are under [Benchmarks](#benchmarks).

## Building

plegma builds with [pixi](https://pixi.sh), which fetches the pinned Mojo nightly. It is developed and tested on
Linux x86-64. Its pairwise alignment comes from [karan](https://github.com/kokyriakidis/karan) and its FASTA/FASTQ
reading from [sporos](https://github.com/kokyriakidis/sporos), both git submodules.

```sh
git clone --recurse-submodules https://github.com/kokyriakidis/plegma
cd plegma
pixi run build-cli    # the command line tool: build/plegma
pixi run build-capi   # the shared library: build/libplegma.so (with the Mojo runtime beside it)
pixi run build-static # the static library: build/libplegma.a (no Mojo runtime needed; Linux)
```

## Command line

```
plegma <poa|ref> [options] <in.fa/fq> > out
```

Input is one FASTA or FASTQ file (gzip is fine). `-r` picks the output: `0` consensus FASTA (default), `1` MSA FASTA,
`2` both, `3` GFA, `4` GFA with the consensus path. `plegma -h` lists every option.

### `plegma poa`

```sh
plegma poa reads.fa > consensus.fa                      # polished consensus
plegma poa -r 1 reads.fa > msa.fa                       # the MSA
plegma poa -d 2 reads.fa > haplotypes.fa                # up to two consensus sequences
plegma poa -N -H HomopolymerModel.csv la.fa > cons.fa   # a local assembly, with a run-length model
```

The flags, defaults and alignment modes (`-m` 0 global, 1 local, 2 extension) are abPOA's.

| Option | Default | Meaning |
|---|---|---|
| `-M -X -O -E` | `2 4 4,24 2,1` | match, mismatch, gap open and extend (two pieces: a gap of g costs min(O1 + g E1, O2 + g E2)) |
| `-b -f -B` | `10 0.01 64` | adaptive band: b + f L letters either side of the best cells, capped at B (`-B -1`: no cap, as abPOA) |
| `-p` / `-L` / `-n` | `-p` | order: abPOA's guide order (minimizer similarity; ties by the reads, so input order does not matter), longest first, or input order |
| `-S` / `-N` | `-S` | each sequence pinned to the consensus so far at minimap2's chained seeds (DP only between pins), or aligned to the whole graph |
| `-P` | `50,20` | polishing rounds: by edit distance, then by pair-HMM likelihood (`0,0` off) |
| `-H FILE` | | homopolymer model (shasta2's csv): every run takes its most likely length given the reads' |
| `-d` `-q` | `1 0.25` | at most d consensus sequences; the smallest share of reads a cluster needs |
| `-c` | `5` | a one-sided assembly stops where fewer reads go on |
| `-s` | | try reverse complements of poorly scoring sequences |
| `-i FILE` | | start from an existing MSA |
| `-l` | | the input is a list of files, each aligned on its own (parallelized across `-t` threads) |
| `-t INT` | `1` | worker threads for parallel stages (bit-exact with `-t 1`) |
| `--batch INT` | `1` | snapshot mini-batch size for parallel single-locus POA (`1` strict sequential; `> 1` deterministic across `-t`) |

Pinning (`-S`) pays on long, divergent sequences such as a pangenome region's alleles; on reads of one place it only
costs time, so local assembly uses `-N`.

**Local assembly reads.** Words in a read's FASTA header say where it is fixed and on which strand it was read:

```
>read1 anchor=both strand=0     spans both anchors (the default)
>read2 anchor=left strand=1     starts at the left anchor, ends anywhere; reverse-complemented to the consensus
>read3 anchor=right             ends at the right anchor
```

Reads fixed at one anchor are aligned from that end to anywhere and may grow the graph past the other end. When no
read spans both anchors, each side is assembled and the two joined where they overlap; a side alone stops where
fewer than `-c` reads go on (a telomere). A one-sided read much further from the spanning reads' consensus than they
are (another repeat copy sharing the anchor) gets no vote. A read given as spanning whose first or last 100 letters
most reads anchored at that end disagree with (anchored by counting letters to the anchor, say) is taken as anchored
at its other end alone, or, at neither, gets no vote. The strand matters only with `-H`.

### `plegma ref`

```sh
plegma ref -F flanks.fa -t 8 -r 1 alleles.fa > msa.fa
```

The first sequence is the reference. Every other is aligned to it alone at minimap2's asm5 costs, gaps
left-normalized, its letters placed in the reference's columns, and insertions at the same place aligned to each
other, so a copy-number change stays one event. With `-F` (a FASTA of the reference's left and right flanks) each
alignment is pinned where minimap2 would pin it at dipcall's settings and is exact between the pins, so differences
are written as dipcall-made truth sets write them. `--preset pgrealign` switches to pgrealign's scoring
(`M=8, X=16, O=16,96, E=8,1`); `-M`, `-X`, `-O` and `-E` override the preset directly; `--no-fallback` disables
asm5's divergent-sequence fallback; `--max-cells INT` auto-self-pins unpinned pairs exceeding `INT` DP cells.
`-t` sets the number of threads.

### Errors and tracing

A bad option, value or input file stops the command with one line on stderr (`plegma: ...`) and exit status 1.

`PLEGMA_TRACE` shows why a result came out as it did: the decisions behind it, one line each on stderr, for the
topics named (comma-separated) or `all`. It works the same through the library and the C API.

| Topic | Lines |
|---|---|
| `poa` | reads by anchor, order and pinning; another copy's one-sided reads; reverse-complemented reads; with no spanning read, where the two sides joined (or why not) |
| `pins` | each chain's seeds, the pins kept, the DP windows |
| `polish` | reads and outliers, each round's summed edit distance and edits (or the round reverted), each stage's length |
| `clustered` | the first split, reads moved per refinement, each pair of clusters merged or kept apart, and why |
| `phased` | where the unlabelled reads went |
| `reference` | sequences and mode, the fallback costs taken or not |

```sh
PLEGMA_TRACE=poa,polish plegma poa -N la.fa > cons.fa
```

## Library

`pixi run build-capi` builds `build/libplegma.so` (and `pixi run build-static` builds `build/libplegma.a`). Every
call matches the corresponding `plegma` CLI output byte for byte.

| Capability | CLI | C (`plegma.h`) | C++ (`plegma.hpp`) | Python (`plegma.py`) | Mojo (`plegma`) |
|---|---|---|---|---|---|
| Single-locus consensus (`-r 0`) | `plegma poa` | `plegma_consensus` | `plegma::consensus` | `plegma.consensus` | `consensus` |
| Clustered haplotypes (`-d`) | `plegma poa -d` | `plegma_clustered_consensus` | `plegma::clusteredConsensus` | `plegma.clustered_consensus` | `clustered_consensus` |
| Phased haplotypes | | `plegma_phased_consensus` | `plegma::phasedConsensus` | `plegma.phased_consensus` | `phased_consensus` |
| Multi-locus parallel batch | `plegma poa -l` | `plegma_*_batch` | `plegma::*Batch` | `plegma.*_batch` | `*_batch` |
| Reusable per-thread buffers | | `plegma_scratch` (`*_with_scratch`) | `plegma::Scratch` | `plegma.Scratch` | `ConsensusScratch` |
| POA MSA (`-r 1`) | `plegma poa -r 1` | `plegma_msa` | `plegma::msa` | `plegma.msa` | `poa` + `Graph.msa` |
| POA GFA (`-r 3` / `-r 4`) | `plegma poa -r 3/4` | `plegma_gfa` | `plegma::gfa` | `plegma.gfa` | `write_gfa` |
| Reference-anchored MSA (`ref`) | `plegma ref` | `plegma_ref_msa` | `plegma::refMsa` | `plegma.ref_msa` | `on_reference` |
| Diploid caller region rules | | | | | `clustered_region`, `phased_region` |

- **Threads & batching**: every call is re-entrant, whatever `threads` each asks for; a homopolymer model is loaded
  once and shared read-only by every thread. Callers assembling many windows in a loop can reuse a per-thread `plegma_scratch` (`plegma::Scratch` in C++,
  `plegma.Scratch` in Python, `ConsensusScratch` in Mojo) to avoid reallocating buffers across calls, or pass many
  independent loci at once to `plegma_*_batch` (`plegma::consensusBatch` / `clusteredConsensusBatch` /
  `phasedConsensusBatch` in C++, `plegma.*_batch` in Python and Mojo) to parallelize across `threads` with one scratch
  per worker.
- **Errors**: wrong arguments and failures come back as messages (C), `std::runtime_error` (C++) or `plegma.Error`
  (Python), never an abort.
- **Input**: letters other than A, C, G, T are read as N; empty reads are allowed (adjacent anchors), and where most
  reads on both anchors are empty the consensus is empty; reads with more than 30% edits to the consensus shape the
  graph but are left out of polishing.
- **Compatibility**: `plegma_options` starts with its own size, so a tool built against an older `plegma.h` keeps
  working with a newer library. `plegma_version()`, `plegma::version()`, `plegma.version()` and `plegma --version`
  give the version.

### C++

`capi/plegma.hpp` is header-only (C++17) over `capi/plegma.h`. No homopolymer model is required to start:

```cpp
#include "plegma.hpp"

std::vector<plegma::Read> reads = {
    {"ACGTACGTACGT", plegma::Anchor::Both},
    {"ACGTACGT", plegma::Anchor::Left},
};
// Local assemblies turn off seed-chaining pins (`pinned(false)`).
plegma::Options opts = plegma::Options().pinned(false).threads(4);
std::vector<std::string> parts = plegma::consensus(reads, nullptr, opts);

// Optional empirical run-length polishing (decompress a bundled model from models/ first; see models/README.md):
// e.g., gzip -dc models/pacbio-revio-hifi-2026.csv.gz > pacbio-revio-hifi-2026.csv
//       gzip -dc models/ont-r10.4.1-sup5.0.0.csv.gz > ont-r10.4.1-sup5.0.0.csv
plegma::Model model = plegma::Model::load("pacbio-revio-hifi-2026.csv");
std::vector<plegma::Read> stranded = {{
    "ACGTACGT", plegma::Anchor::Both, plegma::Strand::Forward,
}};
std::vector<std::string> polished = plegma::consensus(stranded, &model, opts);
```

**Reusing scratch across windows, haplotypes, batches, MSA, GFA, and `refMsa`:**

```cpp
// One Scratch per caller thread avoids reallocating POA/polishing buffers across windows:
plegma::Scratch scratch;
auto one = plegma::consensus(reads, &model, opts, &scratch);

// Diploid haplotypes (clustered or phased):
plegma::Clustering cl = plegma::clusteredConsensus(reads, &model, opts, /*maxClusters=*/2, /*minFreq=*/0.25f, &scratch);
// cl.consensus[k], cl.members[k], cl.joined[k], cl.placements[r].{cluster, cigar, cost, margin, reversed}
std::vector<int> haps(reads.size(), -1); // 0, 1, or -1 (unlabelled)
plegma::Clustering ph = plegma::phasedConsensus(reads, haps, &model, opts, &scratch);

// Multi-locus parallel batch (longest locus first across opts.threads, pooled Scratch per worker):
std::vector<std::vector<plegma::Read>> batch = {reads, reads};
auto batchCons = plegma::consensusBatch(batch, &model, opts);
auto batchCl   = plegma::clusteredConsensusBatch(batch, &model, opts);

// POA MSA, GFA 1.0, and reference-anchored MSA:
std::vector<std::string> msaRows = plegma::msa(reads, opts, &scratch);
std::string graphGfa             = plegma::gfa(reads, /*includeConsensus=*/true, opts, &scratch);
std::vector<std::string> refRows = plegma::refMsa({"ACGTACGT", "ACGTTTACGT"}, opts);
// Or pinned between reference flanks:
// std::vector<std::string> refPinned = plegma::refMsa(alleles, leftFlank, rightFlank, opts);
```

**CMake integration (`find_package`):**

```cmake
find_package(plegma 0.5 CONFIG REQUIRED PATHS <plegma>/capi)
target_link_libraries(mytool PRIVATE plegma::plegma)   # shared build/libplegma.so
# Or static executable / no runtime .so dependencies (after `pixi run build-static`):
# target_link_libraries(mytool PRIVATE plegma::static)
```

By hand: `c++ -std=c++17 -O2 -I<plegma>/capi mytool.cpp -L<plegma>/build -lplegma -Wl,-rpath,<plegma>/build -pthread`.
`build-capi` copies the Mojo runtime libraries beside `libplegma.so`, where it finds them by its run path
(`$ORIGIN`), so `build/` alone is what a tool links against and ships: no pixi environment at run time, glibc 2.35
and libstdc++ of GCC 12 or newer.

### C

Include `capi/plegma.h`, initialize `plegma_options` with `plegma_options_init(&opts)`, call `plegma_consensus` /
`plegma_clustered_consensus` / `plegma_msa` / `plegma_gfa` / `plegma_ref_msa`, check `plegma_result_error(res)`,
read sequences via `plegma_result_parts` + `plegma_result_sequence`, and free with `plegma_result_free(res)`.

```c
plegma_options opts;
plegma_options_init(&opts);
opts.pinned = 0;
plegma_result* res = plegma_consensus(n, seqs, lens, anchors, strands, NULL, &opts);
if (const char* err = plegma_result_error(res)) { /* handle err */ }
for (size_t i = 0; i < plegma_result_parts(res); i++) {
    size_t len = 0;
    const uint8_t* seq = plegma_result_sequence(res, i, &len);
}
plegma_result_free(res);
```

### Static library

`pixi run build-static` builds `build/libplegma.a`, the same C API for static linking: a static executable
(`-static`) or a shared library (the code is position independent), with no Mojo runtime at run time. Mojo's
runtime only ships as shared libraries, so `capi/plegma_static_runtime.c` implements the 12 runtime functions the C
API calls (memory, the profiling and stack trace hooks, and the CPU threads `parallelize` uses) with libc and
pthreads. On x86-64 it is built for x86-64-v3 (AVX2), so it runs on machines other than the build machine;
`PLEGMA_TARGET_CPU=native` (or another CPU) chooses otherwise. `pixi run test-static` runs the C API tests and a
threaded test linked `-static`.

```sh
c++ -static -I<plegma>/capi mytool.cpp <plegma>/build/libplegma.a -pthread
```

With CMake, `plegma::static` in place of `plegma::plegma`.

### Python

`python/plegma.py` is pure ctypes over `libplegma.so`. Install editable with `pip install -e .` (uses
`pyproject.toml`) or add `python/` to `PYTHONPATH`. The library is resolved in order from `$PLEGMA_LIBRARY`,
`../build/libplegma.so`, or `libplegma.so` on the system dynamic library path.

```python
import plegma

parts = plegma.consensus(["ACGTACGT", "ACGTAC"], anchors=["both", "left"], pinned=False)
# Optional model (decompress from models/ first, e.g. pacbio-revio-hifi-2026.csv.gz or ont-r10.4.1-sup5.0.0.csv.gz):
model = plegma.Model.load("pacbio-revio-hifi-2026.csv")
with plegma.Scratch() as scratch:
    two = plegma.clustered_consensus(reads, model=model, max_clusters=2, min_freq=0.25, pinned=False, scratch=scratch)
    rows = plegma.msa(reads, pinned=False, scratch=scratch)
    gfa_text = plegma.gfa(reads, include_consensus=True, pinned=False, scratch=scratch)
    ref_rows = plegma.ref_msa(alleles, flanks=(left_flank, right_flank), threads=4)
```

### Mojo

`plegma.consensus(seqs^, anchors, strands, ConsensusOptions(), model)` is the function behind the others.
`plegma/__init__.mojo` lists the package's public API: the graph and its aligner, pinned alignment, polishing, the
homopolymer model, clustering and `on_reference`.

### Options

`plegma_options` (C, filled with defaults by `plegma_options_init`), `plegma::Options` (C++) and keyword arguments
(Python) carry `plegma poa`'s options:

| Field | CLI | Default |
|---|---|---|
| `polish_rounds`, `likely_rounds` | `-P` | 50, 20 |
| `pinned` | `-S` / `-N` | 1 (a local assembler sets 0) |
| `min_cover` | `-c` | 5 |
| `match`, `mismatch`, `gap_open1`, `gap_extend1`, `gap_open2`, `gap_extend2` | `-M -X -O -E` | 2, 4, 4, 2, 24, 1 |
| `band_b`, `band_f`, `band_max` | `-b -f -B` | 10, 0.01, 64 |
| `noise_run` | | 3 (clustered: clusters apart only by single letters in runs this long are one) |
| `two_lengths_db` | | 15 (clustered and phased, with a model: how much better two run lengths must explain the reads) |
| `threads` | `-t` | 1 (worker threads for parallel stages; bit-exact across thread counts) |
| `batch_size` | `--batch` | 1 (snapshot mini-batch size for parallel single-locus POA; `> 1` deterministic across `threads`) |
| `strand` | `-s` | 0 (1 tries reverse-complementing poorly scoring spanning reads; C++ `Options::strand(bool)`) |
| `order` | `-p`/`-L`/`-n` | 1 (`PLEGMA_ORDER_GUIDE`; `0` `INPUT`, `2` `LONGEST`; C++ `Options::order(Order)`) |
| `mode` | `-m` | 0 (`PLEGMA_MODE_GLOBAL`; `1` `LOCAL`, `2` `EXTENSION`; C++ `Options::mode(Mode)`) |

### Haplotypes

For a diploid caller (abPOA's `-d`):

- `plegma_clustered_consensus` (C++ `plegma::clusteredConsensus`, Python `plegma.clustered_consensus`) gives up to
  `max_clusters` consensus sequences of one read set, each from the reads nearest it; a cluster under `min_freq` of
  the reads joins another.
- `plegma_phased_consensus` (`plegma::phasedConsensus`, `plegma.phased_consensus`) gives the two consensus sequences
  of reads already phased. A read of neither haplotype (-1) builds as well: on the haplotype whose letters it carries
  where the two differ (each spelling there carried by a quarter of the reads, or by 3 of its own haplotype's
  labelled reads and three quarters of them), on both where it covers no such place, on neither where it carries as
  many of each. A phase set ending inside the window then no longer leaves a haplotype pieced together from its few
  labelled reads there. With no labelled read both haplotypes are the unlabelled reads' consensus; a haplotype no
  read is labelled with is made from the unlabelled reads (a phase set covering one haplotype leaves the other's
  reads unlabelled).

Both return each cluster's reads and each read's CIGAR to its cluster's consensus. A read on neither anchor
(`PLEGMA_ANCHOR_INSIDE`) builds nothing and is only aligned within a cluster. With a model, every homopolymer run two
consensus sequences differ by (found by an affine alignment of the two, whatever else they differ by) takes two
lengths only where two explain the reads `two_lengths_db` better than one, else the one length in both; clusters
apart by such runs alone are merged (without a model, unless one differs by more than one letter): read length
errors in runs split one haplotype's reads far more often than a true difference does. A read's run length is the
letters between the two it aligns to the run's flanks. Likewise, clusters apart by one short tandem repeat unit need
30% of the reads. Reads move between clusters at a substitution 5, a letter slipped in a run 3, so a SNP beside a run
keeps its reads together.

A diploid caller's region (Mojo only, `plegma.region`, moved from pgphaseMojo's MSA stage) adds the rules that pick
the reads. `phased_region` takes one phase set's labelled reads and, where a haplotype has fewer than 8, the unlabelled
ones too. `clustered_region` clusters the spanning reads. A cluster of fewer than 2 mapped reads stands only when reads
over one end of the region fit it better (karan, by a margin) and, short of phasing labels that put the two clusters on
different haplotypes, are not too few for even haplotypes (binomial, 1e-3); otherwise the spanning reads are clustered
again with 2 reads a cluster at least. A two-cluster call with fewer than 10 spanning reads in a cluster is made
again with the reads over one end, when such reads fit each consensus.

## How it works

- **Alignment**: each sequence is aligned to the graph under abPOA's scoring and adaptive band, capped at 64
  letters either side; memory follows the band, not the graph times the sequence. By default sequences join in
  abPOA's guide order and are pinned to the consensus so far as minimap2 pins an alignment (its seeds and chain, pins
  only on k-mers unique in both), with the DP only between pins.
- **Polishing**: one-letter and whole-repeat-unit edits to the consensus are kept while they lower the reads' summed
  edit distance to it, then while they raise the reads' likelihood under a pair HMM.
- **Homopolymer model**: with shasta2's empirical run-length model, every run of two or more letters takes its most
  likely length given the reads' lengths there, each read on its own strand, as shasta2's msa1 repair does. A read
  votes on a run only when it has the letters on both sides of it (at the consensus's first or last letter, on
  its one side). On error-free reads the ONT model lengthens long runs (a read's T22 is more likely a T23 misread).
- **Reference MSA**: `on_reference` aligns each allele exactly to the reference (or between minimap2's pins, from a
  port of its asm5 seeding and chaining, `plegma/pins.mojo`).

## Benchmarks

### shasta2

shasta2's `Plegma` local assembly method calls the library in-process when configured with
`-DPLEGMA_DIR=<plegma checkout>` (github.com/kokyriakidis/shasta2, branch `la7-dump`). The Final assembly graph of
an HG002 ONT R10.4.1 chr21 run was reassembled with each consensus method, then scored by
[lassen](https://github.com/paoloshasta/lassen) against HG002 v1.1 (65 mappings, 83.3 Mb aligned). plegma at
b79be10 (Mojo 1.3; the assembly byte for byte that of ec91345), with the R10.4.1 homopolymer model, unpinned:

| Consensus | Errors | Mismatches | Insertions | Deletions | vs default |
|---|---|---|---|---|---|
| abPOA (shasta2's default) | 11,302 | 76 | 1,891 | 9,335 | |
| shasta2's msa1 repair | 7,353 | 52 | 3,488 | 3,813 | −34.9% |
| **plegma** | **6,746** | **51** | **3,213** | **3,482** | **−40.3%** |

Over the 25 longest segments: abPOA 11,046, msa1 7,194, plegma 6,578 (better than the default in 21 segments, worse
in 1). Most of what remains is runs of 10 or more letters at the reads' information limit.

Speed at b79be10 (Mojo 1.3; 10 threads, the best of 3 interleaved runs on a quiet machine): the whole reassembly takes
0:20 wall, 141 s CPU and 2.8–3.0 GB with plegma, 0:30, 222 s and 3.6–3.7 GB with abPOA. Per local assembly (measured at
005e225), in one process, on 2,093 of them (every 17th that reaches a consensus method), each routed as shasta2's
default routes it, with plegma given every read and the model:

| shasta2's default sends it to | Local assemblies | shasta2's default | plegma |
|---|---|---|---|
| abPOA (6+ spanning reads, up to 5 kb) | 1,638 | 8.10 s | 3.53 s |
| theseus, spanning reads (over 5 kb) | 22 | 2.42 s | 2.19 s |
| theseus, every read (under 6 spanning) | 433 | 0.161 s | 0.135 s |
| **Total** | **2,093** | **10.69 s** | **5.86 s** |

Peak memory over all 2,093 is 288 MB for the default against 152 MB for plegma. On abPOA's own input for all of them
(spanning reads alone), abPOA takes 30.7 s and a 6.0 GB peak. The band cap (`-B 64`) leaves this assembly byte for
byte the same and cuts the cells of its long local assemblies 2.6-fold.

### pgphase

[pgphase](https://github.com/kokyriakidis/pgphase) uses the haplotype calls as its default MSA (`--msa abpoa` for
abPOA). At pgphase 6a03ef2 (plegma be505b6), on HG002 HiFi chr12, chr18 and chr20 against the v1.1 truth, both MSAs
scored on the het calls of the same noisy regions, with a HiFi homopolymer model learnt on chr20 (`two_lengths_db` 5
on reads already phased, 8 when clustering them all):

| MSA | True het | False het | Wrong het | Missed het | Phased correct | Discordant | Unphased |
|---|---|---|---|---|---|---|---|
| abPOA | 33,026 | 1,345 | 2,134 | 1,130 | 1,036,198 | 5,194 | 913 |
| **plegma** | **35,038** | **190** | **679** | **527** | **1,036,841** | **4,416** | 1,048 |

pgphase writes plegma's hets unphased where the reads are too noisy to phase them (HiFi reads a long homopolymer one
letter short as often as not); abPOA's would need the reads, since writing them adds 420 false hets for 150 true.

### Read consensus

`experiments/msa/accuracy.py` at b79be10 (Mojo 1.3; every consensus as at 0737184), default options: each consensus
scored by its edit distance to the truth. The VNTR sets are 10 or 30 full-length reads of a real VNTR haplotype from
vntr-eval (`experiments/msa/vntr_reads.py`) at 1%, 5% or 10% errors, substitutions, insertions and deletions alike. The
simulated sets are 10, 50 or 200 reads of random 0.5, 2 or 10 kb sequences, with uniform errors (1–15%) or
homopolymer-biased indels (5% or 10%).

| Read sets | plegma errors | plegma exact | abPOA errors | abPOA exact |
|---|---|---|---|---|
| 180 VNTR read sets | **8** | **174** | 357 | 122 |
| 54 simulated sets | **60** | **43** | 458 | 27 |

On simulated local assemblies (`experiments/msa/anchored.py`, at b79be10) plegma reproduces 5 kb truths exactly in
0.08–0.16 s and 21–26 MB, where pericles (theseus-lib's consensus branch), which needs a spanning read, takes 9 to 34 s
and leaves up to 26 errors.

### Pangenome region MSA

Spliced into chr20 and chr18 of the HPRC graph by [pgrealign](https://github.com/benedictpaten/pgrealign)
(`experiments/chr20`), `ref -F`'s graphs genotype HG002 better than pgrealign's own star MSA. At b79be10 (Mojo 1.3),
whose MSAs of all 14,510 chr20 and 17,824 chr18 regions are those of ec91345, where they were scored:

| Structural F1 | plegma `ref -F` | pgrealign star |
|---|---|---|
| chr20 | **0.739** | 0.614 |
| chr20 repeats | **0.705** | 0.556 |
| vntr-eval hard set | **0.468** | 0.347 |
| chr20, truvari refine | **0.766** | 0.667 |
| hard set, truvari refine | **0.490** | 0.385 |
| chr18 | **0.728** | 0.643 |
| chr18 repeats | **0.690** | 0.584 |
| chr18, truvari refine | **0.764** | 0.700 |

truvari refine scores haplotypes however their records are split. On the five largest chr20 VNTRs (b79be10, one thread)
`ref -F` is 14–31 times faster than abPOA's MSA (`-r 1`) in a 33rd to a 270th of its memory (5.4 s and 0.5 GB against
135 s and 56 GB on the largest). In `poa`, the default pinning gives the same consensus as aligning in input order to
the whole graph (`-n -N`), better allele MSAs (pgrealign qc pair F1 0.872 against 0.864 on 377 chr20 regions), and on
the largest chr20 VNTR is 3.5 times faster in a fifth of the memory (16 s and 0.45 GB against 57 s and 2.4 GB), though
slower on two of the next four.

## Development

```sh
pixi run test         # every unit test, in parallel on all cores, then 5,869 real HG002 regions scored against the truth
pixi run test-regions # the real regions alone (experiments/region/README.md)
pixi run test-capi    # C/C++ API: threads sharing a model, wrong arguments, empty and odd reads
pixi run test-static  # static library + parallel worker runtime checks
pixi run test-python  # Python bindings
pixi run test-all     # release gate: test, test-capi, test-static, test-python, and 300 fuzz cases
pixi run fuzz         # random inputs through every option combination, every output checked
pixi run format       # mojo format, 120 columns
```

| Path | Contents |
|---|---|
| `plegma/` | the library (Mojo); `__init__.mojo` lists the public API (including `write_gfa`) |
| `cli/` | the `plegma` command |
| `capi/` | C API (`plegma.h`), C++ wrapper (`plegma.hpp`), CMake package (`plegmaConfig*.cmake`), tests |
| `pyproject.toml` | editable/standard Python package metadata (`pip install -e .`) |
| `python/` | Python bindings and their tests |
| `tests/` | unit tests (`run.sh`); `region_cases.mojo` and `data/regions`, real regions scored against the truth |
| `experiments/` | benchmarks and evaluation harnesses (`msa`, `chr20`, `region`, `validate`) |
| `docs/` | design notes and research reports |
| `deps/` | karan and sporos (submodules) |

## License

MIT
