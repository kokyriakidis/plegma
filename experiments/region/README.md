# Region cases: plegma's region rules on real reads, against the truth

Each case is plegma's exact input for one of pgphase's MSA regions of HG002 (HiFi). `tests/region_cases.mojo` runs a
case through `phased_region` or `clustered_region`; `tests/score_regions.py` scores its consensus against the truth
with [Aardvark](https://github.com/PacificBiosciences/aardvark) (PacBio, MIT). `pixi run test` runs the cases in
`tests/data/regions` on every core (`pixi run test-regions` runs them alone) and fails when any case gets more errors
than `expected.tsv` records.

## A case

It is FASTA, and the CLI's header words work for it:

- a `>ref` record. Its header carries `name=CHROM:BEG-END.K` (K counts repeats of a region pgphase computed again), the
  path and its parameters (`path=phased phase_set= spanning_only=`, or `path=clustered max_clusters= min_freq_f32=
  homopolymer=`) and pgphase's scoring (`match= mismatch= open1= extend1= open2= extend2=`). Its sequence is the
  region's CHM13 letters.
- one record per read, in pgphase's order, with `anchor= spans= strand= hap= ps= mapped=`. A read can have no letters.

Its scoring data sit beside the cases: `windows.fa.gz`, each case's CHM13 window (the region, 1,000 letters each side,
widened to hold every truth indel that can slide into the region) with `rb= re=` (the region in it) and `bench=` (the
benchmark's intervals in it), and `truth.tsv.gz`, the truth records in the window (window coordinates).

## Scoring

A case's errors are Aardvark's basepair errors (`truth_fn` plus `query_fp`, halved: each counts both haplotypes) over
its window. The query is one record for the region (plegma's consensus sequences as the alleles, phased `1|2`; one
consensus stands for both haplotypes) and the truth's records outside the region, as perfect calls. Aardvark compares
haplotype sequences, so a call that spells the truth's haplotypes scores 0 whatever its representation: an indel the
truth places past the region's end, a repeat expansion left- or right-aligned, a compound of an insertion and a SNP.

A truth deletion that crosses the region's end is shared with the neighbouring region: the case's record then spans
it, each haplotype's flanks spelled as the truth's around the consensus, so the region holds only its own part of the
deletion (chr6:77904579's 21,778 letters leave chr6:77923621-77926401 44 letters on one haplotype). The deletion is
tried at the truth's placement, at its repeat's ends, and where it leaves a consensus sequence's own share of its
letters in the region, with each pairing of the consensus sequences to the haplotypes. A span over a gap in the
benchmark is left as the region alone (Aardvark would judge none of it).

Another truth record outside the region can still be the region's own: it crosses an end, or the truth haplotype spells
the flank the same without it (it slides into the region). The case's score is the least over leaving out each subset
of its three nearest such records; `aardvark_cases.py` also reports the score with all of them left out.

Aardvark is a pixi dependency (`==1.2.0`; v1.0.0 silently drops alleles over 10,000 letters: chr19:7442632-7451822
scored 18,781 for a right consensus), with htslib's `bgzip` and `tabix`.

The model is `hifi_homopolymer_model.csv.gz` (pgphaseMojo's `data/hifi_homopolymer_model.csv`, md5 c2d54791…). It was
learnt from HG002's own chr20 reads with no truth set, so chr20 cases are circular for the homopolymer rules; the
held-out chromosomes are not.

## How they were made

1. `capture.sh CHROM OUT` (2026-12-03): runs pgphaseMojo on the gate's HG002 inputs, without `--arrays-bed` (assembly
   would replace the MSA in tandem arrays).
   - It needs a build carrying `pgphase_hook.patch`, against pgphaseMojo 500d2e4. That patch is local only, never
     merged.
   - With `PGPHASE_REGION_CASES` set, the hook writes plegma's inputs at the point pgphase calls it.
   - `named.fa` is OUT/cases/* in name order, each `>ref` header with `name=CHROM:<file name less .fa>` added.
   - `truth.py CASES CHROM OUT` appends the truth haplotypes where the truth spells them inside the region alone, for
     `diagnose.mojo`.
2. `region_cases MODEL --consensus --write runall.tsv named.fa` runs every case (MODEL: `hifi_homopolymer_model.csv.gz`;
   `-` for none).
   - `replay.py run1.tsv DEBUG` checks plegma's consensus against pgphase's own dump of the same run (`msa_*.tsv`).
   - Every case matched, except the first pass of a region pgphase computed twice: its dump keeps only the last pass.
3. `aardvark_cases.py ROOT CHROM 1000 OUT` scores every case of a chromosome (GIAB HG002 Q100 v5.0q on CHM13: the
   small-variant file, and the SV file's records of 50 letters or more that no small-variant record overlaps; the
   union of the two benchmark BEDs), and writes its scoring data.
4. `select.py ROOT SCORES OUT 40 CHROM...` picks the repository's set: every case inside the benchmark plegma gets
   wrong, every case where a region rule fires, and up to 40 exact cases per stratum (chromosome, path, homopolymer,
   het/hom truth, length), chosen by a hash of the name. `score_regions.py OUT RESULTS --write OUT/expected.tsv` then
   records their scores.

Captured on /mnt/sdb/plegma-bench/regions/<chrom> (named.fa, runall.tsv), scored on
/mnt/sdb/plegma-bench/aardvark/d_<chrom>. Cases wholly inside the benchmark, plegma f8338a2:

| Chromosome | Cases | Exact | Wrong | Errors | No consensus |
|---|---|---|---|---|---|
| chr18 | 43,980 | 43,769 | 211 | 11,611 | 0 |
| chr19 | 51,275 | 50,718 | 556 | 380,574 | 1 |
| chr20 | 38,922 | 38,730 | 189 | 3,076 | 3 |
| chr21 (held out) | 20,671 | 20,569 | 102 | 787 | 0 |
| chr12 (held out) | 86,253 | 85,801 | 448 | 58,698 | 4 |
| chr6 (held out) | 104,350 | 103,807 | 542 | 111,424 | 1 |

The earlier scorer (edit distance to truth haplotypes spelt inside the region alone) left out 6,667 of these cases (a
truth record crossing or touching the region's ends, or two records overlapping on a haplotype). Most of the errors
are the reads', not plegma's: regions lying in a truth deletion whose reads carry the region (the reads of another
copy), a haplotype with no reads, another copy's reads labelled onto a haplotype. Most of plegma's own are one letter
of a homopolymer or repeat length.

## pgphase's missed SNPs, traced (2026-12-04)

hap.py's missed SNPs in pgphaseMojo's HG002 run (/mnt/sdb/pgexp/ablate/base, chr18-21, inside the benchmark), each
traced to its MSA region (tables in /mnt/sdb/plegma-bench/snp_trace, with pgphaseMojo's session for the ones outside):

| Missed SNPs | Cause |
|---|---|
| 815 | in a region whose reads are missing or another copy's: no consensus, one where the truth is het, or one far from the truth haplotype's length |
| 319 | in a region whose consensus is wrong, but the reads of its label carry the consensus's version (another copy's reads, mostly chr19's segmental duplications) |
| 239 | outside every MSA region: missing reads or extra copies in pgphase's input (pgphaseMojo traced them) |
| 28 | a 1-4 letter length difference in a repeat longer than the reads resolve: the reads split about evenly |
| 12 | plegma's consensus where its reads carry the truth's version; half are near-ties |
| 8 | truth records over the region's end; 2 are truth artefacts (two records overlapping on one haplotype) |
| 2 | pgphase's depth gate (kept: off costs 27 errors) |

Judged by whole haplotypes: a consensus is right only if it spells the paired truth haplotype exactly (a window
around the SNP can match at a shifted place in a repeat). Of plegma's 12, one has a cause in plegma: likelihood
polishing summed over two groups of reads (chr18:73192934's hap 2: 18 reads of the haplotype, 14 of another copy) can
rise for a blend of both that no read carries. A rule requiring most reads to back each edit removed it but made 13
held-out cases worse and 2 better (it blocks the plurality's length in noisy repeats), so polishing is unchanged.

## Changing a region rule

1. Run the full sets before and after the change (`region_cases MODEL --consensus --write runall.tsv named.fa`, then
   `aardvark_cases.py`), all cores.
2. Judge the change on the held-out chromosomes: tune nothing on HG002 chr18–20 alone.
3. Run pgphaseMojo's gate and its HiFi benchmark on the new pin.
4. If the change is meant to move cases, rewrite `expected.tsv` (`score_regions.py --write`) in the same commit, and say
   which cases moved and why.
