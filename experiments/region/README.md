# Region cases: plegma's region rules on real reads, against the truth

Each case is plegma's exact input for one of pgphase's MSA regions of HG002 (HiFi), with the region's two truth
haplotypes. `tests/region_cases.mojo` runs a case through `phased_region` or `clustered_region` and scores it.
`pixi run test` runs the 5,124 cases in `tests/data/regions` on every core (`pixi run test-regions` runs them alone)
and fails when any case gets more errors than `expected.tsv` records.

## A case

It is FASTA, and the CLI's header words work for it:

- a `>ref` record. Its header carries `name=CHROM:BEG-END.K` (K counts repeats of a region pgphase computed again), the
  path and its parameters (`path=phased phase_set= spanning_only=`, or `path=clustered max_clusters= min_freq_f32=
  homopolymer=`) and pgphase's scoring (`match= mismatch= open1= extend1= open2= extend2=`). Its sequence is the
  region's CHM13 letters.
- one record per read, in pgphase's order, with `anchor= spans= strand= hap= ps= mapped=`. A read can have no letters.
- `>truth1` and `>truth2`, the truth haplotypes over BEG..END.

A case's errors are the edit distance of plegma's consensus sequences to the truth haplotypes, taking the better of
the two pairings; one consensus stands for both haplotypes. The model is `hifi_homopolymer_model.csv.gz`
(pgphaseMojo's `data/hifi_homopolymer_model.csv`, md5 c2d54791…). It was learnt from HG002's own chr20 reads with no
truth set, so chr20 cases are circular for the homopolymer rules; the held-out chromosomes are not.

## How they were made (2026-12-03)

1. `capture.sh CHROM OUT`: runs pgphaseMojo on the gate's HG002 inputs, without `--arrays-bed` (assembly would replace
   the MSA in tandem arrays).
   - It needs a build carrying `pgphase_hook.patch`, against pgphaseMojo 500d2e4. That patch is local only, never
     merged.
   - With `PGPHASE_REGION_CASES` set, the hook writes plegma's inputs at the point pgphase calls it.
2. `truth.py CASES CHROM OUT`: appends the truth haplotypes (GIAB HG002 Q100 v5.0q on CHM13: small variants, plus SVs of
   50 letters or more from the SV file). It leaves out a case the truth cannot spell exactly: outside either benchmark
   BED, a `.` allele, a record crossing or inserting at the region's ends, or records overlapping on one haplotype.
3. `region_cases MODEL - --consensus --write run1.tsv all.fa` runs every case.
   - `replay.py run1.tsv DEBUG` then checks plegma's consensus against pgphase's own dump of the same run (`msa_*.tsv`).
   - Every case matched, except the first pass of a region pgphase computed twice: its dump keeps only the last pass.
4. `select.py ROOT OUT 40 CHROM...`: picks the repository's set. That is every case plegma gets wrong, every case where
   a region rule fires, and up to 40 exact cases per stratum (chromosome, path, homopolymer, het/hom truth, length),
   chosen by a hash of the name.

Captured on /mnt/sdb/plegma-bench/regions/<chrom> (scored/, all.fa, run1.tsv). Scored cases and plegma f8338a2's
results:

| Chromosome | Cases scored | Exact | Errors |
|---|---|---|---|
| chr18 | 43,135 | 42,958 | 1,132 |
| chr19 | 50,234 | 49,823 | 10,713 |
| chr20 | 38,102 | 37,943 | 518 |
| chr21 (held out) | 20,167 | 20,083 | 714 |
| chr12 (held out) | 84,749 | 84,386 | 1,941 |
| chr6 (held out) | 102,397 | 101,974 | 7,349 |

The truth-scorable regions rarely reach the thin-cluster and polish rules (1 and 3 cases): those fire mostly in
regions outside the benchmark BEDs. The phased top-up fires in 89.

## Changing a region rule

1. Run the full sets (`region_cases MODEL - /mnt/sdb/plegma-bench/regions/<chrom>/all.fa`, all cores) before and after
   the change.
2. Judge the change on the held-out chromosomes: tune nothing on HG002 chr18–20 alone.
3. Run pgphaseMojo's gate and its HiFi benchmark on the new pin.
4. If the change is meant to move cases, rewrite `expected.tsv` (`--write`, first five columns) in the same commit,
   and say which cases moved and why.
