#!/bin/bash
# capture.sh CHROM OUT: plegma's exact inputs for every MSA region pgphase hands it on CHROM of HG002 (the gate's
# inputs, no --arrays-bed: assembly calls would replace the MSA in tandem arrays), one case file each in OUT/cases,
# and pgphase's own consensus per region in OUT/debug (msa_*.tsv, for replay.py's check). PGPHASE_BIN: a pgphaseMojo
# build carrying the local _dump_case hook (PGPHASE_REGION_CASES); see experiments/region/README.md.
set -eu
C=$1; O=$2
BIN=${PGPHASE_BIN:?a pgphase build with the case hook}
P=$HOME/Downloads/pgbam-experiments; W=/mnt/sdb/pgexp/whole; R=/mnt/sdb/pgexp/held/$C
rm -rf $O; mkdir -p $O/cases
export PGPHASE_REGION_CASES=$O/cases PGPHASE_REGION_CONTIG=$C
export PGPHASE_SITES=/mnt/sdb/pgexp/vcat3/g10.sites PGPHASE_GRAPH_CACHE=$P/hprc-v2.1-mc-chm13-eval.gbz.dromos
/usr/bin/time -f "%e s %M KB" $BIN --reads /mnt/sdb/pgexp/nimafull/HG002.full.v3.nima \
    --graph $PGPHASE_GRAPH_CACHE --sites $PGPHASE_SITES --reference $R/ref.fa \
    --hp-model /mnt/sdb/pgexp/pgm2/cpp4/hp_model.csv --out $O/pgphase --threads 10 \
    --tandem-bed $W/zones.bed --exclude-bed $W/exclude.bed --debug-dir $O/debug > $O/run.log 2>&1
echo "$C: $(tail -1 $O/run.log), $(ls $O/cases | wc -l) cases"
