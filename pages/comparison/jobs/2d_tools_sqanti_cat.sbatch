#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 06:00:00
# usage: sbatch -J STEM 2d_tools_sqanti_cat.sbatch
# SQANTI3 6.1 of the other tools' unguided assemblies of one sample against the CAT annotation ($PAGES_RUNS/cat/ref/SPECIES.genes.gtf: gene names from the CAT bed).
# The original also ran four Rustle / bambu arms of the 1 Dec runs; the page reads only these three (Rustle against CAT is in 3a_score.sbatch).
# Same call as artifact_refresh_2026-12-01/extra.sbatch and artifact_refresh_2026-11-16/sqanti/run.sbatch. Output: $PAGES_RUNS/cat/sqanti/STEM/ARM/x_classification.txt
set -uo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh; n=$SLURM_JOB_NAME; SP=$SQANTI_BIN; export PATH=$PAGES_PATH:$PATH
IFS=$'\t' read _ t b fa _ g < <(row samples.tsv $n)
IFS=$'\t' read _ ST FL IQ _ < <(row tools.tsv $n)
REF=$PAGES_RUNS/cat/ref/$t.genes.gtf; S=$PAGES_RUNS/cat/sqanti/$n; rm -rf $S; mkdir -p $S
[ -s $REF ] || { echo "missing input"; exit 1; }
one() { python3 $J/lib/prep.py $2 $S/$1.in.gtf 2> $S/$1.prep.log && (cd $S && PATH=$SP:$PATH sqanti3_qc.py --isoforms $S/$1.in.gtf --refGTF $REF --refFasta $fa --report skip -t 10 -d $S/$1 -o x > $S/$1.log 2>&1); echo "$1 exit $? $SECONDS s"; rm -f $S/$1.in.gtf; }
one stringtie $ST & one flair $FL & one isoquant $IQ &
wait; [ "$(ls $S/*/x_classification.txt | wc -l)" = 3 ] && touch $S/done; echo "end $SECONDS s"
