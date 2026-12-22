#!/bin/bash
#SBATCH -p spr1tb -N1 -n1 -c 104 -t 04:00:00 -o %x.%j.out
# after steps.sbatch, when its all.log says "multi-copy extension FAILED": on 250 GB the all-vs-all of 116,532 loci was killed (`all` still exits 0). The copies stage again, 1 TB node
set -u; : "${PAGE_RUN:?run root} ${PAGE_CODE:?Rustle checkout} ${PAGE_BIN:?folder of the release binaries} ${DATA:?data root}"; O=$PAGE_RUN/steps
export PYTHONDONTWRITEBYTECODE=1
bash $PAGE_CODE/tools/rustle_pipeline.sh copies --bam $PAGE_RUN/bam/A119b_all.bam --fasta $DATA/home_moved/data/chm13/chm13v2.0.fa --out $O/all/g --bin $PAGE_BIN --threads 72 > $O/copies.log 2>&1; echo "copies exit $? at $SECONDS s"
if grep -hE "FAILED|failed" $O/copies.log; then exit 1; fi
