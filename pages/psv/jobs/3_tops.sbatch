#!/bin/bash
#SBATCH -p singlenode -N1 -t 00:30:00 -J psv_tops --array=0-7
# splice:hq only, one error rate per task: per read the ms of the primary and of its next best places -> $PSV_RUN/tops/splice_hq.RATE.tsv
set -euo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh
x=splice_hq.${RATES[$SLURM_ARRAY_TASK_ID]}; mkdir -p $PSV_RUN/tops; cd $PSV_RUN/tops
for i in $(seq 0 17); do python3 $J/tops.py $PSV_RUN/tpl.pkl ../full/$x/a.bam $x.p$i $i 18 || echo "FAILED $x $i" & done; wait
cat $(seq -f "$x.p%g" 0 17) > $x.tsv; rm $x.p*; echo "$x $(wc -l < $x.tsv) $SECONDS s"
