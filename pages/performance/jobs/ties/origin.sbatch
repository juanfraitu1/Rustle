#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 02:00:00 -o log/origin.%j.out
. /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rules_run/env
cd /anvme/workspace/v138da13-rustle/ties_and_rules_2026-12-31; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for t in "$@"; do ( IFS=$'\t' read -r _ b f _ r < <(grep "^$t	" $RUSTLE_REPO/pages/comparison/jobs/quant/samples.tsv); b=$(eval echo $b) f=$(eval echo $f) r=$(eval echo $r)
 python3 origin.py $b $f $r 1000000 origin/$t 24 > origin/$t.log 2>&1; echo "$t exit $? $SECONDS s"; cmp origin/$t/classes.tsv $PAGES_RUNS/quant/run/$t/classes.tsv && echo "$t classes identical" ) & done; wait
