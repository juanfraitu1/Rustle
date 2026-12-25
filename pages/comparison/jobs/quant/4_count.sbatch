#!/bin/bash
#SBATCH -p singlenode -N1 -t 01:00:00 -J r2607cnt
# from jobs/quant, after 3_score: Rustle's counted amounts (rustle sample-counts), then the scores the page reads ($PAGES_RUNS/quant/out)
source ${SLURM_SUBMIT_DIR:-.}/../env.sh; Q=$PAGES_RUNS/quant; : "${PAGES_LRGASP:?LRGASP Challenge 2 folder}"; export PAGES_LRGASP; cd $Q; export PATH=$PAGES_PATH:$PATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONWARNINGS=ignore
for t in HSA GGO PTR PPA PPY PAB; do for a in rP rM; do $RUSTLE_BIN/rustle sample-counts --gtf run/$t/$a/x.final.gtf --bam run/$t/x.bam --samples s1 --split em-ends-past --out run/$t/$a.counts.tsv > run/$t/$a.counts.log 2>&1 || echo "FAILED $t $a" & done; done
for i in 1 2 3; do $RUSTLE_BIN/rustle sample-counts --gtf run/wtc$i/rP/x.final.gtf --bam $PAGES_LRGASP/run/wtc$i/x.bam --samples s1 --split em-ends-past --out run/wtc$i/rP.counts.tsv > run/wtc$i/rP.counts.log 2>&1 || echo "FAILED wtc$i" & done
wait; echo "counted $SECONDS s"; head -2 run/HSA/rP.counts.tsv
for t in HSA GGO PTR PPA PPY PAB; do python3 $J/score.py sim $t & python3 $J/score.py sim $t nomt & done; wait; echo "finished $SECONDS s"
