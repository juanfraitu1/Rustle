#!/bin/bash
#SBATCH -p singlenode -N1 -t 00:40:00 -J r2607score
# from jobs/quant, after 2_tool for every sample and arm
source ${SLURM_SUBMIT_DIR:-.}/../env.sh; Q=$PAGES_RUNS/quant; cd $J; export PATH=$PAGES_PATH:$PATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for t in HSA GGO PTR PPA PPY PAB; do (python3 score.py near $t && python3 score.py sim $t) & done; wait; echo "finished $SECONDS s"
