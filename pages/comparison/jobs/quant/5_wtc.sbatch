#!/bin/bash
#SBATCH -p singlenode -N1 -t 01:00:00 -J r2607wtc
# from jobs/quant, after 4_count: the WTC11 spike-ins -> out/wtc.json; then the tables the builder reads are copied to ../../tables/quant
source ${SLURM_SUBMIT_DIR:-.}/../env.sh; Q=$PAGES_RUNS/quant; : "${PAGES_LRGASP:?LRGASP Challenge 2 folder}"; export PAGES_LRGASP; cd $J; export PATH=$PAGES_PATH:$PATH PYTHONDONTWRITEBYTECODE=1; python3 wtc.py;
mkdir -p $J/../../tables/quant && cp $Q/out/*.json $Q/out/*.nomt.loci.tsv $J/../../tables/quant/; echo "finished $SECONDS s"
