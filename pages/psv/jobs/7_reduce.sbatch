#!/bin/bash
#SBATCH -p singlenode -N1 -t 00:15:00 -J psv_reduce
# run outputs -> the tables of the page (default ../tables; give another folder as argument to compare first). About 1 min, 8 processes.
set -euo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh
T=$(realpath ${1:-$J/../tables}); mkdir -p $T; cd $PSV_RUN
python3 $J/data.py $T        # full/*.tsv, real/*.tsv -> page.json; prints the headline rates
python3 $J/dots.py $T        # tops/*.tsv, full/splice_hq.*.tsv, tpl.pkl -> dots_SET_RATE.csv, reads_SET.json, hist.json
python3 $J/agg.py full/*.tsv # the bars of the result (text only)
[ -s own/own.tsv ] && python3 $J/why.py   # numbers typed into the page's text (text only)
