#!/bin/bash
#SBATCH -p singlenode -N1 -t 00:30:00 -J psv_tpl
# the molecules every read is drawn from (sets A, B, H of the pre-registration) -> $PSV_RUN/tpl.pkl (110 MB)
set -euo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh
python3 $J/sweep.py --selftest; python3 $J/tops.py --selftest
python3 $J/sweep.py templates $PSV_RUN/tpl.pkl; echo "done $SECONDS s"
