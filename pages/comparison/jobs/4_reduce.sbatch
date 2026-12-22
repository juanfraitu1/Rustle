#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 00:30:00 -J page_reduce
# The large files of the scoring runs -> the small tables under ../tables that build/build.py reads (about 5 min).
# After 3a, 3b (all samples), 3c and 3d. Submit from jobs/.
set -euo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh; export PATH=$PAGES_PATH:$PATH
python3 $J/lib/reduce.py score & python3 $J/lib/reduce.py mm & python3 $J/lib/agg.py &
rc=0; for p in $(jobs -p); do wait $p || rc=1; done; echo "exit $rc $SECONDS s"; exit $rc
