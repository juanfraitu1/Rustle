#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 06:00:00
# sbatch -J SET log.sbatch   with OUT, SIM_ENV, CMP_ENV, LRG_ENV (see make_sets.sh), TOOLS_BIN (samtools) exported
set -uo pipefail; H=$SLURM_SUBMIT_DIR; export PATH=$TOOLS_BIN:$PATH PYTHONDONTWRITEBYTECODE=1; n=$SLURM_JOB_NAME
bash $H/make_sets.sh $OUT 2> /dev/null | awk -F'\t' -v n=$n '$1==n' > $OUT/$n.set; [ -s $OUT/$n.set ] || { echo "MISSING input of $n"; exit 1; }
python3 $H/chain_log.py $OUT/$n.set $n $OUT; echo "exit $? end $SECONDS s"
