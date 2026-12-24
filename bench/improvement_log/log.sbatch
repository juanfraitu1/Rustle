#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 06:00:00
# sbatch -J SET log.sbatch   with OUT, SIM_ENV, CMP_ENV, Q (see make_sets.sh), CODE + BIN (Rustle checkout and binaries), TOOLS_BIN (samtools) exported
set -uo pipefail; H=$SLURM_SUBMIT_DIR; export PATH=$TOOLS_BIN:$PATH PYTHONDONTWRITEBYTECODE=1; n=$SLURM_JOB_NAME
if [[ $n = sim_* ]]; then t=${n#sim_}; IFS=$'\t' read -r _ _ fa _ < <(awk -F'\t' -v t=$t '$1==t' $Q/samples.tsv)      # row 2607's Rustle runs are older than the defaults
  for v in pri:primary def:own; do N=$OUT/rustle/$t/${v%:*}; [ -s $N/x.final.gtf ] || { mkdir -p $N; bash $CODE/tools/rustle_pipeline.sh assemble --threads 34 --bin $BIN --bam $Q/run/$t/x.bam --fasta $fa --seed-pool ${v#*:} --out $N/x > $N.log 2>&1; echo "$v exit $?"; } & done; wait; fi
bash $H/make_sets.sh $OUT 2> /dev/null | awk -F'\t' -v n=$n '$1==n' > $OUT/$n.set; [ -s $OUT/$n.set ] || { echo "MISSING input of $n"; exit 1; }
python3 $H/chain_log.py $OUT/$n.set $n $OUT; echo "exit $? end $SECONDS s"
