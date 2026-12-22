#!/bin/bash
#SBATCH -p singlenode -N1 -t 01:00:00 -J psv_sweep --array=0-15
# one preset x error rate per task: simulate the reads, align to CHM13, score every read -> $PSV_RUN/full/PRESET.RATE.tsv
set -euo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh
P=(splice:hq splice); r=${RATES[$((SLURM_ARRAY_TASK_ID % 8))]}; p=${P[$((SLURM_ARRAY_TASK_ID / 8))]}; x=${p/:/_}.$r
mkdir -p $PSV_RUN/full/$x; cd $PSV_RUN/full
python3 $J/sweep.py reads $PSV_RUN/tpl.pkl $r $x/r.fa; echo "reads $SECONDS s"
minimap2 -ax $p $MM -p 0.1 -t 72 $CHM13_MMI $x/r.fa 2> $x/mm.log | samtools view -@ 8 -b -o $x/a.bam -; echo "aligned $SECONDS s"
for i in $(seq 0 23); do python3 $J/sweep.py score $PSV_RUN/tpl.pkl $x/a.bam $x/p$i.tsv $i 24 || echo "FAILED $x $i" & done; wait
head -1 $x/p0.tsv > $x.part; for i in $(seq 0 23); do tail -n +2 $x/p$i.tsv >> $x.part; done
n=$(grep -c '>' $x/r.fa); m=$(($(wc -l < $x.part) - 1)); echo "$x reads $n rows $m $SECONDS s"; [ $n = $m ]; mv $x.part $x.tsv; rm $x/p*.tsv
