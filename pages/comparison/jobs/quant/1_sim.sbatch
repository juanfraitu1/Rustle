#!/bin/bash
#SBATCH -p singlenode -N1 -t 02:00:00
# usage (from jobs/quant): sbatch 1_sim.sbatch HSA|GGO|PTR|PPA|PPY|PAB : 1,000,000 simulated reads with exact counts, mapped as the page's BAMs
set -euo pipefail
source ${SLURM_SUBMIT_DIR:-.}/../env.sh; Q=$PAGES_RUNS/quant; cd $J; t=$1; D=$Q/run/$t; mkdir -p $D
export PATH=$PAGES_PATH:$PATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
IFS=$'\t' read _ bam fa ref < <(row samples.tsv $t)
python3 sim.py plan $t $ref $bam $fa 1000000 $D; echo "plan $SECONDS s"
python3 sim.py reads $fa $D $ref; cat $D/p*.fq > $D/reads.fq; rm $D/p*.fq; echo "reads $(($(wc -l < $D/reads.fq) / 4)) $SECONDS s"
minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.8 -G 400k --secondary=yes -t 72 $fa $D/reads.fq 2> $D/mm.log | samtools sort -@ 16 -m 2G -o $D/x.bam -; samtools index -@ 16 $D/x.bam; echo "done $SECONDS s; primaries $(samtools view -@ 16 -c -F 2308 $D/x.bam)"
