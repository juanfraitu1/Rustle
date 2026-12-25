#!/bin/bash
#SBATCH -p singlenode -N1 -t 04:00:00
# usage (from jobs/quant): sbatch 1_sim.sbatch HSA|GGO|PTR|PPA|PPY|PAB : 1,000,000 molecules with the structure of the real library's alignments (sim.py), mapped as the page's BAMs
set -euo pipefail   # sim.py: how a molecule is made and what counts as a transcript
source ${SLURM_SUBMIT_DIR:-.}/../env.sh; Q=$PAGES_RUNS/quant; cd $J; t=$1; D=$Q/run/$t; mkdir -p $D
export PATH=$PAGES_PATH:$PATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
IFS=$'\t' read _ bam fa _ ref < <(row samples.tsv $t)
python3 sim.py $bam $fa $ref 1000000 $D ${SIM_PROCS:-40}; echo "reads $(($(wc -l < $D/reads.fq) / 4)) $SECONDS s"
minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.8 -G 400k --secondary=yes -t 72 $fa $D/reads.fq 2> $D/mm.log | samtools sort -@ 16 -m 2G -o $D/x.bam -; samtools index -@ 16 $D/x.bam; echo "done $SECONDS s; primaries $(samtools view -@ 16 -c -F 2308 $D/x.bam)"
