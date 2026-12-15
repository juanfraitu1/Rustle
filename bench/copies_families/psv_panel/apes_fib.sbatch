#!/bin/bash
#SBATCH -N1 -n1 -t 02:40:00
#SBATCH -o /anvme/workspace/v138da13-rustle/r2444_similar_copy_psvs/apes/%x.%j.out
# row 2444 goal 2 step 1: fib.sbatch TAG STEM   `all` at today's defaults on the T2T individual's own cell-line reads (reads/TAG/STEM_mm.bam)
set -u; W=/anvme/workspace/v138da13-rustle; t=$1; s=$2; O=$W/r2444_similar_copy_psvs/apes/${t}_fib; mkdir -p $O
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1
B=$W/reads/$t/${s}_mm.bam; FA=$W/genomes/$t/$t.fa
$HOME/.pixi/bin/time -f "TIME	${t}_fib	all	%e s	%M kb" bash $HOME/Rustle/tools/rustle_pipeline.sh all --bam $B --fasta $FA --out $O/g --bin $HOME/rustle_target/release --threads $SLURM_CPUS_ON_NODE > $O/all.log 2> $O/time
echo "${t}_fib all exit $? at $SECONDS s"; tail -1 $O/time
