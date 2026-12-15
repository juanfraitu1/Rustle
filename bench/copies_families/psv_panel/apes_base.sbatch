#!/bin/bash
#SBATCH -N1 -n1 -t 03:10:00
#SBATCH -o /anvme/workspace/v138da13-rustle/r2444_similar_copy_psvs/apes/%x.%j.out
# row 2444 step 2 inputs: `all` at today's defaults on one more ape sample (as row 2429's base.sbatch, without the sequences opt-in)
set -u; W=/anvme/workspace/v138da13-rustle; t=$1; O=$W/r2444_similar_copy_psvs/apes/$t; mkdir -p $O
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1
B=$W/reads/$t/${t}_mm.bam; FA=$W/genomes/$t/$t.fa
$HOME/.pixi/bin/time -f "TIME	$t	all	%e s	%M kb" bash $HOME/Rustle/tools/rustle_pipeline.sh all --bam $B --fasta $FA --out $O/g --bin $HOME/rustle_target/release --threads $SLURM_CPUS_ON_NODE > $O/all.log 2> $O/time
echo "$t all exit $? at $SECONDS s"; tail -1 $O/time
