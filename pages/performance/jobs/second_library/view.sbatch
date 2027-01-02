#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 04:00:00 -o /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/log/%x.%j.out
# RUNS = "NAME:PARTNER ..." ; Rustle as in the primary view of the Assembly tab, once alone and once with the partner library
# The switch names are those of the copy of Rustle it runs (5f111084); a newer one stops on them and prints the new word (header of tools/rustle_pipeline.sh).
A=/anvme/workspace/v138da13-rustle; O=/anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/second; L=$A/r2622_joint_chain_model/lab; Z=$A/pages_runs_2026-12-23b/lrgasp; export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH
where() { case $1 in wtc) echo $Z/c1/wtc/x.bam $Z/data/ref/grch38.fa;; h1_1|de1) echo $Z/run/$1/x.bam $Z/data/ref/grch38.fa;; testis|cortex|adrenal) echo $A/reads/MMU/MMU_$1_slim.bam $A/genomes/MMU/MMU.fa;; *) cut -f3,4 $L/$1.set;; esac; }
one() { local n=$1 p=$2 m=$3 b f q; read -r b f < <(where $n); read -r q _ < <(where $p); mkdir -p view/$n.$m; local x=(); [ $m = two ] && x=(--partners $q); RUSTLE_PARTNER_DROP=$([ $m = two ] && echo 1 || echo 0) bash /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/code/tools/rustle_pipeline.sh assemble --seed-pool primary --bam $b --fasta $f "${x[@]}" --bin /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/bin --threads 36 --out view/$n.$m/x > view/$n.$m.log 2>&1; echo "$n $m exit $?"; }
cd $O; for r in $RUNS; do one ${r%:*} ${r#*:} one & one ${r%:*} ${r#*:} two & wait; done; echo finished
