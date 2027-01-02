#!/bin/bash
#SBATCH -J graphtab -p singlenode -N 1 -n1 -c 72 -t 00:30:00 -o graph.%j.out
set -uo pipefail
W=/anvme/workspace/v138da13-rustle; D=/anvme/workspace/v138da13-rustle/graph_tab_2027-01-02; R=$W/pages_runs_2026-12-29c; E=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs
export PATH=$E/default/bin:$E/graph/bin:$R/bin:$PATH; unset WORK
cd $D; for f in $R/rules_run/steps/all/g.*; do case $f in *.graph|*.graph.log|*.lock|*.cache) ;; *) ln -sfn $f a1/;; esac; done
t=$SECONDS; $R/code/tools/rustle_pipeline.sh graph --bam $W/reads/HSA/A119b.t2t_slim.bam --fasta $W/home_moved/data/chm13/chm13v2.0.fa --out $D/a1/g --threads 72 --bin $R/bin; echo "exit $? $((SECONDS-t)) s"
