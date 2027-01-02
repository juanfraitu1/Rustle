#!/bin/bash
#SBATCH -J graphpan -p singlenode -N 1 -n1 -c 72 -t 01:00:00 -o pan.%j.out
# the six-ape junction table of row 2538 on the assemblies and lifts of the Trees tab (5f111084); only compare + table, lifts are reused
set -uo pipefail
W=/anvme/workspace/v138da13-rustle; T=$W/pages_runs_2026-12-29c/trees; B=$W/pages_runs_2026-12-29c/bin/rustle
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH; OUT=${OUT:-$HOME/graph_tab_pan_tmp}; mkdir -p $OUT/pan; cd $OUT/pan   # about 600 MB; not on /anvme, which was full on 2 January 2027
for b in HSA GGO PTR PPA PPY PAB; do mkdir -p u_$b; for f in $T/run/union_to_$b/x.*; do ln -sfn $f u_$b/; done
  bam=$W/reads/$b/${b}_mm_p01.bam; [ $b = HSA ] && bam=$W/reads/HSA/A119b.t2t_p01.bam
  s=$SECONDS; $B xlift compare u_$b/x $T/asm/$b/g.final.gtf --bam $bam --threads 72 > u_$b/compare.log 2>&1 || { echo "compare $b failed"; tail -3 u_$b/compare.log; exit 1; }; echo "compare $b $((SECONDS-s)) s"; done
$B xlift pan-table $T/run/union.gtf $(for b in HSA GGO PTR PPA PPY PAB; do echo $b=u_$b/x; done) > summary.txt; echo "exit $?"; cat summary.txt
