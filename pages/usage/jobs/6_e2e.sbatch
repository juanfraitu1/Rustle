#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 04:00:00 -o /anvme/workspace/v138da13-rustle/pages_runs/usage2/log/%x.%j.out
# e2e.sbatch gorilla|mouse d0|d10|d30 : six libraries -> all --samples -> usage, nothing else
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; . /anvme/workspace/v138da13-rustle/pages_runs/usage/jobs/env.sh; N=$W/pages_runs/usage2; s=$1 d=$2; L=$W/r2677_usage_groups/sets/$s/lib; O=$N/sets/$s/$d; mkdir -p $O; cd $O
export RUSTLE_BIN=$N/bin/old; P=$N/code/tools/rustle_pipeline.sh; case $s in gorilla) FA=$W/genomes/GGO/GGO.fa;; mouse) FA=$R/grcm39.fa;; esac
S="A1 A2 A3 B1 B2 B3"; { echo "sample condition"; for x in $S; do echo "$x ${x%?}"; done; } > design.tsv
bash $P all --bam $(for x in $S; do echo -n "$L/$d$x.bam,"; done | sed 's/,$//') --samples ${S// /,} --fasta $FA --out $O/x --bin $RUSTLE_BIN --threads 72 > all.log 2>&1 || { echo "all FAILED"; tail -5 all.log; exit 1; }; echo "all $SECONDS s"
bash $P usage $O/x design.tsv $O/usage --contrast B:A --threads 72 > usage.log 2>&1 || { echo "usage FAILED"; tail -5 usage.log; exit 1; }; ls usage; echo "done $SECONDS s"
