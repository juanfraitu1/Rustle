#!/bin/bash
# 7_splice.sh OUT [THREADS]: reads per splice junction of the simulated libraries (3 in 10 genes switch), on the assembly of 2_tool rustle -> OUT/{testis,cells}/u/junctions*; then splice.py OUT
set -uo pipefail; . "$(dirname "$(readlink -f "$0")")/env.sh"; O=$1; t=${2:-24}
one() { local s=$1 D=$N/sets/$1 x; mkdir -p $O/$s; cd $O/$s
  ln -sfn $D/r/x.final.gtf x.final.gtf; ln -sfn $D/r/x.molecules.tsv x.molecules.tsv; ln -sfn $D/rustle.counts.tsv x.counts.tsv; ln -sfn $(ls $D/r/x.molecules.tsv.asbin $D/x.bam.as_table.tsv.asbin 2>/dev/null | head -1) x.molecules.tsv.asbin
  { echo "sample condition bam"; for x in A1 A2 A3 B1 B2 B3; do echo "d30$x ${x%?} $D/lib/d30$x.bam"; done; } > design.txt
  $RUSTLE_BIN/rustle usage $O/$s/x design.txt $O/$s/u --contrast B:A --threads $t --no-plots > u.log 2>&1 || { echo "$s FAILED"; tail -3 u.log; return 1; }; echo "$s $SECONDS s"; }
one testis & a=$!; one cells & b=$!; wait $a && wait $b
