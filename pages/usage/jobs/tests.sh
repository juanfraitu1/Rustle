#!/bin/bash
# tests.sh COUNTS OUTPREFIX A1,A2 B1,B2 : common filter, then the five tests on the same table (OUT.table.tsv, OUT.{rustle,satuRn,DEXSeq,DRIMSeq,edgeR}.tsv)
. /anvme/workspace/v138da13-rustle/pages_runs/usage/jobs/env.sh; C=$1 O=$2 A=$3 B=$4; RS="$W/dtu_env/.pixi/envs/default/bin/Rscript"; mkdir -p $(dirname $O)
$RUSTLE_BIN/rustle usage prep $C $O.table.tsv --samples $A,$B > $O.prep.log 2>&1
$RUSTLE_BIN/rustle usage test $O.table.tsv $O.rustle.tsv --a $A --b $B > $O.rustle.log 2>&1 || echo "$O rustle FAILED"
sed '2,$s/:/_/g' $O.table.tsv > $O.dx.tsv   # DEXSeq splits names at the colon
for t in satuRn DEXSeq DRIMSeq edgeR; do n=$(echo $t | tr A-Z a-z); $RS /anvme/workspace/v138da13-rustle/pages_runs/code/bench/dtu/standard_tools.R $n $O.dx.tsv $O.$t.tsv $A $B > $O.$t.log 2>&1 || echo "$O $t FAILED: $(tail -1 $O.$t.log)" & done; wait
