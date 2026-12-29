#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 05:00:00 -o /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/log/%x.%j.out
# sbatch -J test_SET 5_test.sbatch SET : the five tests on every tool's table, then the score
set -uo pipefail; . /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/jobs/env.sh; s=$1; D=$N/sets/$s; cd $D
if [ -s truth.tsv ]; then for d in d0 d10 d30; do for t in flair isoquant rustle stringtie; do [ -s $t.counts.tsv ] && bash $J/tests.sh $D/$t.counts.tsv $D/u.$d/$t ${d}A1,${d}A2,${d}A3 ${d}B1,${d}B2,${d}B3 & done; done; wait; k=planted
else L=" $(cat libs) "; A=$(echo $L | tr ' ' '\n' | grep A | paste -sd,); B=$(echo $L | tr ' ' '\n' | grep B | paste -sd,); for t in flair isoquant rustle stringtie; do bash $J/tests.sh $D/$t.counts.tsv $D/u/$t $A $B & done; wait; k=sequins; fi
echo "tests $SECONDS s"; python3 $J/score.py $k $s; echo "done $SECONDS s"
