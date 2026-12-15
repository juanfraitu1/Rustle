#!/bin/bash
#SBATCH -J r2444s2 -p singlenode -N 1 --time 00:40:00 -o /anvme/workspace/v138da13-rustle/r2444_similar_copy_psvs/step2.%j.out
set -uo pipefail; J=/anvme/workspace/v138da13-rustle/r2444_similar_copy_psvs; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1
T=$HOME/Rustle/bench/copies_families/near_tie_psv.py; python $T --selftest || exit 1
for t in kb hg; do
  NEAR_TIE_BAND=ms python $T $t/planted.bam $t/planted.bam $t/ties.tsv.gz $t/assign2.tsv 72 || { echo "$t tool FAILED"; continue; }
  python score1.py score $t $t/planted.bam $t/assign2.tsv $t/planted.tsv
done
echo "done $SECONDS s"
