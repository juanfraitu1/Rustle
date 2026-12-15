#!/bin/bash
#SBATCH -J r2444s0 -p singlenode -N 1 --time 00:40:00 -o /anvme/workspace/v138da13-rustle/r2444_similar_copy_psvs/step0.%j.out
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH PYTHONDONTWRITEBYTECODE=1
cd /anvme/workspace/v138da13-rustle/r2444_similar_copy_psvs; python step0.py kb & python step0.py hg > hg.step0.txt; wait; cat hg.step0.txt; echo "done $SECONDS s"
