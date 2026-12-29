#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 01:00:00 -J yd_reads -o /anvme/workspace/v138da13-rustle/yag_depth_2026-12-29/log/%x.%j.out
cd /anvme/workspace/v138da13-rustle/yag_depth_2026-12-29; export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH PYTHONDONTWRITEBYTECODE=1
for n in $(python3 -c 'import lib; print(*lib.BAM)' | tail -1); do python3 reads.py $n || echo "FAILED $n" & done; wait
for s in HSA GGO PTR PPA PAB PPY; do python3 reads.py genes $s || echo "FAILED genes $s" & done; wait; echo "end $SECONDS s"
