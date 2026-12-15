#!/bin/bash
#SBATCH -p singlenode -N 1 --time 00:50:00
# row 2444 step 12 (b): step12b.sbatch TAG   M12 on the step-11 real reads (all_TAG)
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; O=$J/all_$t; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1
case $t in kb) FA=$W/genomes/GGO/GGO.fa;; hg) FA=$HOME/data/hg002/hg002.pat.fa;; *) a=${t%_fib}; FA=$W/genomes/$a/$a.fa;; esac
python realign.py --selftest || exit 1
REALIGN_M12=1 $HOME/.pixi/bin/time -f "TIME $t real M12 %e s" python realign.py $t $FA $O/sel.bam - $O/realign_m12.tsv 72 || exit 1
REAL_E=$O python real.py $t $O/assign_ms.tsv $O/realign_m12.tsv panel/all_$t.m12.tsv
echo "done $SECONDS s"
