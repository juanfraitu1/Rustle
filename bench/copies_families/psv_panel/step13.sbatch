#!/bin/bash
#SBATCH -p singlenode -N 1 --time 01:00:00
# row 2444 step 13: step13.sbatch TAG   M13 sample-learned PSVs on step 11's decided reads
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; O=$J/all_$t; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1
case $t in
  kb) BAM=$W/reads/GGO/GGO_KB3781_fib_mm.bam; R=$W/r2429_family_sites/kb/g.;;
  hg) BAM=$W/stage/hg002.pat.bam; R=$W/r2429_family_sites/hg/g.;;
  *) a=${t%_fib}; BAM=$(ls $W/reads/$a/${a}_*_fib_mm.bam | head -1); R=$J/apes/$t/g.;;
esac
python m13.py --selftest || exit 1
$HOME/.pixi/bin/time -f "TIME $t M13 %e s %M kb" python m13.py $O/sel.bam $BAM ${R}copies.ties.tsv.gz $O/decided.txt $O/m13.tsv 72 || { echo "M13 FAILED"; exit 1; }
REAL_E=$O python real.py $t $O/assign_ms.tsv $O/m13.tsv panel/all_$t.m13.tsv
echo "done $SECONDS s"
