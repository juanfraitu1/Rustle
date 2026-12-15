#!/bin/bash
#SBATCH -p singlenode -N 1 --time 00:45:00
# row 2444 step 14: step14.sbatch TAG   ceiling dump, M5q, M14 on step 11's selection
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; O=$J/all_$t; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1
case $t in
  kb) BAM=$W/reads/GGO/GGO_KB3781_fib_mm.bam; R=$W/r2429_family_sites/kb/g.;;
  hg) BAM=$W/stage/hg002.pat.bam; R=$W/r2429_family_sites/hg/g.;;
  *) a=${t%_fib}; BAM=$(ls $W/reads/$a/${a}_*_fib_mm.bam | head -1); R=$J/apes/$t/g.;;
esac
python m5q_m14.py --selftest && python real.py --selftest || exit 1
REAL_E=$O REAL_CEIL=$O/ceiling.tsv python real.py $t $O/assign_ms.tsv $O/realign_m10.tsv > /dev/null && echo "ceiling at $SECONDS s"
$HOME/.pixi/bin/time -f "TIME $t M5q+M14 %e s %M kb" python m5q_m14.py $O/sel.bam $BAM ${R}copies.ties.tsv.gz $O || { echo FAILED; exit 1; }
REAL_E=$O python real.py $t $O/assign_ms.tsv $O/m5q.tsv panel/all_$t.m5q.tsv > /dev/null
REAL_E=$O python real.py $t $O/assign_ms.tsv $O/m14.tsv panel/all_$t.m14.tsv > /dev/null
echo "done $SECONDS s"
