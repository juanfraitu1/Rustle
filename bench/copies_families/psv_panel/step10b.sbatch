#!/bin/bash
#SBATCH -p singlenode -N 1 --time 01:00:00
# row 2444 goal 2 step 10 (b): step10b.sbatch TAG   M11 on the real near-tied reads (kb / hg: row 2440 reads; X_fib: realape_X_fib)
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1
case $t in
  kb) FA=$W/genomes/GGO/GGO.fa; R=$W/r2429_family_sites/kb/g.; E=$W/r2440_near_tie_psv/kb; D=real_kb;;
  hg) FA=$HOME/data/hg002/hg002.pat.fa; R=$W/r2429_family_sites/hg/g.; E=$W/r2440_near_tie_psv/hg; D=real_hg;;
  *) a=${t%_fib}; FA=$W/genomes/$a/$a.fa; R=$J/apes/$t/g.; E=$J/realape_$t; D=$E;;
esac
python realign.py --selftest && python real.py --selftest || exit 1
REALIGN_GTF=${R}multicopy.gtf REALIGN_LIFT=1 python realign.py $t $FA $E/sel.bam - $D/realign_m11.tsv 72 || exit 1
python real.py $t $D/assign_ms.tsv $D/realign_m11.tsv panel/$t.m11.tsv
echo "done $SECONDS s"
