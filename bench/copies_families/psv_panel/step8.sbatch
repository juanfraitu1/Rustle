#!/bin/bash
#SBATCH -p singlenode -N 1 --time 01:30:00
# row 2444 step 8: step8.sbatch TAG   M10 (realignment to the sample's own isoforms) on real reads (step 7) and planted seeds 2444 / 2445
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1
export REALIGN_GTF=$W/r2429_family_sites/$t/g.multicopy.gtf
case $t in kb) FA=$W/genomes/GGO/GGO.fa;; hg) FA=$HOME/data/hg002/hg002.pat.fa;; esac
python realign.py --selftest || exit 1
echo "##### real reads"
$HOME/.pixi/bin/time -f "TIME $t real M10 %e s" python realign.py $t $FA $W/r2440_near_tie_psv/$t/sel.bam - real_$t/realign_m10.tsv 72 && python real.py $t real_$t/assign_ms.tsv real_$t/realign_m10.tsv
for d in $t ${t}_s2445; do
  A=$d/assign.tsv; [ $d = $t ] && A=$d/assign3.tsv
  echo "##### planted $d (M8 columns = M10)"
  $HOME/.pixi/bin/time -f "TIME $d M10 %e s" python realign.py $t $FA $d/planted.bam $d/reads.fq $d/realign_m10.tsv 72 && python score1.py score $t $d/planted.bam $A $d/planted.tsv $d/realign_m10.tsv
done
echo "done $SECONDS s"
