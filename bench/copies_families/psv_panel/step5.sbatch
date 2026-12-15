#!/bin/bash
#SBATCH -p singlenode -N 1 --time 01:30:00
# row 2444 step 5 (goal step 1): step5.sbatch TAG   realignment to copy sequences (M8 / M9) on both seeds; HG002 also the -N 200 control
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1 NEAR_TIE_BAND=ms
case $t in kb) FA=$W/genomes/GGO/GGO.fa;; hg) FA=$HOME/data/hg002/hg002.pat.fa;; esac
python realign.py --selftest || exit 1
for d in $t ${t}_s2445; do
  A=$d/assign.tsv; [ $d = $t ] && A=$d/assign3.tsv          # seed 2444: the step-3 file (M5 / M6 / M7 columns)
  echo "##### $d"
  $HOME/.pixi/bin/time -f "TIME $d realign %e s" python realign.py $t $FA $d/planted.bam $d/reads.fq $d/realign.tsv 72 || { echo "realign FAILED"; continue; }
  python score1.py score $t $d/planted.bam $A $d/planted.tsv $d/realign.tsv
done
if [ $t = hg ]; then
  T=$HOME/Rustle/bench/copies_families/near_tie_psv.py
  for d in hg hg_s2445; do
    echo "##### $d -N 200 control"
    minimap2 -ax splice:hq -uf --eqx -Y -N 200 -p 0.1 --secondary=yes -t 72 $FA.splice.I8G.mmi $d/reads.fq 2> $d/mm2.N200.log | samtools sort -@ 16 -o $d/planted.N200.bam - && samtools index $d/planted.N200.bam || { echo "align FAILED"; continue; }
    python score1.py ties $d/planted.N200.bam $d/ties.N200.tsv.gz
    python $T $d/planted.N200.bam $d/planted.N200.bam $d/ties.N200.tsv.gz $d/assign.N200.tsv 72 && python score1.py score $t $d/planted.N200.bam $d/assign.N200.tsv $d/planted.tsv
  done
fi
echo "done $SECONDS s"
