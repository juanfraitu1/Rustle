#!/bin/bash
#SBATCH -p singlenode -N 1 --time 01:30:00
# row 2444 step 4: step4.sbatch TAG   (IsoCon count test on planted reads, seeds 2444 and 2445)
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1
case $t in kb) FA=$W/genomes/GGO/GGO.fa;; hg) FA=$HOME/data/hg002/hg002.pat.fa;; esac
GTF=$W/r2429_family_sites/$t/g.multicopy.gtf
for sd in 2444 2445; do
  d=$t; [ $sd = 2445 ] && d=${t}_s2445
  echo "##### seed $sd ($d)"
  if [ ! -s $d/haps.fa ]; then
    mkdir -p re/$d; python plant_tiers.py $t $FA re/$d 150 $sd || exit 1
    cmp re/$d/reads.fq $d/reads.fq || { echo "reads differ: step void for $d"; continue; }; mv re/$d/haps.fa $d/haps.fa
  fi
  $HOME/Rustle/target/release/as_table --bam $d/planted.bam --out $d/as_table.tsv --threads 72 > $d/as_table.log 2>&1 || { echo "as_table FAILED"; continue; }
  python $HOME/Rustle/tools/recurrence_test.py $GTF $d/planted.bam $d/as_table.tsv $FA $d/sequences.tsv --threads 72 --editing 2 --ties $d/copies.ties.tsv.gz > $d/recurrence.log 2>&1 || { echo "recurrence_test FAILED"; tail -5 $d/recurrence.log; continue; }
  tail -1 $d/recurrence.log
  python score4.py $d/sequences.tsv $d/haps.fa $d/planted.tsv $d/reads.fq
done
echo "done $SECONDS s"
