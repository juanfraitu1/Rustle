#!/bin/bash
#SBATCH -p singlenode -N 1 --time 01:30:00
# row 2444 step 3: step3.sbatch TAG   (A: seed 2445 fresh reads, M5/M6/M7; B: M7 on the seed-2444 development reads)
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; O=$J/${t}_s2445; mkdir -p $O; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1 NEAR_TIE_BAND=ms
case $t in kb) FA=$W/genomes/GGO/GGO.fa;; hg) FA=$HOME/data/hg002/hg002.pat.fa;; esac
T=$HOME/Rustle/bench/copies_families/near_tie_psv.py
python plant_tiers.py --selftest && python $T --selftest || exit 1
echo "##### B: M7 on development reads (seed 2444)"
python $T $t/planted.bam $t/planted.bam $t/ties.tsv.gz $t/assign3.tsv 72 && python score1.py score $t $t/planted.bam $t/assign3.tsv $t/planted.tsv
echo "##### A: fresh seed 2445"
python plant_tiers.py $t $FA $O 150 2445 || exit 1
minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.1 --secondary=yes -t 72 $FA.splice.I8G.mmi $O/reads.fq 2> $O/mm2.log | samtools sort -@ 16 -o $O/planted.bam - && samtools index $O/planted.bam || { echo "align FAILED"; exit 1; }
python score1.py ties $O/planted.bam $O/ties.tsv.gz
python $T $O/planted.bam $O/planted.bam $O/ties.tsv.gz $O/assign.tsv 72 && python score1.py score $t $O/planted.bam $O/assign.tsv $O/planted.tsv
echo "done $SECONDS s"
