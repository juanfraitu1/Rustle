#!/bin/bash
#SBATCH -p singlenode -N 1 --time 01:20:00
# row 2444 goal 2 step 10 (a): step10.sbatch TAG   reads planted from ASSEMBLED isoforms (seed 2446); M1 / M5 / M10 / M11
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; O=$J/iso_$t; mkdir -p $O; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1 NEAR_TIE_BAND=ms
case $t in kb) FA=$W/genomes/GGO/GGO.fa; R=$W/r2429_family_sites/kb/g.;; hg) FA=$HOME/data/hg002/hg002.pat.fa; R=$W/r2429_family_sites/hg/g.;; *) FA=$W/genomes/$t/$t.fa; R=$J/apes/$t/g.;; esac
T=$HOME/Rustle/bench/copies_families/near_tie_psv.py
python plant_tiers.py --selftest && python realign.py --selftest && python $T --selftest || exit 1
PLANT_FROM=assembly python plant_tiers.py $t $FA $O 150 2446 || exit 1
minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.1 --secondary=yes -t 72 $FA.splice.I8G.mmi $O/reads.fq 2> $O/mm2.log | samtools sort -@ 16 -o $O/planted.bam - && samtools index $O/planted.bam || { echo "align FAILED"; exit 1; }
python score1.py ties $O/planted.bam $O/ties.tsv.gz
python $T $O/planted.bam $O/planted.bam $O/ties.tsv.gz $O/assign.tsv 72 || { echo "tool FAILED"; exit 1; }
REALIGN_GTF=${R}multicopy.gtf python realign.py $t $FA $O/planted.bam $O/reads.fq $O/realign_m10.tsv 72 || exit 1
REALIGN_GTF=${R}multicopy.gtf REALIGN_LIFT=1 python realign.py $t $FA $O/planted.bam $O/reads.fq $O/realign_m11.tsv 72 || exit 1
echo "##### $t M10 (realign columns)"; SCORE1_DUMP=$O/dump_m10.tsv python score1.py score $t $O/planted.bam $O/assign.tsv $O/planted.tsv $O/realign_m10.tsv
echo "##### $t M11 (realign columns)"; SCORE1_DUMP=$O/dump_m11.tsv python score1.py score $t $O/planted.bam $O/assign.tsv $O/planted.tsv $O/realign_m11.tsv
echo "done $SECONDS s"
