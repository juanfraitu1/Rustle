#!/bin/bash
#SBATCH -p singlenode -N 1 --time 00:50:00
# row 2444 step 12 (a): step12.sbatch TAG   M12 on the seed-2446 planted reads (iso_TAG)
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; O=$J/iso_$t; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1
case $t in kb) FA=$W/genomes/GGO/GGO.fa;; hg) FA=$HOME/data/hg002/hg002.pat.fa;; *) FA=$W/genomes/$t/$t.fa;; esac
python realign.py --selftest || exit 1
REALIGN_M12=1 $HOME/.pixi/bin/time -f "TIME $t M12 %e s" python realign.py $t $FA $O/planted.bam $O/reads.fq $O/realign_m12.tsv 72 || exit 1
echo "##### $t M12 (realign columns)"; SCORE1_DUMP=$O/dump_m12.tsv python score1.py score $t $O/planted.bam $O/assign.tsv $O/planted.tsv $O/realign_m12.tsv
echo "done $SECONDS s"
