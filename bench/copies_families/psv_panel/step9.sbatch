#!/bin/bash
#SBATCH -p singlenode -N 1 --time 02:00:00
# row 2444 goal 2 step 9: step9.sbatch TAG STEM   near-tied reads of the cell-line run, own-haplotype truth, M1 / M5 / M6 / M10
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; s=$2; tf=${t}_fib; O=$J/realape_$tf; mkdir -p $O; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1 NT_REPAIR=1
BAM=$W/reads/$t/${s}_mm.bam; FA=$W/genomes/$t/$t.fa; R=$J/apes/$tf/g.; H=$W/genomes/$t/haps
case $t in PPA) MAT=$H/mat.mmi; PAT=$H/pat.mmi;; *) MAT=$H/pri.mmi; PAT=$H/alt.mmi;; esac
[ -s ${R}copies.ties.tsv.gz ] && [ -s ${R}multicopy.gtf ] && [ -s ${R}fam.copies.tsv ] || { echo "$tf: run incomplete"; exit 1; }
T=$HOME/Rustle/bench/copies_families/near_tie_psv.py
python $T --selftest && python realign.py --selftest && python real.py --selftest || exit 1
python $W/r2440_near_tie_psv/select.py ${R}copies.ties.tsv.gz $O
samtools view -@ 16 -b -N $O/names.txt -o $O/sel.bam $BAM && echo "sel.bam at $SECONDS s: $(samtools view -c $O/sel.bam) records"
$HOME/.pixi/bin/time -f "TIME $tf truth %e s" python $HOME/Rustle/bench/copies_truth/neutral_truth.py score $FA $MAT $PAT $O/truth $O/sel.bam > $O/truth.log 2>&1; echo "truth exit $?"; tail -3 $O/truth.log
NEAR_TIE_BAND=ms $HOME/.pixi/bin/time -f "TIME $tf near_tie_psv %e s" python $T $O/sel.bam $BAM ${R}copies.ties.tsv.gz $O/assign_ms.tsv 72 || { echo "tool FAILED"; exit 1; }
REALIGN_GTF=${R}multicopy.gtf $HOME/.pixi/bin/time -f "TIME $tf realign M10 %e s" python realign.py $tf $FA $O/sel.bam - $O/realign_m10.tsv 72 || { echo "realign FAILED"; exit 1; }
python real.py $tf $O/assign_ms.tsv $O/realign_m10.tsv panel/$tf.tsv
echo "done $SECONDS s"
