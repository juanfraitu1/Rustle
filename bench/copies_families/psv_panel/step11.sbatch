#!/bin/bash
#SBATCH -p singlenode -N 1 --time 01:55:00
# row 2444 step 11: step11.sbatch TAG [CAP]   all near-tied reads, own-haplotype truth, M1 / M5 / M6 / M10 / M5h
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; cap=${2:-}; O=$J/all_$t; mkdir -p $O; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1 NT_REPAIR=1
case $t in
  kb) BAM=$W/reads/GGO/GGO_KB3781_fib_mm.bam; FA=$W/genomes/GGO/GGO.fa; R=$W/r2429_family_sites/kb/g.; MAT=$W/o2contested/haps/KB3781.mat.mmi; PAT=$W/o2contested/haps/KB3781.pat.mmi;;
  hg) BAM=$W/stage/hg002.pat.bam; FA=$HOME/data/hg002/hg002.pat.fa; R=$W/r2429_family_sites/hg/g.; MAT=$W/r1776_hg002_room/mat.mmi; PAT=$W/r1776_hg002_room/pat.mmi;;
  *) a=${t%_fib}; s=$(basename $(ls $W/reads/$a/${a}_*_fib_mm.bam | head -1) _mm.bam); BAM=$W/reads/$a/${s}_mm.bam; FA=$W/genomes/$a/$a.fa; R=$J/apes/$t/g.; H=$W/genomes/$a/haps
     case $a in PPA) MAT=$H/mat.mmi; PAT=$H/pat.mmi;; *) MAT=$H/pri.mmi; PAT=$H/alt.mmi;; esac;;
esac
echo "$t: BAM $BAM"
T=$HOME/Rustle/bench/copies_families/near_tie_psv.py
python $T --selftest && python realign.py --selftest && python real.py --selftest || exit 1
python select_all.py ${R}copies.ties.tsv.gz $O $cap
samtools view -@ 16 -b -N $O/names.txt -o $O/sel.bam $BAM && echo "sel.bam at $SECONDS s: $(samtools view -c $O/sel.bam) records"
$HOME/.pixi/bin/time -f "TIME $t truth %e s" python $HOME/Rustle/bench/copies_truth/neutral_truth.py score $FA $MAT $PAT $O/truth $O/sel.bam > $O/truth.log 2>&1; echo "truth exit $?"
HET_VCF=${R}hap.vcf NEAR_TIE_BAND=ms $HOME/.pixi/bin/time -f "TIME $t near_tie_psv %e s" python $T $O/sel.bam $BAM ${R}copies.ties.tsv.gz $O/assign_ms.tsv 72 || { echo "tool FAILED"; exit 1; }
REALIGN_GTF=${R}multicopy.gtf python realign.py $t $FA $O/sel.bam - $O/realign_m10.tsv 72 || { echo "realign FAILED"; exit 1; }
REAL_E=$O python real.py $t $O/assign_ms.tsv $O/realign_m10.tsv panel/all_$t.tsv
echo "done $SECONDS s"
