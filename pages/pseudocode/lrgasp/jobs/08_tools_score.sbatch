#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 08:00:00
# usage: sbatch -J ts_NAME 08_tools_score.sbatch NAME [ARM ...]   (after the three jobs of 07_tools for NAME; all six assemblies unless named). SQANTI3 of the six assemblies, same files as Rustle's (02, 03, 04).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; n=$1; shift; A=${*:-st_u st_g fl_u fl_g iq_u iq_g}; D=$LRGASP_RUN/tools/$n; cd $D; X=$LRGASP_DATA; O=(); REPS=; FA=$R/grch38.fa
case $n in
  wtc)  BAM=$LRGASP_RUN/map/$n/x.bam; REF=$R/lrgasp_gencode_v39_annotation_sirvs.human.gtf
        O=(--CAGE_peak $R/CAGE_WTC11.all_reps.bed --polyA_motif_list $R/polyA.list.txt --polyA_peak $R/QuantSeq_WTC11.all_reps.bed -c $R/wtc11_rep1SJ.out.tab,$R/wtc11_rep2SJ.out.tab,$R/wtc11_rep3SJ.out.tab);;
  es)   BAM=$LRGASP_RUN/map/$n/x.bam; FA=$R/grcm39.fa; REF=$R/lrgasp_gencode_vM28_sirvs.mouse.gtf
        O=(--CAGE_peak $R/mouse.refTSS_v3.1.mm10.bed --polyA_motif_list $R/polyA.list.txt --polyA_peak $R/QuantSeq_ES.all_reps.bed -c $R/es_rep1SJ.out.tab,$R/es_rep2SJ.out.tab,$R/es_rep3SJ.out.tab);;
  hsim) BAM=$LRGASP_RUN/map/$n/x.bam; REF=$X/sim/human.truth.gtf;;
  msim) BAM=$LRGASP_RUN/map/$n/x.bam; FA=$R/grcm39.fa; REF=$X/sim/mouse.truth.gtf;;
  pooled) BAM=$LRGASP_RUN/run/pooled/x.pooled.bam; REF=$X/qref/v38_sirvs.gtf; REPS=wtc1,wtc2,wtc3,mix1,mix2,mix3,h1_1,h1_2,h1_3,de1,de2,de3;;
  *)    BAM=$LRGASP_RUN/run/$n/x.bam; REF=$X/qref/v38_sirvs.gtf;;
esac
norm() { $PYTHON $H/tools_norm.py $D $1 $BAM $REPS || echo "FAILED norm $1"; }
for a in $A; do norm $a & done; wait
if [ $n = pooled ] && [[ $A = *st_* ]]; then for a in u g; do for r in ${REPS//,/ }; do ${STRINGTIE:-stringtie} -L -e -p 6 -G $D/st_$a.norm.gtf -o $D/st_$a.$r.gtf $LRGASP_RUN/run/$r/x.bam 2>> $D/st_e.log || echo "FAILED st_$a.$r" & done; wait; norm st_$a; done; fi
for a in $A; do rm -rf sq_$a; done   # SQANTI3 reuses what it finds there, also from another assembly
for g in u g; do for t in st fl iq; do [[ " $A " = *" ${t}_$g "* ]] && sq ${t}_$g $D/${t}_$g.norm.gtf $REF $FA ${O[@]+"${O[@]}"} & done; wait; done
for a in $A; do rm -f $a.in.gtf; [ -s sq_$a/x_classification.txt ] || echo "MISSING $a"; done; echo "done $SECONDS s"
