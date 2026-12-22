#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 04:00:00
# usage: sbatch -J c1_NAME 02_c1.sbatch NAME   (wtc | es | hsim | msim)   RERUN after a Rustle default changes.
# Challenge 1 scorecard: Rustle without and with the annotation on the BAM of 01_map, then SQANTI3 with the consortium's files
# (WTC11: same-sample CAGE peaks; mouse ES: the mm10 refTSS file the published tables used, and the mm39 one for the ledger).
# The guided product is x.guided.gtf, not x.final.gtf.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; n=$1; D=$LRGASP_RUN/c1/$n; mkdir -p $D; cd $D; X=$LRGASP_DATA
ln -sf $LRGASP_RUN/map/$n/x.bam x.bam; ln -sf $LRGASP_RUN/map/$n/x.bam.bai x.bam.bai
case $n in wtc|hsim) FA=$R/grch38.fa; GUIDE=$R/v38.gtf;; es|msim) FA=$R/grcm39.fa; GUIDE=$R/vM27.gtf;; *) echo "unknown $n"; exit 2;; esac
mkdir -p u g
t0=$SECONDS; [ -s u/x.final.gtf ] || $DR all --bam $D/x.bam --fasta $FA --out $D/u/x --bin $RUSTLE_BIN --threads $T > u.log 2>&1; echo "unguided exit $? wall $((SECONDS - t0)) s"
t0=$SECONDS; [ -s g/x.guided.gtf ] || $DR all --bam $D/x.bam --fasta $FA --guide $GUIDE --out $D/g/x --bin $RUSTLE_BIN --threads $T > g.log 2>&1; echo "guided exit $? wall $((SECONDS - t0)) s"
U=$D/u/x.final.gtf; G=$D/g/x.guided.gtf
ES="--polyA_motif_list $R/polyA.list.txt --polyA_peak $R/QuantSeq_ES.all_reps.bed -c $R/es_rep1SJ.out.tab,$R/es_rep2SJ.out.tab,$R/es_rep3SJ.out.tab"
HS="--polyA_motif_list $R/polyA.list.txt --polyA_peak $R/QuantSeq_WTC11.all_reps.bed -c $R/wtc11_rep1SJ.out.tab,$R/wtc11_rep2SJ.out.tab,$R/wtc11_rep3SJ.out.tab"
HR=$R/lrgasp_gencode_v39_annotation_sirvs.human.gtf; MR=$R/lrgasp_gencode_vM28_sirvs.mouse.gtf
case $n in
  wtc) sq u_cage $U $HR $FA --CAGE_peak $R/CAGE_WTC11.all_reps.bed $HS & sq g_cage $G $HR $FA --CAGE_peak $R/CAGE_WTC11.all_reps.bed $HS &;;
  es)  sq u_mm10 $U $MR $FA --CAGE_peak $R/mouse.refTSS_v3.1.mm10.bed $ES & sq g_mm10 $G $MR $FA --CAGE_peak $R/mouse.refTSS_v3.1.mm10.bed $ES &
       sq u_es39 $U $MR $FA --CAGE_peak $R/mouse.refTSS_v3.1.mm39.bed $ES &;;
  hsim) sq u $U $X/sim/human.truth.gtf $FA & sq g2 $G $X/sim/human.truth.gtf $FA &;;
  msim) sq u $U $X/sim/mouse.truth.gtf $FA & sq g2 $G $X/sim/mouse.truth.gtf $FA &;;
esac
wait; echo "done $SECONDS s"
