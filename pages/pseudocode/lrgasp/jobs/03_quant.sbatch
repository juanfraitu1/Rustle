#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 05:00:00
# usage: sbatch -J q_NAME 03_quant.sbatch NAME   RERUN after a Rustle default changes.
#   NAME = hsim | msim (on the BAM of 01_map) | wtc1-3 mix1-3 h1_1-3 de1-3 (one cDNA-PacBio replicate each, mapped here once)
# Challenge 2 (quantification): each replicate is its own assembly; models are keyed to reference ids by SQANTI3.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; n=$1; D=$LRGASP_RUN/run/$n; mkdir -p $D; cd $D; X=$LRGASP_DATA
case $n in
  hsim) FA=$R/grch38.fa; GUIDE=$R/v38.gtf;  REF=$X/sim/human.truth.gtf; ln -sf $LRGASP_RUN/map/hsim/x.bam x.bam; ln -sf $LRGASP_RUN/map/hsim/x.bam.bai x.bam.bai;;
  msim) FA=$R/grcm39.fa; GUIDE=$R/vM27.gtf; REF=$X/sim/mouse.truth.gtf; ln -sf $LRGASP_RUN/map/msim/x.bam x.bam; ln -sf $LRGASP_RUN/map/msim/x.bam.bai x.bam.bai;;
  wtc1) A=ENCFF563QZR;; wtc2) A=ENCFF370NFS;; wtc3) A=ENCFF245IPA;; h1_1) A=ENCFF853OFP;; h1_2) A=ENCFF400BQQ;; h1_3) A=ENCFF436GKZ;;
  de1) A=ENCFF712CBL;; de2) A=ENCFF731HST;; de3) A=ENCFF235QXW;; mix1) A=ENCFF525JUC;; mix2) A=ENCFF743MYM;; mix3) A=ENCFF372YUA;;
  *) echo "unknown $n"; exit 2;;
esac
case $n in wtc*|mix*|h1_*|de*) FA=$R/grch38.fa; GUIDE=$R/v38.gtf; REF=$X/qref/v38_sirvs.gtf
  [ -s x.bam ] || { gzip -dc $X/reads/$A.fastq.gz > $TMPDIR/reads.fq; $DR map --reads $TMPDIR/reads.fq --reads-type ccs --fasta $FA --out $D/x --bin $RUSTLE_BIN --threads $T 2> map.log; echo "map exit $? at $SECONDS s; $(tail -1 map.log)"; rm -f $TMPDIR/reads.fq; };;
esac
mkdir -p u g
t0=$SECONDS; [ -s u/x.final.gtf ] || $DR all --bam $D/x.bam --fasta $FA --out $D/u/x --bin $RUSTLE_BIN --threads $T > u.log 2>&1; echo "unguided exit $? wall $((SECONDS - t0)) s"
t0=$SECONDS; [ -s g/x.guided.gtf ] || $DR all --bam $D/x.bam --fasta $FA --guide $GUIDE --out $D/g/x --bin $RUSTLE_BIN --threads $T > g.log 2>&1; echo "guided exit $? wall $((SECONDS - t0)) s"
sq u $D/u/x.final.gtf $REF $FA &
sq g $D/g/x.guided.gtf $REF $FA &
wait; echo "done $SECONDS s"
