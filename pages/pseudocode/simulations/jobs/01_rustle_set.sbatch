#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 08:00:00
# usage: sbatch -J SET 01_rustle_set.sbatch     (SET = dme mmu dre sce es heart; export RUN RUSTLE RUSTLE_BIN first, see config.sh)
# Rustle on one dataset at the defaults of the checkout, on primary alignments as the other tools (--seed-pool primary), without and with
# the guide; then gffcompare class codes, the guided score and SQANTI3 for all four tools. Other tools' GTFs: sets.tsv / 00_other_tools.sbatch.
# RERUN THIS after a Rustle default changes (ARM=name keeps the old run: runs/SET/ARM).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; . $H/paths.sh $SLURM_JOB_NAME
export GUIDE_HIDE=tx; ARM=${ARM:-now}; D=$RUN/runs/$n/$ARM; mkdir -p $D
P="bash $RUSTLE/tools/rustle_pipeline.sh assemble --threads 36 --bin $RUSTLE_BIN --bam $BAM --fasta $FA --seed-pool primary"
if [ $n = sce ]; then [ -s $D/x.final.gtf ] || $P --out $D/x > $D.log 2>&1; echo "rustle exit $? $SECONDS s"; exit; fi   # yeast: accuracy panel only
[ -s $D/x.guided.gtf ] || $P --guide $GP.guide.gtf --out $D/x > $D.log 2>&1; echo "rustle exit $? $SECONDS s"   # x.final.gtf = de novo arm, x.guided.gtf = guided arm
[ -s $D/x.final.gtf ] && [ -s $D/x.guided.gtf ] || { echo "assembly missing"; exit 1; }
# class codes (multi-exon counting is done by reduce_class_codes.py)
G=$RUN/gffc/$n; mkdir -p $G; keep $REF $G/ref.gtf $KEEP; keep $D/x.final.gtf $G/rustle.gtf $KEEP; keep $ST $G/stringtie.gtf $KEEP; keep $FL $G/flair.gtf $KEEP; keep $IQ $G/isoquant.gtf $KEEP
(cd $G && gffcompare -r ref.gtf -o cmp rustle.gtf stringtie.gtf flair.gtf isoquant.gtf > log 2>&1 && touch done; echo "gffcompare exit $?") &
# guided score: hidden transcripts found and precision outside the guide; union = hidden transcripts found by any tool
U=$RUN/guided/$n; mkdir -p $U; keep $REF $U/sc.ref.gtf $KEEP; keep $D/x.final.gtf $U/sc.rustle_dn.gtf $KEEP; keep $D/x.guided.gtf $U/sc.rustle.gtf $KEEP
keep $STG $U/sc.stringtie.gtf $KEEP; keep $FLG $U/sc.flair.gtf $KEEP; keep $IQG $U/sc.isoquant.gtf $KEEP
(python3 $H/guide_proto.py score $U/sc.ref.gtf $GP $SUP "ours de novo=$U/sc.rustle_dn.gtf" "ours guided=$U/sc.rustle.gtf" "StringTie -G=$U/sc.stringtie.gtf" "FLAIR guided=$U/sc.flair.gtf" "IsoQuant guided=$U/sc.isoquant.gtf" > $U/guided.txt 2> $U/guided.err
 python3 $H/guided_union.py $U/sc.ref.gtf $GP $U/sc.rustle.gtf $U/sc.stringtie.gtf $U/sc.flair.gtf $U/sc.isoquant.gtf > $U/union.txt 2> $U/union.err; echo "guided exit $?") &
# SQANTI3 6.1, no ORF prediction / short reads / CAGE; the other tools only when their table is not there yet
Q=$RUN/sqanti/$n; mkdir -p $Q; BASEPATH=$PATH
for t in rustle stringtie flair isoquant; do [ $t = rustle ] || [ ! -s $Q/$t/x_classification.txt ] || continue
  (python3 $H/sqanti_prep.py $G/$t.gtf $Q/$t.in.gtf 2> $Q/$t.prep.log && (cd $Q && PATH=${SQANTI_BIN:+$SQANTI_BIN:}$BASEPATH sqanti3_qc.py --isoforms $Q/$t.in.gtf --refGTF $G/ref.gtf --refFasta $FA --report skip -t 16 -d $Q/$t -o x > $Q/$t.log 2>&1); echo "sqanti $t exit $? $SECONDS s"; rm -f $Q/$t.in.gtf) &
done
wait
[ -e $G/done ] && [ -s $U/union.txt ] && [ $(wc -l < $U/guided.txt) -ge 6 ] && [ $(ls $Q/*/x_classification.txt | wc -l) = 4 ] && touch $Q/done $RUN/runs/$n.$ARM.done; echo "end $SECONDS s"
