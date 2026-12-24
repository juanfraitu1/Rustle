#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 20:00:00
# usage: sbatch -J SET 00_other_tools.sbatch     (SET = dme mmu dre sce es heart; export RUN RUSTLE RUSTLE_BIN first, see config.sh)
# StringTie, IsoQuant and FLAIR on one dataset, without and with the guide. Run ONCE: a change of a Rustle default does not touch these.
# The guide = the answer key / annotation with 5/16 of its transcripts hidden (guide_proto.py split, GUIDE_HIDE=tx); heart uses the guide of es.
# Commands of the runs behind the published page (17 Nov to 14 Dec 2026). Not re-run for this folder: see HOWTO, "not reproduced".
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; . $H/paths.sh $SLURM_JOB_NAME
export GUIDE_HIDE=tx; mkdir -p $O $TMPDIR/fl; cd $O
run() { local s=$SECONDS; "${@:2}" > $O/$1.log 2>&1; echo "$1 exit $? $((SECONDS-s)) s"; }
S=${STRINGTIE_BIN:+$STRINGTIE_BIN/}stringtie; [ -n "${FLAIR_BIN:-}" ] && PATH=$FLAIR_BIN:$PATH
run st_dn $S -L -p 8 -o $ST $BAM &
run iq_dn $ISOQUANT -d pacbio_ccs --bam $BAM --reference $FA -o $O/iq_dn -p x -t 18 &
( run fastq samtools fastq -@ 8 -F 0x900 -0 $TMPDIR/reads.fastq $BAM; run bam2bed $RUSTLE_BIN/rustle bam-to-bed12 $BAM $O/flair.bed
  run fl_dn flair collapse -q $O/flair.bed -g $FA -r $TMPDIR/reads.fastq -o $O/fl_dn -t 8 --trust_ends --temp_dir $TMPDIR/fl
  [ $n = sce ] && exit 0; while [ ! -s $GP.guide.gtf ]; do sleep 20; done
  fl_gd() { flair correct -q $O/flair.bed -f $GP.guide.gtf -o $O/fl_c -t 18 && flair collapse -q $O/fl_c_all_corrected.bed -g $FA -r $TMPDIR/reads.fastq -f $GP.guide.gtf -o $O/fl_gd -t 18 --trust_ends --temp_dir $TMPDIR/fl; }
  run fl_gd fl_gd ) &
if [ $n != sce ]; then
  [ -s $GP.guide.gtf ] || python3 $H/guide_proto.py split $REF $GP || exit 1
  sed 's/transcript_id "/transcript_id "T./' $GP.guide.gtf > $O/g.guide.iq.gtf
  run st_gd $S -L -p 8 -G $GP.guide.gtf -o $STG $BAM &
  run support python3 $H/guide_proto.py support $BAM $GP.guide.gtf $SUP &
  run iq_gd $ISOQUANT -d pacbio_ccs --bam $BAM --reference $FA -o $O/iq_gd -p x -t 18 --genedb $O/g.guide.iq.gtf &
fi
wait; echo "end $SECONDS s"
