#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 24:00:00
# usage: sbatch -J a1|or 2b_tools_mm.sbatch      (row 2336; a1 = A119b, or = OR6737; output $PAGES_RUNS/mm/a1|or)
# The other assemblers with their own multimapper switch on, same recipes as the public page otherwise (2a_tools.sbatch, r1646_isoquant):
#   fl      flair collapse --trust_ends                    (base, rerun here so the pair differs only in the switch)
#   fl_par  flair collapse --trust_ends --allow_paralogs   (a read counts for every first-pass isoform it fits equally well)
#   iq_sec  isoquant --polya_trimmed all --use_secondary   (base = r1646_isoquant/{a,g}.dn_pt)
# StringTie -L has no switch: rlink.cpp:713 returns on every secondary / supplementary record in long-read mode.
set -uo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh; n=$SLURM_JOB_NAME; D=$PAGES_RUNS/mm/$n; IQ=$ISOQUANT_TOML
export PATH=$FLAIR_PATH:$PAGES_PATH:$PATH
case $n in a1) s=A119b;; or) s=OR6737;; *) exit 1;; esac; IFS=$'\t' read _ t BAM FA _ < <(row samples.tsv $s)   # the original named the same two BAMs by another path
mkdir -p $D $TMPDIR/fl $TMPDIR/flp || exit 1; cd $D
run() { local s=$SECONDS; "${@:2}" > $D/$1.log 2>&1; echo "$1 exit $? $((SECONDS-s)) s"; }
[ -s iq_sec/x/x.transcript_models.gtf ] || run iq_sec pixi run --manifest-path $IQ isoquant -d pacbio_ccs --bam $BAM --reference $FA -o $D/iq_sec -p x -t 24 --polya_trimmed all --use_secondary &
run fastq samtools fastq -@ 8 -F 0x900 -0 $TMPDIR/reads.fastq $BAM &
[ -s flair.bed ] || run bam2bed $RUSTLE_BIN/rustle bam-to-bed12 $BAM $D/flair.bed
wait %2 2>/dev/null; wait $(jobs -p | tail -1) 2>/dev/null
[ -s fl.isoforms.gtf ] || run fl flair collapse -q $D/flair.bed -g $FA -r $TMPDIR/reads.fastq -o $D/fl -t 20 --trust_ends --temp_dir $TMPDIR/fl &
[ -s fl_par.isoforms.gtf ] || run fl_par flair collapse -q $D/flair.bed -g $FA -r $TMPDIR/reads.fastq -o $D/fl_par -t 20 --trust_ends --allow_paralogs --temp_dir $TMPDIR/flp &
wait; rm -rf $TMPDIR/reads.fastq
for f in fl.isoforms.gtf fl_par.isoforms.gtf iq_sec/x/x.transcript_models.gtf; do echo "$f $(awk -F'\t' '$3=="transcript"' $D/$f 2>/dev/null | wc -l)"; done
bash $J/3c_mm_score.sh $n; echo "end $SECONDS s"
