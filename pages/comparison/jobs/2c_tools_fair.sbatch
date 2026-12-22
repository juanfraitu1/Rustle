#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 24:00:00
# usage: sbatch -J STEM 2c_tools_fair.sbatch    (user 2026-12-14: once Rustle uses secondaries, the other tools get their own switch)
# FLAIR and IsoQuant with their multimapper switch on, otherwise the page's recipe (2a_tools.sbatch; 2b_tools_mm.sbatch does A119b and OR6737):
#   fl_par  flair collapse --trust_ends --allow_paralogs     iq_sec  isoquant (no other flag, as apetools iq_dn) --use_secondary
# StringTie -L has no switch. Reuses $PAGES_DATA/apetools/STEM/flair.bed (2a_tools.sbatch). Writes only in $PAGES_RUNS/fair/STEM.
set -uo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh; n=$SLURM_JOB_NAME; D=$PAGES_RUNS/fair/$n; IQ=$ISOQUANT_TOML; A=$PAGES_DATA/apetools/$n
export PATH=$FLAIR_PATH:$PAGES_PATH:$PATH
IFS=$'\t' read _ t BAM FA _ < <(row samples.tsv $n)
[ -s "$BAM" ] && [ -s "$FA" ] && [ -s $A/flair.bed ] || { echo "missing input"; exit 1; }
mkdir -p $D $TMPDIR/flp || exit 1; cd $D
run() { local s=$SECONDS; "${@:2}" > $D/$1.log 2>&1; echo "$1 exit $? $((SECONDS-s)) s"; }
[ -s iq_sec/x/x.transcript_models.gtf ] || run iq_sec pixi run --manifest-path $IQ isoquant -d pacbio_ccs --bam $BAM --reference $FA -o $D/iq_sec -p x -t 24 --use_secondary &
run fastq samtools fastq -@ 8 -F 0x900 -0 $TMPDIR/reads.fastq $BAM
[ -s fl_par.isoforms.gtf ] || run fl_par flair collapse -q $A/flair.bed -g $FA -r $TMPDIR/reads.fastq -o $D/fl_par -t 40 --trust_ends --allow_paralogs --temp_dir $TMPDIR/flp
wait; rm -rf $TMPDIR/reads.fastq
for f in fl_par.isoforms.gtf iq_sec/x/x.transcript_models.gtf; do echo "$f $(awk -F'\t' '$3=="transcript"' $D/$f 2>/dev/null | wc -l)"; done; echo "end $SECONDS s"
