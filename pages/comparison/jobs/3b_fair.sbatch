#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 01:00:00
# usage: sbatch -J STEM 3b_fair.sbatch   (user 2026-12-14: view 3 = every tool with its multimapper switch on)
# score/ID/fair.tab.txt and score/ID/cat/fair.tab.txt: as def.tab.txt, but FLAIR = --allow_paralogs and IsoQuant = --use_secondary
# ($PAGES_RUNS/fair/ID, 2c_tools_fair.sbatch; A119b and OR6737 from $PAGES_RUNS/mm/{a1,or}, 2b_tools_mm.sbatch). StringTie has no switch. Row names kept so build.py reads it unchanged.
set -uo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh; A=$PAGES_RUNS; CR=$A/cat/ref; n=$SLURM_JOB_NAME
export PATH=$PAGES_PATH:$PATH
IFS=$'\t' read _ t b fa REF g < <(row samples.tsv $n)
IFS=$'\t' read _ ST _ < <(row tools.tsv $n)
X=$A/fair/$n; [ $n = A119b ] && X=$A/mm/a1; [ $n = OR6737 ] && X=$A/mm/or
FL=$X/fl_par.isoforms.gtf; IQ=$X/iq_sec/x/x.transcript_models.gtf; D=$A/runs/$n; O=$A/score/$n
[ -s $FL ] && [ -s $IQ ] && [ -s $ST ] || { echo "missing input"; exit 1; }
cd $J/lib
for r in "$REF $O" "$CR/$t.gtf $O/cat"; do set -- $r
  python3 $PL/score.py $1 Rustle_def=$D/def/x.final.gtf Rustle_pri=$D/pri/x.final.gtf StringTie=$ST FLAIR=$FL IsoQuant=$IQ > $2/fair.tab.txt &
done; wait; paste $O/def.tab.txt $O/fair.tab.txt | cut -c1-200; echo "end $SECONDS s"
