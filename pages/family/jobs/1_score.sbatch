#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 03:00:00
# sbatch -o OUT/%x.%j.out 1_score.sbatch OUT_DIR SAMPLE... : the family step off and on, and the other tools, on the comparison runs (../../comparison/jobs).
# Off = final.gtf without the transcripts tagged rescued "family" (the step changes nothing else, docs/FAMILIES.md row 2605).
# The other tools with their multimapper switch on, as in 3b_fair.sbatch. LEDGER = ledger.py of row 2605.
set -uo pipefail
H=${SLURM_SUBMIT_DIR:-$PWD}; cd $H/../../comparison/jobs; SLURM_SUBMIT_DIR=$PWD; source ./env.sh;  A=$PAGES_RUNS; export PATH=$PAGES_PATH:$PATH PYTHONDONTWRITEBYTECODE=1
set +u; [ -z "${RUSTLE_ENV:-}" ] || source $RUSTLE_ENV; set -u
export PYTHONPATH=${FAMTRUTH:-$RUSTLE_REPO/bench/denovo_eval}   # folder with famtruth.py, which ledger.py imports (removed from the repo 25 Dec 2026, in git at 5aef9c46)
O=$1; shift; LEDGER=${LEDGER:-$PAGES_DATA/r2605_family_members/ledger.py}
for n in "$@"; do
  IFS=$'\t' read _ t b fa REF g < <(row samples.tsv $n); IFS=$'\t' read _ ST _ < <(row tools.tsv $n)
  X=$A/fair/$n; [ $n = A119b ] && X=$A/mm/a1; [ $n = OR6737 ] && X=$A/mm/or
  D=$O/$n; mkdir -p $D; F=$A/runs/$n/def/x.final.gtf
  awk -F'\t' 'match($9,/transcript_id "[^"]+"/){t=substr($9,RSTART,RLENGTH)} NR==FNR{if($3=="transcript"&&$9~/rescued "family"/)d[t]=1;next} !(t in d)' $F $F > $D/off.gtf
  python3 $H/effect.py $F $REF $D/effect.json &
  unset LEDGER_REFSEQ; if [ $t != HSA ]; then R=$REF; [[ $R != *.gz ]] || { zcat $R > $D/ref.gtf; R=$D/ref.gtf; }; export LEDGER_REFSEQ=$R; fi
  NP=60 python3 $LEDGER $b $D/ledger.tsv off=$D/off.gtf on=$F StringTie=$ST FLAIR=$X/fl_par.isoforms.gtf IsoQuant=$X/iq_sec/x/x.transcript_models.gtf 2> $D/ledger.err; echo "$n ledger exit $? $SECONDS s"
  wait; python3 $(dirname $LEDGER)/total.py $D/ledger.tsv | head -2; rm -f $D/ref.gtf
done; echo finished
