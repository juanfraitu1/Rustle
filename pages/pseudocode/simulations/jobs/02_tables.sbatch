#!/bin/bash
#SBATCH -N1 -n1 -c 8 -t 00:30:00
# usage: sbatch 02_tables.sbatch   (after every 01_rustle_set job is done; ARM as there). Writes ../tables from $RUN: nothing large is copied.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; ARM=${ARM:-now}; T=$H/../tables
python3 $H/score.py $SETS $RUN $ARM > $T/scores.end2.tsv      # file name kept from 15 Dec 2026: the scores build.py reads
python3 $H/sirv.py $SETS $RUN $ARM > $T/sirv.end2.txt
python3 $H/reduce_class_codes.py $RUN/gffc > $T/class_codes.tsv
python3 $H/reduce_sqanti.py $RUN/sqanti > $T/sqanti_categories.tsv
for n in dme mmu dre es heart; do cp $RUN/guided/$n/guided.txt $T/guided/$n.guided.txt; cp $RUN/guided/$n/union.txt $T/guided/$n.union.txt; done
# ERCC spike-ins of the two real mouse libraries (heart: FLAIR left out, as on the published table)
(. $H/paths.sh es; python3 $H/ercc.py $BAM 3 Rustle=$RUN/runs/es/$ARM/x.final.gtf StringTie=$ST IsoQuant=$IQ FLAIR=$FL > $T/ercc.es.txt)
(. $H/paths.sh heart; python3 $H/ercc.py $BAM 3 Rustle=$RUN/runs/heart/$ARM/x.final.gtf StringTie=$ST IsoQuant=$IQ FLAIR=$FL > $T/ercc.heart.txt)
! grep MISSING $T/scores.end2.tsv; cat $T/sirv.end2.txt
