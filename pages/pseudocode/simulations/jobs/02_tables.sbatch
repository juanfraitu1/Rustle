#!/bin/bash
#SBATCH -N1 -n1 -c 8 -t 00:30:00
# usage: sbatch 02_tables.sbatch   (after every 01_rustle_set job is done; ARM as there). Writes ../tables from $RUN: nothing large is copied.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; ARM=${ARM:-now}; T=$H/../tables
$CE sets $SETS $RUN $ARM > $T/scores.end2.tsv      # file name kept from 15 Dec 2026: the scores build.py reads
$CE sirv $SETS $RUN $ARM > $T/sirv.end2.txt
$CE class-codes $RUN/gffc > $T/class_codes.tsv; mkdir -p $T/gffcompare; for n in dme mmu dre es heart; do sed -E 's|^#\S*/gffcompare |#gffcompare |' $RUN/gffc/$n/cmp.stats > $T/gffcompare/$n.stats; done
$CE sqanti-codes $RUN/sqanti > $T/sqanti_categories.tsv
for n in dme mmu dre es heart; do cp $RUN/guided/$n/guided.txt $T/guided/$n.guided.txt; cp $RUN/guided/$n/union.txt $T/guided/$n.union.txt; done
# ERCC spike-ins of the two real mouse libraries (heart: FLAIR left out, as on the published table)
(. $H/paths.sh es; $CE ercc $BAM 3 Rustle=$RUN/runs/es/$ARM/x.final.gtf StringTie=$ST IsoQuant=$IQ FLAIR=$FL > $T/ercc.es.txt)
(. $H/paths.sh heart; $CE ercc $BAM 3 Rustle=$RUN/runs/heart/$ARM/x.final.gtf StringTie=$ST IsoQuant=$IQ FLAIR=$FL > $T/ercc.heart.txt)
! grep MISSING $T/scores.end2.tsv; cat $T/sirv.end2.txt
