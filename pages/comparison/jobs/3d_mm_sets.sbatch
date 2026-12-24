#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 01:00:00 -J yag_sets
# $PAGES_RUNS/mm/{a1,or}/sets.json (after 3c_mm_score.sh): who finds what at the Y-ampliconic genes, each tool with its switch on
source ${SLURM_SUBMIT_DIR:-.}/env.sh; export PATH=$PAGES_PATH:$PATH; A=$PAGES_RUNS
sets() { local n=$1 s=$2 D=$A/mm/$1 REF ST _
  IFS=$'\t' read _ _ _ _ REF _ < <(row samples.tsv $s); IFS=$'\t' read _ ST _ < <(row tools.tsv $s)
  $RUSTLE_BIN/rustle copy-score y-sets $s $REF $D/yag.genes.tsv $D/copies.sets.tsv $D/sets.json "Rustle_primary=$A/runs/$s/pri/x.final.gtf" "Rustle_default=$A/runs/$s/def/x.final.gtf" "StringTie=$ST" "FLAIR_paralogs=$D/fl_par.isoforms.gtf" "IsoQuant_secondary=$D/iq_sec/x/x.transcript_models.gtf"; }
sets a1 A119b & sets or OR6737 & wait
