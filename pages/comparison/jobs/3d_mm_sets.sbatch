#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 01:00:00 -J yag_sets
# $PAGES_RUNS/mm/{a1,or}/sets.json (after 3c_mm_score.sh)
source ${SLURM_SUBMIT_DIR:-.}/env.sh; O=$J/lib; [ -z "$RUSTLE_ENV" ] || source $RUSTLE_ENV; export PATH=$PAGES_PATH:$PATH RUSTLE_REPO; : "${DENOVO_GGO_GFF:?gorilla RefSeq GFF3 (GGO_genomic.gff)}"; export DENOVO_GGO_GFF
python3 $O/yag_sets.py a1 & python3 $O/yag_sets.py or & wait
