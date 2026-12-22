#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 03:00:00 -J trees_aln
#SBATCH --array=0-13
# Step 5: mafft on every panel model, spread over 14 nodes (one node would need about 8.5 h). Gives $RUN/panel_loci/*.fa.aln.
set -uo pipefail; here=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; . "${TREES_CONFIG:-$here/config.sh}"; cd "$RUN"
ls panel_loci | grep '\.fa$' | awk -v k=$SLURM_ARRAY_TASK_ID 'NR % 14 == k' | xargs -P "$THREADS" -I{} sh -c '[ -s panel_loci/{}.aln ] || { mafft --auto --quiet --thread 1 panel_loci/{} > panel_loci/{}.part && mv panel_loci/{}.part panel_loci/{}.aln; }'
