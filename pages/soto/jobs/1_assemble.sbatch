#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 3:00:00 -J soto_asm
# Step 1: Rustle at its defaults on A119b and HG002, and A119b with primary alignments only (about 40 min each on 72 cores).
# Submit from this folder: sbatch 1_assemble.sbatch. Gives $RUN/{a1,hg,a1pri}/x.final.gtf (+ x.gtf, x.polish_reasons.tsv, read by step 2).
set -euo pipefail; here=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; . "${SOTO_CONFIG:-$here/config.sh}"
unset RUSTLE_DEBUG RUSTLE_FAMILY_MEMBERS; export PYTHONDONTWRITEBYTECODE=1
# optional argument a1 | hg | a1pri: only that one, for three jobs side by side
W=${1:-}; run() { [ -z "$W" ] || [ "$W" = "$1" ] || return 0; n=$1 bam=$2; shift 2; mkdir -p "$RUN/$n"; TMPDIR=$RUN/$n bash "$RUSTLE/tools/rustle_pipeline.sh" assemble "$@" --bam "$bam" --fasta "$FASTA" --out "$RUN/$n/x" --bin "$RUSTLE_BIN" --threads "$THREADS" > "$RUN/$n.log" 2>&1; echo "$n exit $? $SECONDS s"; }
run a1 "$BAM_A119B" --seed-pool good
run hg "$BAM_HG002" --seed-pool good
run a1pri "$BAM_A119B" --seed-pool primary
