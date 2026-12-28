#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 01:30:00 -J trees_haps
#SBATCH --array=1-300%40
# Step 3 (row 2563 part B, about 4 min each): the chosen models lifted to one haplotype of ../tables/haps.txt.
# Gives $RUN/haps/NAME.fa and $RUN/haps/NAME/x.lift.tsv. Can run next to step 2.
set -uo pipefail; here=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; . "${TREES_CONFIG:-$here/config.sh}"; cd "$RUN"
S=$(sed -n ${SLURM_ARRAY_TASK_ID}p "$here/../tables/haps.txt"); [ -s haps/$S.fa ] && exit 0
T=${TMPDIR:-/tmp}/trees_$SLURM_JOB_ID; mkdir -p $T haps/$S; trap 'rm -rf $T' EXIT
zcat "$PANEL/$S.fa.gz" > $T/$S.fa && "$RUSTLE_BIN/rustle" fasta-index $T/$S.fa || { echo "genome $S FAILED"; exit 1; }
s=$SECONDS; lift chosen.gtf "$CHM13" $T/$S.fa haps/$S/x > haps/$S/lift.log 2>&1 || { echo "lift $S FAILED"; exit 1; }
python3 "$here/tree.py" seqs haps/$S/x chosen.gtf $T/$S.fa haps/$S.fa.tmp && mv haps/$S.fa.tmp haps/$S.fa
rm -f haps/$S/x.lifted.gff3 haps/$S/x.src.gff3 haps/$S/x.lift.introns.tsv haps/$S/x.lifted.gtf   # own intermediates; x.lift.tsv kept
echo "$S $((SECONDS - s)) s"
