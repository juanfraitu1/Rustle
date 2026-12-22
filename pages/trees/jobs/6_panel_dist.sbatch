#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 02:00:00 -J trees_dist
# Step 6: pairwise differences per compared base over all models ($RUN/panel.dist.tsv), X and Y models lifted whole per
# haplotype ($RUN/sexchr.tsv), and the same distances over autosomal models only ($RUN/auto/panel.dist.tsv).
set -uo pipefail; here=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; . "${TREES_CONFIG:-$here/config.sh}"; cd "$RUN"
echo "alignments $(ls panel_loci | grep -c 'aln$') of $(ls panel_loci | grep -c '\.fa$')"
ls panel_loci/*.fa.aln > /dev/null 2>&1 && rename .fa.aln .aln panel_loci/*.fa.aln
python3 "$here/tree.py" panel panel_loci panel --threads "$THREADS" || exit 1
for s in $(cat "$here/../tables/haps.txt"); do echo "$s $(awk -F'\t' '$3 ~ /^chrX:/ && $11==1' haps/$s/x.lift.tsv | wc -l) $(awk -F'\t' '$3 ~ /^chrY:/ && $11==1' haps/$s/x.lift.tsv | wc -l)"; done > sexchr.tsv
mkdir -p auto/panel_loci
awk '$3=="transcript" && $1!="chrX" && $1!="chrY"' chosen.gtf | grep -o 'transcript_id "[^"]*"' | cut -d'"' -f2 | while read t; do [ -e panel_loci/$t.aln ] && ln -sf ../../panel_loci/$t.aln auto/panel_loci/$t.aln; done
cd auto && python3 "$here/tree.py" panel panel_loci panel --threads "$THREADS"
