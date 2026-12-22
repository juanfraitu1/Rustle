#!/bin/bash
#SBATCH -N1 -n1 -c 8 -t 01:00:00 -J trees_split
# Step 4 (after steps 2 and 3): one FASTA per model with human, chimpanzee and the haplotypes. Gives $RUN/panel_loci/*.fa.
set -uo pipefail; here=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; . "${TREES_CONFIG:-$here/config.sh}"; cd "$RUN"
echo "haplotypes with sequences: $(ls haps/*.fa | wc -l) of 300"
[ -d panel_loci ] || python3 "$here/tree.py" split panel_loci --need HSA,PTR HSA=fa/HSA.fa PTR=fa/PTR.fa $(for f in haps/*.fa; do echo $(basename $f .fa)=$f; done)
