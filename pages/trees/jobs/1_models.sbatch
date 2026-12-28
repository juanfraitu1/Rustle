#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 10:00:00 -J trees_models
# Step 1 (register row 2538, without its compare part): the five ape assemblies lifted to CHM13, union of the intron chains,
# the union lifted to each of the six genomes; then one model per locus among those lifted whole to all six (row 2563).
# Submit from this folder. Gives $RUN/union.gtf, $RUN/union_to_SP/x.*, $RUN/chosen.gtf.
set -uo pipefail; here=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; . "${TREES_CONFIG:-$here/config.sh}"; mkdir -p "$RUN"; cd "$RUN"
for a in GGO PTR PPA PPY PAB; do
  O=${a}_to_HSA; [ -s $O/x.lift.tsv ] && continue; mkdir -p $O
  s=$SECONDS; lift "$ASM/$a/g.final.gtf" "$(fa $a)" "$(fa HSA)" $O/x > $O/lift.log 2>&1 || { echo "lift $a failed"; exit 1; }; echo "lift $a $((SECONDS - s)) s"
done
[ -s union.gtf ] || "$RUSTLE_BIN/rustle" xlift pan-union union.gtf "$ASM/HSA/g.final.gtf" GGO=GGO_to_HSA/x PTR=PTR_to_HSA/x PPA=PPA_to_HSA/x PPY=PPY_to_HSA/x PAB=PAB_to_HSA/x || exit 1
[ "${STEP:-}" != union ] || exit 0   # STEP=union: stop here, the six lifts below run as jobs side by side
for b in HSA GGO PTR PPA PPY PAB; do
  O=union_to_$b; [ -s $O/x.lift.tsv ] && continue; mkdir -p $O
  s=$SECONDS; lift union.gtf "$(fa HSA)" "$(fa $b)" $O/x > $O/lift.log 2>&1 || { echo "lift union $b failed"; exit 1; }; echo "lift union -> $b $((SECONDS - s)) s"
done
python3 "$here/tree.py" selftest || exit 1
python3 "$here/tree.py" select union.gtf chosen.gtf $(for a in HSA PTR PPA GGO PPY PAB; do echo union_to_$a/x; done)
