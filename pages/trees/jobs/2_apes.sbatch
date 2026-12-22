#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 06:00:00 -J trees_apes
# Step 2 (row 2563 part A, 27 min on 72 cores): lifts to siamang and macaque, sequences, one alignment per model, concatenated
# alignment, distances, site patterns, maximum likelihood tree with bootstrap, site concordance. Gives $RUN/apes.*.
set -uo pipefail; here=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")" && pwd)}; . "${TREES_CONFIG:-$here/config.sh}"; cd "$RUN"; mkdir -p fa
T="python3 $here/tree.py"
for a in HSA PTR PPA GGO PPY PAB; do [ -s fa/$a.fa ] || $T seqs union_to_$a/x chosen.gtf "$(fa $a)" fa/$a.fa || exit 1; done
for o in SSY MFA; do
  [ $o = SSY ] && G=$SSY_FA || G=$MFA_FA; mkdir -p to_$o
  [ -s to_$o/x.lift.tsv ] || { s=$SECONDS; lift chosen.gtf "$CHM13" "$G" to_$o/x > to_$o/lift.log 2>&1 || { echo "lift $o failed"; exit 1; }; echo "lift $o $((SECONDS - s)) s"; }
  [ -s fa/$o.fa ] || $T seqs to_$o/x chosen.gtf "$G" fa/$o.fa || exit 1
done
[ -d ape_loci ] || $T split ape_loci --need HSA,PTR,PPA,GGO,PPY,PAB $(for a in HSA PTR PPA GGO PPY PAB SSY MFA; do echo $a=fa/$a.fa; done) || exit 1
s=$SECONDS; find ape_loci -name '*.fa' | xargs -P "$THREADS" -I{} sh -c '[ -s {}.aln ] || mafft --auto --quiet --thread 1 {} > {}.aln'
rename .fa.aln .aln ape_loci/*.fa.aln; echo "mafft $((SECONDS - s)) s"
$T species ape_loci apes HSA PTR PPA GGO PPY PAB SSY MFA || exit 1
iqtree2 -s apes.concat.fa -m GTR+F+G4 -B 1000 -T "$THREADS" -o MFA --prefix apes -redo > iqtree.log 2>&1 || { echo iqtree failed; exit 1; }
iqtree2 -t apes.contree -s apes.concat.fa --scf 100 -T "$THREADS" --prefix apes.scf -redo > scf.log 2>&1 || echo "scf failed"
cat apes.contree apes.dist.tsv apes.patterns.tsv
