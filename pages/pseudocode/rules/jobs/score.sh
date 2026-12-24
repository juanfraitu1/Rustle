#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 01:00:00 -o rules.score.%j.out
# usage: sbatch score.sh [SET...]   (from this folder, after arms.sbatch; environment as there)
# ../tables/patterns.SET.tsv = which arms hold each intron chain; score.SET.txt = the effect of every arm and the ladder, from it.
set -euo pipefail; : "${PAGE_RUN:?run root} ${PAGE_BIN:?folder of the release binaries} ${DATA:?data root} ${REFSEQ:?folder of the RefSeq truth GTFs}"
[ $# -gt 0 ] || set -- dme mmu dre es heart OR6737
T=${SLURM_SUBMIT_DIR:-$PWD}/../tables; CE="$PAGE_BIN/rustle chain-eval"
for s in "$@"; do
  IFS=$'\t' read -r _ _ _ _ truth keep _ < <(awk -F'\t' -v n="$s" '$1==n' "${PAGE_SETS:-${SLURM_SUBMIT_DIR:-$PWD}/sets.tsv}" | envsubst) || { echo "no set $s"; exit 2; }
  $CE rule-patterns "$s" "$PAGE_RUN/rules/$s" "$truth" "$keep" "$T/patterns.$s.tsv"
  $CE rule-table "$T/patterns.$s.tsv" > "$T/score.$s.txt.tmp"; mv "$T/score.$s.txt.tmp" "$T/score.$s.txt"
done
