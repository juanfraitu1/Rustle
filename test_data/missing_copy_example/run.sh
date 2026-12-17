#!/bin/bash
# Missing-copy example (register 2478, docs/FAMILIES.md, chapter "Missing copies"): synthetic families with one copy left out of the reference.
# One read set, two references: without the copy (ref) and with it (truth, the control). Each: map, assemble + families,
# stage `placed`; then score.py tells, per family, whether the absent copy was called and where its reads went.
# usage: test_data/missing_copy_example/run.sh [OUT_DIR] [THREADS]      (a few minutes; RUSTLE_BIN=DIR as in usage_example)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); out=${1:-run/missing_copy_example}; t=${2:-8}; tools=$here/../../tools
[ -s "$out/reads.E0.fq" ] || python3 "$here/make_world.py" "$out"
for arm in ref truth; do
  g=$out/genome.$arm.fa; p=$out/$arm/x; mkdir -p "$out/$arm"
  [ -s "$p.bam" ] || "$tools/rustle_pipeline.sh" map --reads "$out/reads.E0.fq" --reads-type flnc --fasta "$g" --out "$p" --threads "$t"
  "$tools/rustle_pipeline.sh" all --to families --bam "$p.bam" --fasta "$g" --out "$p" --threads "$t" ${RUSTLE_BIN:+--bin "$RUSTLE_BIN"}
  "$tools/rustle_pipeline.sh" placed --bam "$p.bam" --fasta "$g" --out "$p" --threads "$t" ${RUSTLE_BIN:+--bin "$RUSTLE_BIN"}
done
python3 "$here/score.py" "$out" | tee "$out/score.txt"
