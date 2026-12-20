#!/bin/bash
# xlift example (registers 2526 / 2536b / 2548, docs/WALKTHROUGH.md section 7): from two assemblies to a list of junctions
# one species uses and the other does not. Synthetic: species A and B, three genes, one planted difference (make_world.py).
# usage: test_data/xlift_example/run.sh [OUT_DIR] [THREADS]     (seconds; needs minimap2, samtools, python3 + pysam)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); out=${1:-run/xlift_example}; t=${2:-4}; tools=$here/../../tools
python3 "$here/make_world.py" "$out"
minimap2 -ax splice:hq -t "$t" "$out/B.fa" "$out/B.fq" 2> "$out/map.log" | samtools sort -o "$out/B.bam" - && samtools index "$out/B.bam"
samtools faidx "$out/A.fa"; samtools faidx "$out/B.fa"
# A's assembly lifted to B's genome, compared with B's assembly; B's reads and a spliced alignment check every `lacks` call
"$tools/rustle_pipeline.sh" xlift --fasta "$out/A.fa" --out "$out/A" --target "$out/B.fa" --target-gtf "$out/B.gtf" \
  --target-bam "$out/B.bam" --boundary --threads "$t" ${RUSTLE_BIN:+--bin "$RUSTLE_BIN"}
python3 - "$out" <<'PY'
import csv, sys
o = sys.argv[1]; R = list(csv.DictReader(open(o + '/A.xlift.xcmp.junctions.tsv'), delimiter='\t')); T = next(csv.DictReader(open(o + '/truth.tsv'), delimiter='\t'))
for r in R: print(r['a_genes'], f"A {r['a_start']}-{r['a_end']}", f"B {r['b_start']}-{r['b_end']}", r['status'], r['boundary'] or '-', sep='\t')
L = [r for r in R if r['status'] == 'lacks']
ok = len(L) == 1 and (L[0]['a_start'], L[0]['a_end']) == (T['a_start'], T['a_end']) and L[0]['boundary'] == 'agrees' and sum(r['status'] == 'shared' for r in R) == 3
print('xlift example:', 'ok, the list is the one planted difference' if ok else 'FAILED'); sys.exit(not ok)
PY
