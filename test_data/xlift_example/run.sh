#!/bin/bash
# xlift example (registers 2526 / 2536b / 2548, docs/WALKTHROUGH.md section 7): from two assemblies to a list of junctions
# one species uses and the other does not. Synthetic (seed 2548): genomes A and B (B = A + 1 % substitutions), three genes on
# one contig. Both species splice `same` alike. In `differ` species A ends the first intron at one acceptor and species B at
# another, 45 bases further on; both acceptor sites exist in both genomes. `quiet` is a gene only A expresses. The planted
# difference (truth.tsv) is A's junction of `differ`: B has the site and the depth, and no B read carries it.
# Inputs: A.fa, B.fa; A.gtf, B.gtf (the assemblies, 40 reads per transcript); B.fq (B's reads).
# usage: test_data/xlift_example/run.sh [OUT_DIR] [THREADS]     (seconds; needs minimap2)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); out=${1:-run/xlift_example}; t=${2:-4}; tools=$here/../../tools; rustle=${RUSTLE_BIN:-$here/../../target/release}/rustle
mkdir -p "$out"; for f in A.fa B.fa B.fq; do gunzip -c "$here/$f.gz" > "$out/$f"; done; cp "$here"/{A.gtf,B.gtf,truth.tsv} "$out/"
minimap2 -ax splice:hq -t "$t" "$out/B.fa" "$out/B.fq" 2> "$out/map.log" | "$rustle" bam-sort "$out/B.bam" > /dev/null
"$rustle" fasta-index "$out/A.fa"; "$rustle" fasta-index "$out/B.fa"
# A's assembly lifted to B's genome, compared with B's assembly; B's reads and a spliced alignment check every `lacks` call
"$tools/rustle_pipeline.sh" xlift --fasta "$out/A.fa" --out "$out/A" --target "$out/B.fa" --target-gtf "$out/B.gtf" \
  --target-bam "$out/B.bam" --boundary --threads "$t" ${RUSTLE_BIN:+--bin "$RUSTLE_BIN"}
awk -F'\t' -v OFS='\t' '
  FNR == 1 { split("", c); for (i = 1; i <= NF; i++) c[$i] = i; next }
  NR == FNR { start = $c["a_start"]; end = $c["a_end"]; next }
  { st = $c["status"]; b = $c["boundary"]; n[st]++; print $c["a_genes"], "A " $c["a_start"] "-" $c["a_end"], "B " $c["b_start"] "-" $c["b_end"], st, b == "" ? "-" : b
    if (st == "lacks" && $c["a_start"] == start && $c["a_end"] == end && b == "agrees") hit = 1 }
  END { ok = hit && n["lacks"] == 1 && n["shared"] == 3; print "xlift example: " (ok ? "ok, the list is the one planted difference" : "FAILED"); exit !ok }' "$out/truth.tsv" "$out/A.xlift.xcmp.junctions.tsv"
