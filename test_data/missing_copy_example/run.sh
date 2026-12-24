#!/bin/bash
# Missing-copy example (register 2478, docs/FAMILIES.md, chapter "Missing copies"): 21 synthetic families with one sequence
# left out of the reference. One read set, two references: without that sequence (ref) and with it (truth, the control). Each:
# map, assemble + families, stage `placed`; then per family whether the absent copy was called and where its reads went.
# Inputs (made once with seed 2478): genome.truth.fa.gz; genome.ref.fa is the same without the contigs `*_absent_*`;
# reads.fq.gz (HiFi-like, error 0.001, read names begin with the copy they come from); copies.tsv; families.tsv = scenario:
#   ABSENT@D   copies A and B in the reference; E = A + D substitutions is not; B = A + 1.5 D       80 reads per copy
#   LOW        as ABSENT@0.05, but E has 15 reads                                          (too few for the call rule)
#   ALLELE     H = A + 0.4 %: a second allele of A the reference lacks                      (a sequence, not a copy)
#   NULL       A, B (2 %), C (3 %) all in the reference                                     (nothing missing)
# usage: test_data/missing_copy_example/run.sh [OUT_DIR] [THREADS]      (a few minutes; RUSTLE_BIN=DIR as in usage_example)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); out=${1:-run/missing_copy_example}; t=${2:-8}; tools=$here/../../tools
mkdir -p "$out"
if [ ! -s "$out/genome.ref.fa.fai" ]; then
  gunzip -c "$here/genome.truth.fa.gz" > "$out/genome.truth.fa"; awk '/^>/{k = !/_absent_/} k' "$out/genome.truth.fa" > "$out/genome.ref.fa"
  gunzip -c "$here/reads.fq.gz" > "$out/reads.fq"; samtools faidx "$out/genome.truth.fa"; samtools faidx "$out/genome.ref.fa"
fi
for arm in ref truth; do
  g=$out/genome.$arm.fa; p=$out/$arm/x; mkdir -p "$out/$arm"
  [ -s "$p.bam" ] || "$tools/rustle_pipeline.sh" map --reads "$out/reads.fq" --reads-type flnc --fasta "$g" --out "$p" --threads "$t"
  "$tools/rustle_pipeline.sh" all --to families --bam "$p.bam" --fasta "$g" --out "$p" --threads "$t" ${RUSTLE_BIN:+--bin "$RUSTLE_BIN"}
  "$tools/rustle_pipeline.sh" placed --bam "$p.bam" --fasta "$g" --out "$p" --threads "$t" ${RUSTLE_BIN:+--bin "$RUSTLE_BIN"}
done
# Per family and reference: the sequences placed there; whether one is the absent copy's (>= 0.8 of its cluster's reads come
# from it: the truth of the read names, used here only), its call and hallmarks; the share of the absent copy's reads now on
# a placed sequence. Then one line per scenario.
score() {  # ARM
  local p=$out/$1/x.placed; [ -s "$p.tsv" ] || p=/dev/null
  { awk '{print "S\t" $0}' "$here/families.tsv"; awk '{print "C\t" $0}' "$here/copies.tsv"; awk 'NR % 4 == 1 {print "N\t" substr($0, 2)}' "$out/reads.fq"
    [ $p = /dev/null ] || { awk '{print "T\t" $0}' "$p.tsv"; awk '{print "L\t" $0}' "$p.calls.tsv"; gunzip -c "$p.reads.tsv.gz" | awk '{print "R\t" $0}'; }; } |
  awk -F'\t' -v OFS='\t' -v arm="$1" '
    function src(q) { sub(/\|.*/, "", q); return q }
    function fam(q) { q = src(q); return substr(q, 1, length(q) - 1) }
    function val(c, k) { return ((c, k) in T) ? T[c, k] : "." }
    $1 == "S" { if ($2 != "family") scenario[$2] = $3; next }
    $1 == "C" { if ($NF == "False") { absent[$3] = $2; out_of[$2] = 1 } next }
    $1 == "N" { reads[src($2)]++; next }
    !($1 in seen) { seen[$1]; for (i = 2; i <= NF; i++) col[$1, $i] = i; for (i = 2; i <= NF; i++) if ($1 == "T") name[i] = $i; next }
    $1 == "T" { c = $(col["T", "contig"]); placed[c]; for (i = 2; i <= NF; i++) T[c, name[i]] = $i; next }
    $1 == "R" { if ($(col["R", "contig"]) ~ /^PLACED_/ && src($(col["R", "read"])) in out_of) on[fam($(col["R", "read"]))]++; next }
    $1 == "L" { c = "PLACED_" (ncalls++); if (!(c in placed)) next
      n = split($(col["L", "read_names"]), q, ","); split("", k); split("", s); f = ""
      for (i = 1; i <= n; i++) { k[fam(q[i])]++; s[src(q[i])]++ }
      for (i = 1; i <= n; i++) if (f == "" || k[fam(q[i])] > k[f]) f = fam(q[i])
      here[f]++; if (f in absent && s[absent[f]] >= 0.8 * n) { own[f]++; if (own[f] == 1) first[f] = c } }
    END { for (f in scenario) { c = first[f]; sh = (f in absent) ? on[f] / reads[absent[f]] : 0
      print f, scenario[f], arm, here[f] + 0, (own[f] > 0) + 0, val(c, "call"), val(c, "subkb"), val(c, "equidistance"), val(c, "clip_excess"), val(c, "rule_c"), (f in absent) ? sprintf("%.2f", sh) : ".", own[f] + 0, sh } }' | LC_ALL=C sort
}
{ score ref; score truth; } > "$out/score.rows"
{ printf 'family\tscenario\treference\tplaced\tcalled_absent_copy\tcall\tsubkb\tequidistance\tclip_excess\trule_c\tabsent_reads_on_placed\n'; cut -f1-11 "$out/score.rows"
  printf '\nscenario\treference\tfamilies\tabsent copy called\tother placed sequences\trule_c yes\tmean share of absent-copy reads on a placed sequence\n'
  awk -F'\t' -v OFS='\t' '{k = $2 OFS $3; n[k]++; called[k] += $5; other[k] += $4 - $12; c[k] += $10 == "yes"; moved[k] += $13} END {for (k in n) print k, n[k], called[k], other[k], c[k], sprintf("%.2f", moved[k] / n[k])}' "$out/score.rows" | LC_ALL=C sort
} | tee "$out/score.txt"
