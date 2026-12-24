#!/bin/bash
# reduce.sh OUTDIR: the two default assemblies -> small tables of the Soto tab (a few minutes, 8 processes).
#   a1.s1c, hg.s1c  Soto Table S1C genes with an exon touched by a Rustle exon (rule of soto_overlap/overlap.sh)
#   a1.f80, hg.f80  rows of 80_fams.chr.bed (gene span) touched by a Rustle exon
#   cells.tsv       covered >= half / touched / none, for full-length genes, partial copies, lncRNAs (rustle copy-score gene-cover)
set -euo pipefail; here=$(cd "$(dirname "$0")" && pwd); . "${SOTO_CONFIG:-$here/config.sh}"; out=${1:?usage: reduce.sh OUTDIR}; T=$here/../tables/truth; mkdir -p "$out"
for s in a1 hg; do ( e=$(mktemp -p "$RUN" $s.exons.XXXXXX); awk -F'\t' '$3=="exon"{print $1"\t"$4-1"\t"$5"\t.\t.\t"$7}' "$RUN/$s/x.final.gtf" > "$e"
  bedtools intersect -u -a "$T/soto.exons.bed" -b "$e" | cut -f4 | sort -u > "$out/$s.s1c"; bedtools intersect -u -a "$T/80_fams.chr.bed" -b "$e" > "$out/$s.f80"; rm -f "$e" ) & done
"$RUSTLE_BIN/rustle" copy-score gene-cover "$T" "a119b=Rustle=$RUN/a1/x.final.gtf" "hg002=Rustle=$RUN/hg/x.final.gtf" > "$out/cells.tsv"; wait; cat "$out/cells.tsv"; wc -l "$out"/*.s1c "$out"/*.f80
