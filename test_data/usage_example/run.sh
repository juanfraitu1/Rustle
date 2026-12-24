#!/bin/bash
# The whole path on four small libraries: reads -> alignments -> one pooled assembly + counts -> differential usage.
# usage: test_data/usage_example/run.sh [OUT_DIR] [THREADS]     (1 to 3 min; see docs/WALKTHROUGH.md)
# RUSTLE_BIN=DIR when the binaries are not in target/release.
# Data: ENCODE PacBio libraries cut to the reads of CHM13v2.0 chr2:237,800,000-239,300,000 (contig chr2_part in genome.fa.gz):
#   lung_d1 ENCSR261GOA, lung_d2 ENCSR986WKB (lower lobe of left lung), atrium_d1 ENCSR553SVP, atrium_d2 ENCSR435UUS (right
#   cardiac atrium); donors 1 and 2; 2,941 / 909 / 1,949 / 715 reads.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd); out=${1:-run/usage_example}; t=${2:-8}; tools=$here/../../tools
libs="lung_d1 lung_d2 atrium_d1 atrium_d2"
mkdir -p "$out"; gunzip -c "$here/genome.fa.gz" > "$out/genome.fa"; samtools faidx "$out/genome.fa"
# 1. map each library (flnc = PacBio reads after isoseq refine)
for s in $libs; do
  [ -s "$out/$s.bam" ] || "$tools/rustle_pipeline.sh" map --reads "$here/$s.fq.gz" --reads-type flnc --fasta "$out/genome.fa" --out "$out/$s" --threads "$t"
done
# 2. one assembly for all libraries, and the reads per transcript and library
"$tools/rustle_pipeline.sh" all --bam "$out/lung_d1.bam,$out/lung_d2.bam,$out/atrium_d1.bam,$out/atrium_d2.bam" --samples lung_d1,lung_d2,atrium_d1,atrium_d2 \
  --fasta "$out/genome.fa" --out "$out/x" --threads "$t" ${RUSTLE_BIN:+--bin "$RUSTLE_BIN"}
# 3. design and tests
{ echo "sample condition bam"; for s in $libs; do echo "$s ${s%_d?} $out/$s.bam"; done; } > "$out/design.tsv"
"$tools/rustle_pipeline.sh" usage "$out/x" "$out/design.tsv" "$out/usage" --threads "$t" --contrast atrium:lung
echo "transcripts: $(grep -c -P '\ttranscript\t' "$out/x.final.gtf") in $out/x.final.gtf; count table $out/x.counts.tsv; usage tables in $out/usage/"
