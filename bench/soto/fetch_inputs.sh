#!/bin/bash
# Public inputs of the Soto 2025 replication (CHM13 v1.0), fetched into DIR (run on a node with outside network):
#   t2t-chm13-v1.0.fa (+ .fai)      the genome the exon map-back and Soto's coordinates use
#   cat_v4.bed                      CAT v4 transcripts (UCSC hub CHM13.combined.v4.bb as BED, gene id in column 19)
#   sd98_v1.bed                     Soto's SD98 regions: the hub's SEDEF SDs at fracMatch >= 0.98, autosomes, merged
#   wssd/*_wssd.bb                  the 271 WSSD copy-number tracks (SGDP + chm13 + hg38), for `soto famcn`
#   bigBedToBed                     the UCSC tool `soto famcn` and this script read the bigBeds with
# Usage: bench/soto/fetch_inputs.sh DIR [--no-wssd]
set -euo pipefail
D=${1:?usage: fetch_inputs.sh DIR [--no-wssd]}
HUB=http://t2t.gi.ucsc.edu/chm13/hub/t2t-chm13-v1.0
mkdir -p "$D/wssd" && cd "$D"
get() { [ -s "$2" ] || { curl -fsSL --retry 3 -o "$2.tmp.$$" "$1" && mv "$2.tmp.$$" "$2"; }; }
get https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/bigBedToBed bigBedToBed && chmod +x bigBedToBed
get https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/chm13.draft_v1.0.fasta.gz v1.fa.gz
[ -s t2t-chm13-v1.0.fa.fai ] || { gzip -dc v1.fa.gz > t2t-chm13-v1.0.fa.tmp.$$ && mv t2t-chm13-v1.0.fa.tmp.$$ t2t-chm13-v1.0.fa \
  && samtools faidx t2t-chm13-v1.0.fa; }
get $HUB/CAT_V4/CHM13.combined.v4.bb cat_v4.bb
[ -s cat_v4.bed ] || { ./bigBedToBed cat_v4.bb cat_v4.bed.tmp.$$ && mv cat_v4.bed.tmp.$$ cat_v4.bed; }
get $HUB/sedefSegDups/chm13.draft_v1.0_plus38Y.SDs.bed.bb sd.bb
# column 24 = fracMatch; both sides of an SD are rows of this track; chrX / chrY / chrM never enter Soto's regions
[ -s sd98_v1.bed ] || { ./bigBedToBed sd.bb stdout | awk -F'\t' '$24 >= 0.98 && $1 !~ /^chr[XYM]$/' | cut -f1-3 \
  | sort -k1,1 -k2,2n | awk -F'\t' -v OFS='\t' '$1==c && $2<=e {if ($3>e) e=$3; next} {if (c!="") print c,s,e; c=$1; s=$2; e=$3} END {if (c!="") print c,s,e}' \
  > sd98_v1.bed.tmp.$$ && mv sd98_v1.bed.tmp.$$ sd98_v1.bed; }
echo "sd98_v1.bed: $(wc -l < sd98_v1.bed) regions, $(awk '{t+=$3-$2} END {print t}' sd98_v1.bed) bp (Soto: 817 regions, 97,797,568 bp)"
[ "${2:-}" = --no-wssd ] && exit 0
for f in $(curl -fsSL $HUB/wssd/ | grep -o 'href="[^"]*_wssd.bb"' | cut -d'"' -f2); do get "$HUB/wssd/$f" "wssd/$f"; done
echo "wssd: $(ls wssd/*_wssd.bb | wc -l) tracks (271 expected)"
