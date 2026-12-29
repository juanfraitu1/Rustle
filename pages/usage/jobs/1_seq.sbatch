#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 04:00:00 -o /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/log/%x.%j.out
# sbatch -J seq 1_seq.sbatch : ont and lb, reads whose primary alignment lies on chrIS, chr20, chr21, chr22 (all their alignments there)
set -euo pipefail; . /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/jobs/env.sh; Q=$W/r2345_usage_sequins; C="chr20 chr21 chr22 chrIS"
one() { local s=$1 l=$2 n=$3 D=$N/sets/$1/lib t=$TMPDIR/$1.$3
  samtools view -@ 4 -F 0x900 $Q/$s/$l.bam $C | cut -f1 | sort -u > $t.names; samtools view -@ 4 -b -N $t.names -o $D/$n.bam $Q/$s/$l.bam $C; samtools index $D/$n.bam
  samtools fastq -@ 4 -F 0x900 -0 $D/$n.fastq $D/$n.bam 2> /dev/null; awk -v n=$n '{print $1"\t"n}' $t.names > $t.g; echo "$s $n $(wc -l < $t.names)"; }
for s in ont lb; do D=$N/sets/$s; mkdir -p $D/lib
  if [ $s = ont ]; then M="H1975_1:A1 H1975_2:A2 H1975_3:A3 HCC827_1:B1 HCC827_2:B2 HCC827_3:B3"; else M="H1975:A1 H211:A2 H2228:A3 H526:A4 HCC827:A5 H146:B1 H69:B2 SHP77:B3"; fi
  for m in $M; do one $s ${m%:*} ${m#*:} & done; wait
  L=$(for m in $M; do echo -n "${m#*:} "; done); echo $L > $D/libs; cat $(for l in $L; do echo $TMPDIR/$s.$l.g; done) > $D/groups.tsv
  [ $(cut -f1 $D/groups.tsv | sort -u | wc -l) = $(wc -l < $D/groups.tsv) ] || { echo "$s: a read name in two libraries"; exit 1; }
  $DR pool --bam $(for l in $L; do echo -n "$D/lib/$l.bam,"; done | sed 's/,$//') --samples $(echo $L | tr " " ,) --out $D/p > $D/pool.log 2>&1 || { echo "pool $s FAILED"; exit 1; }; done; echo "done $SECONDS s"
