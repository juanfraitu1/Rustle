#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 20:00:00 -o /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/log/%x.%j.out
# sbatch -J TOOL_SET 2_tool.sbatch SET rustle|st|fl|iq [GENOME_SET]: one assembly of the pool, counts per library -> SET/TOOL.gtf, SET/TOOL.counts.tsv (transcript_id gene_id libraries)
# commands of pages/pseudocode/lrgasp/jobs/07_tools.sbatch, no annotation
set -uo pipefail; . /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/jobs/env.sh; s=$1; t=$2; D=$N/sets/$s; cd $D; FA=$(fa ${3:-$s}); L=$(cat libs); BAM=$(ls $D/x.bam $D/p.pooled.bam 2>/dev/null | head -1)
X=$D/tmp.$t; mkdir -p $X; trap 'rm -rf $X' EXIT; TYPE=pacbio_ccs; [ $s = ont ] && TYPE=nanopore
run() { local k=$1 b=$SECONDS; shift; "$@" > $D/$k.log 2>&1; local e=$?; echo "$s $k exit $e $((SECONDS - b)) s"; return $e; }
B=$(for l in $L; do echo -n "$D/lib/$l.bam,"; done); B=${B%,}
case $t in
rustle) mkdir -p r; run r.all $DR all --bam $BAM --fasta $FA --out $D/r/x --bin $RUSTLE_BIN --threads 72 || exit 1
  run r.counts $RUSTLE_BIN/rustle sample-counts --threads 72 --gtf r/x.final.gtf --bam $B --samples $(echo $L | tr ' ' ,) --share-ties --shared r/x.counts.shared.tsv --out rustle.counts.tsv; cp r/x.final.gtf rustle.gtf;;
st) run st $STRINGTIE -L -p 36 -o $D/st.gtf $BAM || exit 1; mkdir -p st_e
  python3 $J/st.py strand st.gtf $BAM st.in.gtf
  for l in $L; do $STRINGTIE -L -e -p 8 -G st.in.gtf -o st_e/$l.gtf lib/$l.bam 2>> st_e.log || echo "FAILED st_e $l" & [ $(jobs -r | wc -l) -ge 9 ] && wait -n; done; wait
  python3 $J/st.py counts st.in.gtf $D stringtie.counts.tsv $L; cp st.in.gtf stringtie.gtf;;
fl) PATH=$FLAIR_PATH:$PATH; if [ -s reads.fq ]; then ln -sf $D/reads.fq $X/r.fastq; else cat $(for l in $L; do echo lib/$l.fastq; done) > $X/r.fastq; fi
  run fl.bed $RUSTLE_BIN/rustle bam-to-bed12 $BAM $X/r.bed || exit 1
  run fl flair collapse -q $X/r.bed -g $FA -r $X/r.fastq -o $D/fl -t 72 --trust_ends --allow_paralogs --temp_dir $X/t || exit 1
  for l in $L; do printf '%s\tc\tb\t%s\n' $l $D/lib/$l.fastq; done > $X/man.tsv
  run fl.quant flair quantify -r $X/man.tsv -i $D/fl.isoforms.fa -o $D/fl.quant -t 72 --sample_id_only --temp_dir $X/t || exit 1
  python3 $J/st.py flair fl.isoforms.gtf fl.quant.counts.tsv flair.gtf flair.counts.tsv;;
iq) rm -rf iq; samtools view -@ 16 -F 0x900 $BAM | awk '{print $1"\t+"}' > $X/ids; g=$(awk 'NR==1{for(i=2;i<=NF;i++)printf "file:%s:0:%d ",F,i-1}' F=$D/groups.tsv groups.tsv)
  run iq $ISOQUANT -d $TYPE --bam $BAM --reference $FA -p x -t 72 --use_secondary --polya_trimmed list:$X/ids --read_group $g -o $D/iq || exit 1
  ls -la iq/x | head -60; python3 $J/st.py isoquant iq/x isoquant.gtf isoquant.counts.tsv $L;;
esac; ls -la $D/*.counts.tsv; echo "end $SECONDS s"
