#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 24:00:00
# usage: sbatch -J TOOL_NAME 07_tools.sbatch NAME st|fl|iq [u|g]   (u | g: FLAIR, one mode only, for `pooled`; after 01_map, 03_quant and, for NAME = pooled, 04_pooled). Run ONCE: a Rustle default does not touch these.
#   NAME = wtc | es | hsim | msim | wtc1-3 mix1-3 h1_1-3 de1-3 | pooled   -> $LRGASP_RUN/tools/NAME
# StringTie, FLAIR and IsoQuant on the BAMs Rustle ran on, without (u) and with (g) the same annotation. Rustle uses secondary alignments, so
# FLAIR and IsoQuant run with their own multimapper switch (--allow_paralogs, --use_secondary); StringTie has none.
# 01_map cuts the poly(A) tails and orients the reads; IsoQuant is told so per read (--polya_trimmed list:, "+" = tail at the read's end).
# Not --polya_trimmed all: it adds the tail after the reads are assigned, and every known unspliced transcript is then dropped (IsoQuant 4.1.0).
# pooled = one set of models from the twelve human replicates, quantified in each replicate by the tool itself.
# Needs FLAIR_PATH (directories with flair 3), ISOQUANT (command that starts IsoQuant 4), STRINGTIE.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; n=$1; tool=$2; D=$LRGASP_RUN/tools/$n; mkdir -p $D; cd $D
REPS="wtc1 wtc2 wtc3 mix1 mix2 mix3 h1_1 h1_2 h1_3 de1 de2 de3"
case $n in
  wtc|hsim) BAM=$LRGASP_RUN/map/$n/x.bam; FA=$R/grch38.fa; GUIDE=$R/v38.gtf;;
  es|msim)  BAM=$LRGASP_RUN/map/$n/x.bam; FA=$R/grcm39.fa; GUIDE=$R/vM27.gtf;;
  pooled)   BAM=$LRGASP_RUN/run/pooled/x.pooled.bam; FA=$R/grch38.fa; GUIDE=$R/v38.gtf;;
  *)        BAM=$LRGASP_RUN/run/$n/x.bam; FA=$R/grch38.fa; GUIDE=$R/v38.gtf;;
esac
X=$D/tmp.$tool${3:-}; mkdir -p $X; trap 'rm -rf $X' EXIT          # reads as FASTQ do not fit a RAM-disk $TMPDIR; FLAIR deletes its --temp_dir after each call: X/t. A finished collapse is not repeated
run() { local k=$1 s=$SECONDS; shift; "$@" > $D/$k.log 2>&1; local e=$?; echo "$n $k exit $e $((SECONDS - s)) s"; return $e; }
fastq() { samtools fastq -@ 16 -F 0x900 -0 $2 $1 2> /dev/null; }
case $tool in
st) S=${STRINGTIE:-stringtie}
  run st_u $S -L -p 36 -o $D/st_u.gtf $BAM & run st_g $S -L -p 36 -G $GUIDE -o $D/st_g.gtf $BAM & wait;;
fl) PATH=$FLAIR_PATH:$PATH; cd $X; fastq $BAM $X/r.fastq; run fl.bed $RUSTLE_BIN/rustle bam-to-bed12 $BAM $X/r.bed || exit 1
  if [ $n = pooled ]; then for r in $REPS; do fastq $LRGASP_RUN/run/$r/x.bam $X/$r.fastq; printf '%s\tc\tb\t%s\n' ${r/_/-} $X/$r.fastq; done > $X/man.tsv   # FLAIR forbids _ in a sample id
  else printf 's1\tc\tb\t%s\n' $X/r.fastq > $X/man.tsv; fi
  for a in ${3:-u g}; do
    if [ $a = g ]; then run fl_c flair correct -q $X/r.bed -f $GUIDE -o $X/c -t $T; Q=$X/c_all_corrected.bed; F="-f $GUIDE"; else Q=$X/r.bed; F=; fi
    [ -s $D/fl_$a.isoforms.gtf ] || run fl_$a flair collapse -q $Q -g $FA -r $X/r.fastq $F -o $D/fl_$a -t $T --trust_ends --allow_paralogs --temp_dir $X/t
    run fl_$a.quant flair quantify -r $X/man.tsv -i $D/fl_$a.isoforms.fa -o $D/fl_$a.quant -t $T --sample_id_only --temp_dir $X/t
  done;;
iq) rm -rf $D/iq_u $D/iq_g
  # gene and transcript lines for the spike-ins, which the consortium's GTF gives as exons only (IsoQuant --complete_genedb needs them)
  $PYTHON - $GUIDE > $X/guide.gtf <<'P'
import re, sys
new = {}
for l in open(sys.argv[1]):
    f = l.rstrip('\n').split('\t')
    if len(f) > 8 and f[0].startswith(('SIRV', 'ERCC')) and f[2] == 'exon':
        g, t = (re.search(k + ' "([^"]+)"', f[8])[1] for k in ('gene_id', 'transcript_id')); new.setdefault((f[0], f[6], g), {}).setdefault(t, []).append(l)
    elif len(f) > 8 and f[0].startswith(('SIRV', 'ERCC')): continue
    else: sys.stdout.write(l)
span = lambda ls: (min(int(l.split('\t')[3]) for l in ls), max(int(l.split('\t')[4]) for l in ls))
for (c, s, g), T in new.items():
    a, b = span([l for ls in T.values() for l in ls]); print(c, 'spike', 'gene', a, b, '.', s, '.', f'gene_id "{g}";', sep='\t')
    for t, ls in T.items(): a, b = span(ls); print(c, 'spike', 'transcript', a, b, '.', s, '.', f'gene_id "{g}"; transcript_id "{t}";', sep='\t'); sys.stdout.writelines(ls)
P
  if [ $n = pooled ]; then B=$(for r in $REPS; do echo $LRGASP_RUN/run/$r/x.bam; done); L="--labels $REPS"; else B=$BAM; L=; fi
  for b in $B; do samtools view -@ 16 -F 0x900 $b | awk '{print $1"\t+"}'; done > $X/ids
  Q="$ISOQUANT -d pacbio_ccs --bam $(echo $B) $L --reference $FA -p x -t 36 --use_secondary --polya_trimmed list:$X/ids"   # the database on the node's RAM disk: hours on a network file system
  run iq_u $Q -o $D/iq_u & run iq_g $Q -o $D/iq_g --genedb $X/guide.gtf --complete_genedb --genedb_output $TMPDIR & wait;;
*) echo "unknown tool $tool"; exit 2;;
esac
for f in $D/${tool}_[ug].gtf $D/${tool}_[ug].isoforms.gtf $D/${tool}_[ug]/x/x.transcript_models.gtf; do [ -s $f ] && echo "$f $(awk -F'\t' '$3=="transcript"' $f | wc -l) models"; done; echo "end $SECONDS s"
