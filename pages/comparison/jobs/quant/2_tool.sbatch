#!/bin/bash
#SBATCH -p singlenode -N1 -t 12:00:00
# usage (from jobs/quant): sbatch 2_tool.sbatch SAMPLE rustle|iso|flP|flM   (P = primary alignments, switches off; M = multimapper switch on; the comparison page's commands)
set -uo pipefail
source ${SLURM_SUBMIT_DIR:-.}/../env.sh; Q=$PAGES_RUNS/quant; t=$1; D=$Q/run/$t; mkdir -p $D; cd $D; IQ=$ISOQUANT_TOML
export PATH=$FLAIR_PATH:$PAGES_PATH:$PATH PYTHONDONTWRITEBYTECODE=1
IFS=$'\t' read _ bam fa ref _ < <(row samples.tsv $t); case $t in wtc*) BAM=$bam; M=0;; *) BAM=$D/x.bam; M=1;; esac
run() { local n=$1 s=$SECONDS; shift; "$@" > $D/$n.log 2>&1; echo "$t $n exit $? $((SECONDS - s)) s"; }
R="bash $RUSTLE_REPO/tools/rustle_pipeline.sh assemble --bam $BAM --fasta $fa --bin $RUSTLE_BIN --threads 30"
case $2 in
  rustle) mkdir -p rP rM; run rP $R --seed-pool primary --out $D/rP/x & [ $M = 0 ] || run rM $R --seed-pool own --out $D/rM/x & run st stringtie -L -p 8 -o $D/st.gtf $BAM & wait;;
  iso) run iqP pixi run --manifest-path $IQ isoquant -d pacbio_ccs --bam $BAM --reference $fa -o $D/iqP -p x -t 36 & [ $M = 0 ] || run iqM pixi run --manifest-path $IQ isoquant -d pacbio_ccs --bam $BAM --reference $fa -o $D/iqM -p x -t 36 --use_secondary & wait;;
  flP|flM) k=$2; X=(); [ $k = flP ] || X=(--allow_paralogs); mkdir -p $TMPDIR/$k; samtools fastq -@ 16 -F 0x900 -0 $TMPDIR/r.fastq $BAM 2> /dev/null
    run $k.bed $RUSTLE_BIN/rustle bam-to-bed12 $BAM $TMPDIR/$k.in.bed; run $k flair collapse -q $TMPDIR/$k.in.bed -g $fa -r $TMPDIR/r.fastq -o $D/$k -t 72 --trust_ends "${X[@]}" --temp_dir $TMPDIR/$k
    printf 's1\tc\tb\t%s\n' $TMPDIR/r.fastq > $TMPDIR/man.tsv; run $k.quant flair quantify -r $TMPDIR/man.tsv -i $D/$k.isoforms.fa -o $D/$k.quant -t 72 --tpm --sample_id_only --temp_dir $TMPDIR/$k; ls -la $D/$k.quant*;;
esac; echo "end $SECONDS s"
