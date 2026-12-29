#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 10:00:00 -o /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/log/%x.%j.out
# H1 v endoderm, Illumina 2 x 100 of the biosamples of the long reads: STAR (two-pass per library) and rMATS-turbo 4.4.0, GENCODE v38
set -euo pipefail; . /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/jobs/env.sh; E=$W/isoquant_env/.pixi/envs/default/bin; cd $N/sr; mkdir -p star bam
[ -s star/SA ] || $E/STAR --runMode genomeGenerate --runThreadN 72 --genomeDir star --genomeFastaFiles $R/grch38.fa --sjdbGTFfile $R/v38.gtf --sjdbOverhang 99 --outFileNamePrefix star/ > star.log; echo "index $SECONDS s"
while read s a b; do [ -s bam/$s.bam.bai ] && continue
  $E/STAR --runThreadN 60 --genomeDir star --readFilesIn fq/$a.fastq.gz fq/$b.fastq.gz --readFilesCommand zcat --twopassMode Basic --outSAMtype BAM Unsorted --outSAMstrandField intronMotif --alignEndsType EndToEnd --outFilterMultimapNmax 20 --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 --outFileNamePrefix bam/$s. > /dev/null
  samtools sort -@ 24 -m 2G -T $TMPDIR/$s -o bam/$s.bam bam/$s.Aligned.out.bam; samtools index -@ 16 bam/$s.bam; rm bam/$s.Aligned.out.bam; grep 'Uniquely mapped reads %' bam/$s.Log.final.out; echo "$s $SECONDS s"; done < urls
echo $PWD/bam/{h1_1,h1_2,h1_3}.bam | tr ' ' , > b1; echo $PWD/bam/{de1,de2,de3}.bam | tr ' ' , > b2
$HOME/.pixi/bin/rmats --b1 b2 --b2 b1 --gtf $R/v38.gtf -t paired --readLength 100 --variable-read-length --nthread 72 --od rmats --tmp $TMPDIR/rm > rmats.log 2>&1; tail -3 rmats.log; ls -la rmats; echo "done $SECONDS s"
