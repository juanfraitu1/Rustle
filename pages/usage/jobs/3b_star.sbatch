#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 02:00:00 -o /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/log/%x.%j.out
# one library of 3_short.sbatch, same command, on its own node
set -euo pipefail; . /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/jobs/env.sh; E=$W/isoquant_env/.pixi/envs/default/bin; cd $N/sr; read s a b < <(grep "^$1 " urls)
$E/STAR --runThreadN 60 --genomeDir star --readFilesIn fq/$a.fastq.gz fq/$b.fastq.gz --readFilesCommand zcat --twopassMode Basic --outSAMtype BAM Unsorted --outSAMstrandField intronMotif --alignEndsType EndToEnd --outFilterMultimapNmax 20 --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 --outFileNamePrefix bam/$s. > /dev/null
samtools sort -@ 24 -m 2G -T $TMPDIR/$s -o bam/$s.bam bam/$s.Aligned.out.bam; samtools index -@ 16 bam/$s.bam; rm bam/$s.Aligned.out.bam; grep 'Uniquely mapped reads %' bam/$s.Log.final.out; echo "$s $SECONDS s"
