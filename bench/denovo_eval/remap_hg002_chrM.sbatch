#!/bin/bash
#SBATCH -p singlenode -N 1 --cpus-per-task=72 --time=24:00:00 -J hg002chrM
#SBATCH -o /anvme/workspace/v138da13-rustle/hg002_chrM_2026-12-15/remap.%j.out
# HG002 Kinnex on hg002.pat.fa + CHM13 chrM: the default HG002 BAM since 2026-12-16 (user; NUMTs took 1.2 M mitochondrial
# reads without chrM, register 2444ae). Flags = job_hg002.sbatch. Made 2026-12-15/16 (job 4626947, 5.1 h); reads taken
# from the old stage/hg002.pat.bam (primaries + unmapped, -F 0x900). Genome made once:
#   samtools faidx ~/data/chm13/chm13v2.0.fa chrM > chrM.fa; cat ~/data/hg002/hg002.pat.fa chrM.fa > hg002.pat_chrM.fa; samtools faidx hg002.pat_chrM.fa
set -euo pipefail; W=/anvme/workspace/v138da13-rustle; O=$W/hg002_chrM_2026-12-15
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH
SRC=$W/stage/hg002.pat.bam; FA=$O/hg002.pat_chrM.fa; BAM=$O/hg002.pat_chrM.bam; mkdir -p $O/sort_tmp
samtools fastq -@ 8 -F 0x900 $SRC 2> $O/fastq.log | minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.1 --secondary=yes -t 72 $FA - 2> $O/mm2.log \
  | samtools sort -@ 16 -m 2G -T $O/sort_tmp/s -o $BAM.tmp.bam - && mv $BAM.tmp.bam $BAM && samtools index -@ 16 $BAM
samtools flagstat -@ 16 $BAM > $O/hg002.pat_chrM.flagstat; samtools flagstat -@ 16 $SRC > $O/hg002.pat.flagstat
echo "chrM records: $(samtools view -c -@ 8 $BAM chrM), chrM primaries: $(samtools view -c -@ 8 -F 0x904 $BAM chrM)"
echo "done $SECONDS s"
