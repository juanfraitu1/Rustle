#!/bin/bash
#SBATCH --account=open --partition=basic -N1 -n1 -c 32 --mem=120G -t 10:00:00 -J eichN
#SBATCH -o /scratch/jxi21/fritz_2026-12-15/ws/r_eichler_n10000_2026-12-17/logs/%x.%j.out
set -uo pipefail
source /scratch/jxi21/fritz_2026-12-15/env.sh
D=/scratch/jxi21/fritz_2026-12-15/ws/r_eichler_n10000_2026-12-17; cd $D
MM=/storage/home/jxi21/work/.pixi/envs/minimap2/bin/minimap2
AS=/storage/home/jxi21/rustle_target/dev-opt/as_table
REF=/storage/group/kdm16/default/jxi21/T2T_v2/data/reference_and_annotation/GGO_GCF_029281585.2/GGO.fasta
FQ=/storage/group/kdm16/default/jxi21/GCA_029281585.2_flnc.fastq.gz
USUAL=/scratch/jxi21/fritz_2026-12-15/ws/reads/GGO/GGO_KB3781_fib_mm.bam
$MM --version
RUSTLE_AS_TABLE_SIDECAR=0 $AS --bam $USUAL --out usual.molecules.tsv --ties usual.ties.tsv --threads 2 > logs/as_usual.log 2>&1 &
$MM -ax splice:hq -uf --eqx -Y -N 10000 -p 0.3 --secondary=yes -t 26 $REF $FQ 2> logs/mm.err \
  | samtools sort -@ 4 -m 2G -T $D/sorttmp -o new.bam - && samtools index -@ 4 new.bam || { echo "MAP FAILED"; exit 2; }
echo "mapped at $SECONDS s"
RUSTLE_AS_TABLE_SIDECAR=0 $AS --bam new.bam --out new.molecules.tsv --ties new.ties.tsv --threads 4 > logs/as_new.log 2>&1 || { echo "AS NEW FAILED"; exit 3; }
wait
[ -s usual.ties.tsv ] || { echo "AS USUAL FAILED"; exit 4; }
python3 compare.py usual new > result.txt && cat result.txt
echo "done at $SECONDS s"
