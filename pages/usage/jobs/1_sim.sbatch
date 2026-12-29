#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 10:00:00 -o /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/log/%x.%j.out
# sbatch -J sim_SET 1_sim.sbatch cells|testis [MOLECULES]
set -euo pipefail; . /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/jobs/env.sh; s=$1; D=$N/sets/${3:-$s}; mkdir -p $D; FA=$(fa $s); cp $HOME/Rustle/pages/comparison/jobs/quant/sim.py $J/sim.py
case $s in cells) B=$LRGASP_RUN/run/pooled/x.pooled.bam; G=$R/v38.gtf;; testis) B=$W/reads/HSA/A119b.t2t_slim.bam; G=$HOME/work/jfim/rustle_data/analysis/benchmark_collapse/A119b.chm13v2.0_RefSeq.gtf.gz;; esac
[ -s $D/truth.tsv ] || python3 $J/sim.py $B $FA $G ${2:-6000000} $D 24; echo "simulated $SECONDS s"
[ -s $D/x.bam.bai ] || { minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.8 -G 400k --secondary=yes -t 72 $FA $D/reads.fq 2> $D/mm.log | samtools sort -@ 16 -m 2G -T $TMPDIR/s -o $D/x.bam -; samtools index -@ 16 $D/x.bam; }; echo "mapped $SECONDS s"
python3 $J/deal.py $D 1229; echo "dealt $SECONDS s"
