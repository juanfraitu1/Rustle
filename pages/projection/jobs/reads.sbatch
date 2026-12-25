#!/bin/bash -l
#SBATCH -J p_reads -N1 -p singlenode -t 3:00:00 -o %x.%j.log
unset SLURM_EXPORT_ENV; set -euo pipefail; t=$1; W=${WORK_ROOT:?}; cd ${PROJECTION_DIR:?}; mkdir -p runs/reads/$t
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH
R=$HOME/rustle_target/release/rustle; A=$W/pages_runs_2026-12-23b/trees/asm; H=$W/home_moved/data/chm13/chm13v2.0.fa; O=runs/reads/$t/x
$R xlift lift $A/HSA/g.final.gtf $H $W/genomes/$t/$t.fa $O --threads 72
$R xlift compare $O $A/$t/g.final.gtf --bam $W/reads/$t/${t}_slim.bam --boundary $A/HSA/g.final.gtf,$H,$W/genomes/$t/$t.fa --threads 72
head -3 $O.xcmp.junctions.tsv; cat $O.xcmp.summary.tsv; echo READS_DONE $t
