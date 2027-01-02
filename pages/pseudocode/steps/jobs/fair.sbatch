#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 12:00:00 -o %x.%j.out
set -u; : "${PAGE_RUN:?run root} ${PAGE_CODE:?Rustle checkout} ${PAGE_BIN:?folder of the release binaries} ${DATA:?data root} ${REFSEQ:?folder of the RefSeq truth GTFs}"; S=$PAGE_RUN; O=$S/steps; mkdir -p $S/bam
# environment (see ../../rules/jobs/env.example.sh); PATH must hold the pipeline's tools
export PYTHONDONTWRITEBYTECODE=1
grep -q "^step_on()" $PAGE_CODE/tools/rustle_pipeline.sh || { echo "this recipe names the steps as words (register row 2701): $PAGE_CODE is an older Rustle that would ignore them; use the recipe of that commit"; exit 2; }
D="bash $PAGE_CODE/tools/rustle_pipeline.sh"; FA=$DATA/home_moved/data/chm13/chm13v2.0.fa; J=$SLURM_SUBMIT_DIR   # SITE-SPECIFIC: CHM13 v2.0
# Step 3, like for like: Rustle on primary alignments only and with the default pool of `all` (exact ties), against the other tools' stored runs; sbatch -J A119b|OR6737
export RUSTLE_OFF=ptc; n=$SLURM_JOB_NAME
# other tools' stored runs (SITE-SPECIFIC, not rebuilt here): StringTie -L default, FLAIR --allow_paralogs, IsoQuant --use_secondary
case $n in A119b) b=$DATA/reads/HSA/A119b.t2t_slim.bam; X=$DATA/r2336_tool_multimap_strategies/a1; REF=$REFSEQ/A119b.chm13v2.0_RefSeq.gtf.gz; ST=$DATA/assembler_plot_2026-11-10/gffcompare/A119b.stringtie.gtf;; OR6737) b=$DATA/reads/GGO/GGO_slim.bam; FA=$DATA/genomes/GGO/GGO.fa; X=$DATA/r2336_tool_multimap_strategies/or; REF=$REFSEQ/GGO.GCF_029281585.2_RefSeq.gtf.gz; ST=$DATA/assembler_plot_2026-11-10/gffcompare/GGO.stringtie.gtf;; *) exit 2;; esac
B=$S/bam/fair_$n.bam; ln -sf $(readlink -f $b) $B; ln -sf $(readlink -f $b.bai) $B.bai; F=$O/fair_$n; mkdir -p $F/pri $F/def
for p in pri:primary def:own; do $D assemble --threads 36 --bin $PAGE_BIN --bam $B --fasta $FA --seed-pool ${p#*:} --out $F/${p%:*}/x > $F/${p%:*}.log 2>&1 & done; wait; echo "assembled $SECONDS s"
$PAGE_BIN/rustle chain-eval table $REF Rustle_def=$F/def/x.final.gtf Rustle_pri=$F/pri/x.final.gtf StringTie=$ST FLAIR_par=$X/fl_par.isoforms.gtf IsoQuant_sec=$X/iq_sec/x/x.transcript_models.gtf | tee $F/score.txt; echo "done $SECONDS s"
