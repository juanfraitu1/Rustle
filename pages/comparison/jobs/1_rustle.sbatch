#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 12:00:00
# usage: sbatch -J STEM -o runs/STEM.%j.out run.sbatch : Rustle at the defaults of 2026-12-09 (the page of 17 Dec; this copy runs the driver of $RUSTLE_REPO at ITS defaults), nothing else set:
#   pri = primary alignments only, with the guide (x.gtf, x.final.gtf, x.guided.gtf): the recipe of artifact_refresh_2026-12-01
#   def = today's default seeding, --seed-pool own (every primary + alignments within 10 ms of the tie; one-read models on in both arms since round 4)
set -uo pipefail
source ${SLURM_SUBMIT_DIR:-.}/env.sh; A=$PAGES_RUNS
grep -q "^step_on()" $RUSTLE_REPO/tools/rustle_pipeline.sh || { echo "this recipe names the steps as words (register row 2701): $RUSTLE_REPO is an older Rustle that would ignore them; use the recipe of that commit"; exit 2; }
export PATH=$PAGES_PATH:$PATH RUSTLE_OFF=ptc,oneread-tier
set +u; [ -z "$RUSTLE_ENV" ] || source $RUSTLE_ENV; set -u
n=$SLURM_JOB_NAME; IFS=$'\t' read _ t b f r g < <(row samples.tsv $n); D=$A/runs/$n; mkdir -p $D/pri $D/def
P="bash $RUSTLE_REPO/tools/rustle_pipeline.sh assemble --threads 36 --bin $RUSTLE_BIN --bam $b --fasta $f"
[ -s $D/pri/x.guided.gtf ] || ($P --seed-pool primary --guide $g.guide.gtf --out $D/pri/x > $D/pri.log 2>&1; echo "pri exit $? $SECONDS s") &
($P --seed-pool own --as-table $b.as_table.tsv --out $D/def/x > $D/def.log 2>&1; echo "def exit $? $SECONDS s") &
wait; grep -h "seeding pool" $D/def.log; grep -h "retained-intron drops kept" $D/pri.log $D/def.log | cut -c1-200; grep -c 'rescued "frac"' $D/pri/x.final.gtf $D/def/x.final.gtf; grep -c WARNING $D/pri.log $D/def.log
ls -la $D/pri/x.gtf $D/pri/x.final.gtf $D/pri/x.guided.gtf $D/def/x.gtf $D/def/x.final.gtf && touch $D/done; echo "end $SECONDS s"
