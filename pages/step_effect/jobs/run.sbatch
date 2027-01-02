#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 05:00:00 -o /anvme/workspace/v138da13-rustle/step_effect_2027-01-02/log/%x.%j.out
# run.sbatch SAMPLE ARM : ARM = all (every stage), to (all --to assemble: the same call stopped before the families) or ties (assemble --seed-pool own: primaries + exact ties, no family stage), both at the defaults of HEAD
W=/anvme/workspace/v138da13-rustle; O=$W/step_effect_2027-01-02; R=$W/pages_runs_2026-12-29c; n=$1 a=$2
. $W/r1662_edgemiss/env.sh; export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH
for v in $(env | grep -o '^RUSTLE_[A-Z0-9_]*'); do unset $v; done; export PAGES_RUNS=$R/comparison PAGES_DATA=$W
IFS=$'\t' read -r _ _ b f _ < <(awk -F'\t' -v n=$n '$1==n' $O/code/pages/comparison/jobs/samples.tsv | envsubst '$PAGES_DATA $PAGES_RUNS $HOME')
d=$O/runs/$n/$a; rm -rf $d; mkdir -p $d; s=(assemble --seed-pool own); [ $a = all ] && s=(all); [ $a = to ] && s=(all --to assemble --no-flag)
bash $O/code/tools/rustle_pipeline.sh "${s[@]}" --bam $b --fasta $f --out $d/x --bin $O/bin --threads 72 > $d.log 2>&1
echo "$n $a exit $? $SECONDS s, $(grep -cP '\ttranscript\t' $d/x.final.gtf) transcripts"; grep -E 'WARN|FAILED' $d.log | cut -c1-250; sha256sum $d/x.final.gtf; echo finished
