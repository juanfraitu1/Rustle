#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 02:00:00 -J rest_members -o /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rest/log/%x.%j.out
# members.sbatch SAMPLE... : the candidate members of RUSTLE_FAMILY_MEMBERS=1 for the main assemblies of the Assembly tab (as r2663 lib.sh, default arm)
W=/anvme/workspace/v138da13-rustle; R=/anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c; D=$R/rest; C=$R/comparison; . $W/r1662_edgemiss/env.sh; export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1; for v in $(env | grep -o '^RUSTLE_[A-Z0-9_]*'); do unset $v; done; export PAGES_RUNS=$C PAGES_DATA=$W; cd $D
one() { local n=$1 b fa; IFS=$'\t' read -r _ _ b fa _ < <(awk -F'\t' -v n=$n '$1==n' $R/code/pages/comparison/jobs/samples.tsv | envsubst '$PAGES_DATA $PAGES_RUNS $HOME'); $R/bin/rustle family-members $C/runs/$n/def/x.final.gtf $C/runs/$n/def/x.ranked.gtf $b $fa members/$n.gtf 36 > members/$n.log 2>&1; echo "$n exit $? added $(grep -cP '\ttranscript\t' members/$n.gtf) $SECONDS s"; }
while [ $# -gt 0 ]; do one $1 & [ -z "${2:-}" ] || one $2 & wait; shift; shift || true; done; echo finished
