#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 01:00:00 -J ov_tied
# tied.sbatch RUN_DIR: every library of $TIES_RUN/sets.txt, four at a time -> RUN_DIR/out/SET.json
W=/anvme/workspace/v138da13-rustle; . $W/pages_runs_2026-12-29c/rules_run/env
export TIES_RUN=$W/ties_and_rules_2026-12-31 SETS_TSV=$W/pages_runs_2026-12-29c/ilog/sets.tsv; J=$HOME/Rustle/pages/overview/jobs
cut -d'|' -f1 $TIES_RUN/sets.txt | xargs -P 6 -I{} sh -c "python3 $J/tied.py {} $1/out/{}.json 12 > $1/out/{}.log 2>&1 || echo FAIL {}"
