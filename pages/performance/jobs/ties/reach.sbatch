#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 01:00:00 -o log/reach.%j.out
. /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rules_run/env
cd /anvme/workspace/v138da13-rustle/ties_and_rules_2026-12-31
for n in "$@"; do python3 reach.py $n reach/$n.json 72 > reach/$n.log 2>&1; echo "$n exit $? $SECONDS s"; done
