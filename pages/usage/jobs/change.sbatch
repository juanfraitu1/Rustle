#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 00:15:00 -o /anvme/workspace/v138da13-rustle/pages_runs/usage/log/%x.%j.out
cd /anvme/workspace/v138da13-rustle/pages_runs/usage/jobs; . ./env.sh; python3 change.py || echo "change FAILED"; echo "done $SECONDS"
