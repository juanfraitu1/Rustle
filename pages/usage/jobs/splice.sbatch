#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 00:20:00 -o /anvme/workspace/v138da13-rustle/pages_runs/usage/log/%x.%j.out
R=/anvme/workspace/v138da13-rustle/pages_runs; cd $R/usage/jobs; . ./env.sh; R=/anvme/workspace/v138da13-rustle/pages_runs  # env.sh sets its own R
 bash 7_splice.sh $R/usage/splice || echo "7_splice FAILED"; python3 splice.py $R/usage/splice $R/usage/sets $R/usage2/real/h1de || echo "splice FAILED"; echo "done $SECONDS"
