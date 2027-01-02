#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 04:00:00
set -uo pipefail; b=$1; . "$TREES_CONFIG"; cd "$RUN"; O=side_$b; mkdir -p $O; s=$SECONDS
lift union.gtf "$(fa HSA)" "$(fa $b)" $O/x > $O/lift.log 2>&1 && [ -s $O/x.lift.tsv ] || { echo "lift $b failed"; exit 1; }
[ ! -e union_to_$b ] && mv $O union_to_$b && echo "lift $b in place after $((SECONDS - s)) s"
