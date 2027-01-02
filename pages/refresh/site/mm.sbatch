#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 01:00:00
bash 3c_mm_score.sh a1 & bash 3c_mm_score.sh or & wait; bash 3d_mm_sets.sbatch; ls -la $PAGES_RUNS/mm/*/sets.json
