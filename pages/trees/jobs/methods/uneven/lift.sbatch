#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 06:00:00 -J tc_lift -p singlenode -o %x.%A_%a.out --array=0-7
set -uo pipefail; C=/anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/trees; . $C/config.sh; cd ~/trees_check/uneven
S=(HSA PTR PPA GGO PPY PAB SSY MFA); b=${S[$SLURM_ARRAY_TASK_ID]}; case $b in SSY) G=$SSY_FA;; MFA) G=$MFA_FA;; *) G=$(fa $b);; esac
mkdir -p lift/$b; lift $ASM/PPY/g.final.gtf "$(fa PPY)" "$G" lift/$b/x > lift/$b/log 2>&1; echo "$b $? $SECONDS s"
