#!/bin/bash
#SBATCH -J sddiag -c 32 --mem=48G -t 02:00:00 -o run.%j.out
set -euo pipefail
cd /scratch/jxi21/fritz_2026-12-15/ws/r_sddiag_2026-12-16
source ../../env.sh
export TMPDIR=${TMPDIR:-/tmp}
python3 sddiag.py --selftest
python3 sddiag.py run ${1:-pairs.tsv} ${2:-600}
