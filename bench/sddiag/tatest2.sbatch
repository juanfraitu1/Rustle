#!/bin/bash
#SBATCH --account=open --partition=basic -J tatest2 -c 32 --mem=48G -t 02:00:00 -o tatest2.%j.out
set -euo pipefail
cd /scratch/jxi21/fritz_2026-12-15/ws/r_sddiag_2026-12-16; source ../../env.sh; export TMPDIR=${TMPDIR:-/tmp}
rm -f gate.ok
python3 tatest2.py --selftest && python3 tatest2.py gate && [ -e gate.ok ] && python3 tatest2.py run
