#!/bin/bash
#SBATCH -N1 -n1 -c 8 -t 01:00:00
# usage: sbatch 05_tables.sbatch   (after 02, 03, 04). Writes ../tables from $LRGASP_RUN and the consortium tables in $LRGASP_DATA.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; cd $H
$PYTHON collect.py                 # -> results_c1.json: every pipeline's published Challenge 1 / 3 tables + Rustle's SQANTI3 tables, one scoring
$PYTHON manual.py "Rustle=$LRGASP_RUN/c1/wtc/sq_u_cage/x_junctions.txt" "Rustle, guided=$LRGASP_RUN/c1/wtc/sq_g_cage/x_junctions.txt"   # -> manual504.json: the 50 loci annotated by hand
READING=B $PYTHON quant_score.py > /dev/null   # -> quant.B.json (TPM = reads / sum of reads); quant.A.json (TPM as first written, before the fix of 19 Dec 2026) is kept as it is
$PYTHON quant_score_pooled.py > /dev/null      # -> quant.pooled.json
${PYTHON_XLSX:-$PYTHON} build_quant.py             # -> quant_tables.json (with the paper's Supplementary Data 8-11)
