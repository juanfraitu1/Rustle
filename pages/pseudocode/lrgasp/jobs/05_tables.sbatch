#!/bin/bash
#SBATCH -N1 -n1 -c 8 -t 03:00:00
# usage: sbatch 05_tables.sbatch   (after 02, 03, 04, 06, 08). Writes ../tables from $LRGASP_RUN and the truth files in $LRGASP_DATA.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; cd $H
$PYTHON collect.py               # -> results_c1.json (and the check of the port on the consortium's submissions)
$PYTHON manual.py                # -> manual504.json: the 50 loci annotated by hand
$PYTHON quant_score.py > /dev/null          # -> quant.B.json: each replicate assembled
$PYTHON quant_score_pooled.py > /dev/null   # -> quant.pooled.json: one pooled assembly
$PYTHON spike_score.py           # -> quant.spikes.json
$PYTHON spike_error.py           # -> quant.spike_error.json: typical error per library, for the Quantification tab
$PYTHON - <<'P'                  # -> busco.json
import json, os, re, c1score as score
out = {n: [float(x) for x in re.search(r'C:([\d.]+)%\[S:[\d.]+%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%', open(f"{os.environ['LRGASP_RUN']}/busco/{a}.txt").read()).groups()] for a, n in score.ARMS if a.endswith('u')}
json.dump(out, open('../tables/busco.json', 'w'), indent=1); print(out)
P
