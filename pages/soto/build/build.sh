#!/bin/bash
# build.sh OUTDIR  ->  OUTDIR/index.html + OUTDIR/default22.js + soto_families_v2.csv, from ../tables and base.html only (python3, standard library)
set -euo pipefail
out=${1:?usage: build.sh OUTDIR}; here=$(cd "$(dirname "$0")" && pwd); tmp=$(mktemp); trap 'rm -f "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1
python3 "$here/patch.py" "$tmp"
python3 "$here/page.py" "$tmp" "$out"
cp "$here/../tables/soto_families_v2.csv" "$out/"   # fetched by the first tab
