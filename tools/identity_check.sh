#!/bin/bash
# identity_check.sh: did a code change alter a product? The bundled example (four libraries: map, pooled assembly, families,
# counts, usage) run with this checkout's build and compared file by file with a saved run.
#   tools/identity_check.sh golden [DIR]   run, keep the products in DIR/golden
#   tools/identity_check.sh check  [DIR]   run, compare with DIR/golden; exit 1 and the names when a file differs
# DIR defaults to $IDENTITY_GOLDEN, else run/identity. Programs: RUSTLE_BIN, else target/release (build first). 2 to 3 minutes.
set -euo pipefail
MODE=${1:?golden|check}; D=${2:-${IDENTITY_GOLDEN:-run/identity}}
case $MODE in golden) ;; check) [ -d "$D/golden" ] || { echo "[identity] no $D/golden: run '$0 golden' on the old build first" >&2; exit 2; };; *) echo "golden or check, not '$MODE'" >&2; exit 2;; esac
REPO=$(cd "$(dirname "$0")/.." && pwd); mkdir -p "$D"; D=$(cd "$D" && pwd)
# DIR/run, new and golden are deleted below: only in a folder that was empty or that this script made
[ -e "$D/.identity_check" ] || [ -z "$(ls -A "$D")" ] || { echo "[identity] $D holds other files: name a new or empty folder" >&2; exit 2; }
: > "$D/.identity_check"
rm -rf "$D/run" "$D/new"   # both runs use the path DIR/run, so a path written into a product is the same in both
bash "$REPO/test_data/usage_example/run.sh" "$D/run" "${THREADS:-8}" > "$D/$MODE.log" 2>&1 || { tail -5 "$D/$MODE.log"; echo "[identity] THE RUN FAILED ($D/$MODE.log)"; exit 1; }
if [ "$MODE" = golden ]; then rm -rf "$D/golden"; mv "$D/run" "$D/golden"; echo "[identity] saved $D/golden"; exit 0; fi
mv "$D/run" "$D/new"
# not products: logs, times, locks, and the indexes / sidecars that record a file time
products() { (cd "$1" && find . -type f ! -name '*.log' ! -name '*.time*' ! -name '*.stages.tsv' ! -name '*.lock' ! -name '*.key' ! -name '*.env' ! -name '*.pid' ! -name '*.asbin' ! -name '*.bam' ! -name '*.bai' ! -name '*.mmi' | LC_ALL=C sort); }
body() { case $1 in *.gz) zcat "$1";; *) cat "$1";; esac | grep -av '^#tie_table\|^#as_table' || true; }
bad=0; n=0
diff <(products "$D/golden") <(products "$D/new") || { echo "[identity] the lists of products differ (above)"; bad=1; }
while read -r f; do
  [ -f "$D/new/$f" ] || continue
  n=$((n + 1)); cmp -s <(body "$D/golden/$f") <(body "$D/new/$f") || { echo "[identity] DIFFERENT $f"; bad=1; }
done < <(products "$D/golden")
[ "$bad" = 0 ] && [ "$n" -gt 0 ] || { echo "[identity] NOT identical ($n files compared; golden/ and new/ kept in $D)"; exit 1; }
rm -rf "$D/new"; echo "[identity] IDENTICAL: $n files"
