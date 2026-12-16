#!/bin/bash
# Align the candidates run_sedef.sh dropped (> SEDEF_MAX_SIDE, OUT/align.dropped_over_max.log) on a large-memory node and
# write a second table OUT_big/genome.sedef.bed; OUT itself is only read (its buckets are linked, not copied).
# Needs what run_sedef.sh needs (SEDEF_SRC, CPATH with boost). Orangutans 2026-12-16: 16 at a time on spr2tb (2 TB), 1.7-2.1 h;
# candidates of 14-17 Mb sides still fail inside SEDEF (vector::_M_default_append), not from memory.
# Usage (a large-memory node):  sbatch -p spr2tb -c 104 -t 24:00:00 tools/sedef/sedef_bigmem.sh GENOME.fa OUT 16
set -euo pipefail
FA=$(readlink -f "$1"); O=$(readlink -f "$2"); J=$3; X=${O}_big
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); [ -f "$HERE/sedef_sh.patch" ] || HERE=${RUSTLE_DIR:-$HOME/Rustle}/tools/sedef
PIN=e603a5c34f710fcc654624582032ce0879b1e14c; B=${TMPDIR:-/tmp}/sedef_big.$$; mkdir -p "$B"
cp -r "$SEDEF_SRC" "$B/sedef"; cd "$B/sedef" && git checkout -q "$PIN" && git checkout -q -- sedef.sh && patch -s -p1 < "$HERE/sedef_sh.patch"
make clean > /dev/null 2>&1 || true; make -j "$J" release CXX=g++ > "$B/make.log" 2>&1; export PATH=$B/sedef:$PATH
rm -rf "$X"; mkdir -p "$X/align" "$X/log/align"; ln -s "$O/seeds" "$X/seeds"; touch "$X/seeds.joblog.ok"
for f in "$O"/align/bucket_???? "$O"/align/bucket_????.aligned.bed; do ln -s "$f" "$X/align/"; done
# one dropped candidate per bucket, the largest first; bucket names 9000+ keep the 4-character glob of sedef.sh
python3 - "$O/align.dropped_over_max.log" "$X/align" <<'PY'
import sys
rows = [l.split('\t', 1)[1] for l in open(sys.argv[1]) if l.strip()]
side = lambda r: max(int(r.split('\t')[2]) - int(r.split('\t')[1]), int(r.split('\t')[5]) - int(r.split('\t')[4]))
for i, r in enumerate(sorted(rows, key=side, reverse=True)):
    open(f'{sys.argv[2]}/bucket_{9000 + i}', 'w').write(r)
print(f'{len(rows)} dropped candidates -> buckets 9000-{8999 + len(rows)}', file=sys.stderr)
PY
for j in "$X"/align/bucket_9???; do k=$(basename "$j"); echo "sedef align generate \"$FA\" $j 11 >$j.aligned.bed 2>$X/log/align/$k.log"; done > "$X/align_big.comm"
parallel --will-cite -j "$J" --joblog "$X/align_big.joblog" < "$X/align_big.comm" || true
ok=0; for j in "$X"/align/bucket_9???; do k=$(basename "$j"); if grep -q Finished "$X/log/align/$k.log"; then ok=$((ok+1)); else rm -f "$j.aligned.bed"; echo "$k failed: $(tail -1 "$X/log/align/$k.log")"; fi; done
echo "$ok of $(ls "$X"/align/bucket_9??? | wc -l) dropped candidates aligned"
touch "$X/align.joblog.ok"; cd "$B/sedef" && bash ./sedef.sh -o "$X" -j "$J" "$FA" > "$X/report.log" 2>&1
grep -v '^#' "$X/final.bed" > "$X/genome.sedef.bed"; echo "$(wc -l < "$O/genome.sedef.bed") -> $(wc -l < "$X/genome.sedef.bed") SD rows: $X/genome.sedef.bed"
