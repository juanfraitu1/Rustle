#!/bin/bash
# SEDEF (Numanagic et al. 2018) segmental duplications of a genome -> OUTDIR/genome.sedef.bed, the table the driver's stages read
# (families SD damping, sdcore, relatives, soto). Use this, not `utilities sd-scan` (vendored sedef-rs: recall about 0.40
# against SEDEF, register 1278-1280). Upstream vpc-ccg/sedef at the pinned commit + tools/sedef/sedef_sh.patch (2026-11-08:
# the seed command list is made in one python pass, the awk loop took ~3 h on 515 contigs; no /usr/bin/time, which compute
# nodes lack; log globs that scale). Align buckets that fail (OOM at 72-way) are retried JOBS/9 at a time with candidates
# whose side exceeds SEDEF_MAX_SIDE (default 5 Mb) dropped (SEDEF aborts on a 21.9 Mb satellite candidate, row 1580),
# drops listed in OUT/align.dropped_over_max.log. Resumes: finished steps keep their *.joblog.ok.
# Needs g++ / make, GNU parallel, samtools, python3, boost headers (CPATH; pixi env with libboost-headers) and SEDEF_SRC = a
# checkout of https://github.com/vpc-ccg/sedef.git (clone it on a login node: compute nodes have no outside network). Cost: human genome about 8-12 h on 72 cores, peak memory per align job ~3 GB.
# Usage (a whole node):  sbatch -p singlenode -c 72 -t 24:00:00 tools/sedef/run_sedef.sh GENOME.fa OUTDIR [JOBS]
# From sd-scan seeds (opt-in, row 2542c):  SEDEF_SEEDS=PREFIX.sd.bed sbatch ... tools/sedef/run_sedef.sh GENOME.fa OUTDIR [JOBS]
set -euo pipefail
FA=$(readlink -f "${1:?usage: run_sedef.sh GENOME.fa OUTDIR [JOBS]}"); O=$(readlink -m "${2:?OUTDIR}"); J=${3:-$(nproc)}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); [ -f "$HERE/sedef_sh.patch" ] || HERE=${RUSTLE_DIR:-$HOME/Rustle}/tools/sedef
PIN=e603a5c34f710fcc654624582032ce0879b1e14c
[ -s "$FA.fai" ] || samtools faidx "$FA"
# SEDEF_SEEDS=SD.bed (opt-in, row 2542c): another caller's SD rows (sd-scan's BED: A, B, strand of B in column 10) as SEDEF's
# seeds; SEDEF's search (most of its 8-12 h) is skipped, its align + stats run as usual. With sd-scan's rows this reproduces
# SEDEF's Soto families (CHM13 ARI 0.919 v 0.923; ape pair P / R 0.977-0.992) in ~16 min scan + ~1 h here.
if [ -n "${SEDEF_SEEDS:-}" ] && [ ! -f "$O/seeds.joblog.ok" ]; then
  mkdir -p "$O/seeds" "$O/log/seeds"
  awk -F'\t' -v cap="${SEDEF_MAX_SIDE:-5000000}" '$2 ~ /^[0-9]+$/ && $3-$2 <= cap && $6-$5 <= cap {print $1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6"\t\t\t+\t"$10"\t"($3-$2)"\t0\t\t;OK"}' \
    "$SEDEF_SEEDS" > "$O/seeds/seeds_from_bed.bed"
  [ -s "$O/seeds/seeds_from_bed.bed" ] || { echo "SEDEF_SEEDS=$SEDEF_SEEDS gave no seed rows" >&2; exit 2; }
  touch "$O/seeds.joblog.ok"   # sedef.sh skips its search when this exists
fi
B=${TMPDIR:-/tmp}/sedef_build.$$; mkdir -p "$B"
[ -d "${SEDEF_SRC:-}/.git" ] || { echo "set SEDEF_SRC to a clone of https://github.com/vpc-ccg/sedef.git" >&2; exit 2; }
cp -r "$SEDEF_SRC" "$B/sedef"
cd "$B/sedef" && git checkout -q "$PIN" && git checkout -q -- sedef.sh && patch -s -p1 < "$HERE/sedef_sh.patch"
make clean > /dev/null 2>&1 || true   # -march=native objects of another node
make -j "$J" release CXX=g++ > "$B/make.log" 2>&1 || { echo "sedef build failed: $B/make.log" >&2; exit 1; }
export PATH=$B/sedef:$PATH
run() { bash ./sedef.sh -o "$O" -j "$J" "$FA"; }   # sedef.sh calls scratch/ and sedef relative to its directory
if ! run; then
  [ -f "$O/align.comm" ] && [ ! -f "$O/align.joblog.ok" ] || { echo "sedef.sh failed outside the align step" >&2; exit 1; }
  python3 - "$O" > "$O/align.retry.comm" 2>> "$O/align.dropped_over_max.log" <<'PY'
import sys, os, re
o, cap = sys.argv[1], int(os.environ.get("SEDEF_MAX_SIDE", 5_000_000))
for l in open(f'{o}/align.comm'):
    b = re.search(r'(bucket_\d+) 11', l).group(1)
    lg = f'{o}/log/align/{b}.log'
    if os.path.exists(lg) and 'Finished' in open(lg, errors='replace').read():
        continue
    path = f'{o}/align/{b}'
    if not os.path.exists(path + '.orig'):
        os.rename(path, path + '.orig')
    keep, drop = [], []
    for row in open(path + '.orig'):
        f = row.split('\t')
        (drop if max(int(f[2]) - int(f[1]), int(f[5]) - int(f[4])) > cap else keep).append(row)
    open(path, 'w').writelines(keep)
    sys.stderr.writelines(f'{b}\t{r}' for r in drop)
    sys.stdout.write(l)
PY
  echo "retrying $(wc -l < "$O/align.retry.comm") align bucket(s), $(( J / 9 > 0 ? J / 9 : 1 )) at a time" >&2
  parallel --will-cite -j $(( J / 9 > 0 ? J / 9 : 1 )) --joblog "$O/align.retry.joblog" < "$O/align.retry.comm" || true
  ok=$(grep -rlh Finished "$O/log/align/" | wc -l)
  [ "$ok" -eq "$(wc -l < "$O/align.comm")" ] || { echo "align still incomplete: $ok of $(wc -l < "$O/align.comm") buckets" >&2; exit 1; }
  touch "$O/align.joblog.ok"
  run
fi
[ -s "$O/final.bed" ] || { echo "no $O/final.bed" >&2; exit 1; }
grep -v '^#' "$O/final.bed" > "$O/genome.sedef.bed.tmp.$$" && mv "$O/genome.sedef.bed.tmp.$$" "$O/genome.sedef.bed"
# not installed as FASTA.sedef.bed here: the driver reads that sidecar by default (SD damping in families, ...), so
# installing it changes every later run on this genome
echo "$(wc -l < "$O/genome.sedef.bed") SD rows -> $O/genome.sedef.bed (upstream SEDEF layout: fracMatch column 22, CIGAR 34; the readers in this repo detect it); to make it the genome's default:"
echo "  ln -s $O/genome.sedef.bed $FA.sedef.bed   (or pass RUSTLE_SEDEF_BED=$O/genome.sedef.bed per run)"
