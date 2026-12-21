#!/bin/bash
# Build the Rustle container from the frozen bundle, with NO network (runs on a compute node; docs/WALKTHROUGH.md, last chapter).
#
#   tools/container/build.sh BUNDLE_DIR OUT_DIR [deps|app|all]        default: all (deps only if missing or stale)
#
#   OUT/rustle-deps.sif        tools + toolchains (rebuilt when pixi.lock or the minimap2-gate patch changes)
#   OUT/rustle-<stamp>.sif     the repository as it is NOW (tracked + new unignored files, uncommitted edits included)
#                              compiled offline; OUT/rustle.sif points at the newest one
# Env: JOBS (default nproc), APPTAINER_TMPDIR (default node-local /tmp).
set -euo pipefail
B=$(readlink -f "${1:?usage: build.sh BUNDLE_DIR OUT_DIR [deps|app|all]}")
O=$(readlink -m "${2:?OUT_DIR}"); what=${3:-all}
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd); C=$R/tools/container
JOBS=${JOBS:-$(nproc)}
export APPTAINER_TMPDIR=${APPTAINER_TMPDIR:-${TMPDIR:-/tmp}} APPTAINER_CACHEDIR=${APPTAINER_CACHEDIR:-$O/.apptainer-cache}
mkdir -p "$O" "$APPTAINER_CACHEDIR"
for f in base.sif env-full.sh env-bench.sh env-graph.sh cargo-vendor git/minimap2.git pixi.lock.sha256 Cargo.lock.sha256; do
  [ -e "$B/$f" ] || { echo "build.sh: bundle has no $f: run tools/container/bundle.sh $B (needs the internet once)" >&2; exit 2; }
done
lock=$(sha256sum < "$R/pixi.lock" | cut -d' ' -f1)
[ "$lock" = "$(cat "$B/pixi.lock.sha256")" ] || { echo "build.sh: pixi.lock changed since the bundle: run bundle.sh $B envs" >&2; exit 2; }
[ "$(sha256sum < "$R/Cargo.lock" | cut -d' ' -f1)" = "$(cat "$B/Cargo.lock.sha256")" ] ||
  { echo "build.sh: Cargo.lock changed since the bundle: run bundle.sh $B cargo" >&2; exit 2; }
key=$(cat "$B/pixi.lock.sha256" "$C/deps.def" "$R/tools/minimap2_gate/"* | sha256sum | cut -d' ' -f1)

if [ "$what" = deps ] || { [ "$what" = all ] && [ "$(cat "$O/rustle-deps.key" 2> /dev/null)" != "$key" ]; }; then
  apptainer build --force --build-arg BUNDLE="$B" --build-arg REPO="$R" --build-arg JOBS="$JOBS" "$O/rustle-deps.sif.tmp" "$C/deps.def"
  mv "$O/rustle-deps.sif.tmp" "$O/rustle-deps.sif"; echo "$key" > "$O/rustle-deps.key"
fi
[ "$what" = deps ] && exit 0

# the snapshot: what git would see (tracked + untracked-but-not-ignored), as it is on disk now
W=$(mktemp -d "$APPTAINER_TMPDIR/rustle-src.XXXX"); trap 'rm -rf "$W"' EXIT
if git -C "$R" rev-parse --git-dir > /dev/null 2>&1; then
  stamp=$(date +%Y%m%d-%H%M)-$(git -C "$R" rev-parse --short HEAD)
  dirty=$(git -C "$R" status --porcelain | wc -l)
  [ "$dirty" = 0 ] || stamp=$stamp-dirty
  git -C "$R" ls-files -co --exclude-standard -z | tar -C "$R" --null -T - -cf "$W/src.tar"
  commit=$(git -C "$R" rev-parse HEAD)
  git -C "$R" status --porcelain > "$W/UNCOMMITTED"; git -C "$R" diff > "$W/UNCOMMITTED.diff"
else   # no git (e.g. the source taken back out of an image after the original checkout is gone): the whole folder
  stamp=$(date +%Y%m%d-%H%M)-nogit; dirty=unknown; commit="none (built from a folder without git; earlier VERSION: $(head -2 "$R/VERSION" 2> /dev/null | tr '\n' ' '))"
  tar -C "$R" --exclude=./target --exclude=./target-container --exclude=./VERSION --exclude=./UNCOMMITTED --exclude=./UNCOMMITTED.diff --exclude=./BUILD.log -cf "$W/src.tar" .
  : > "$W/UNCOMMITTED"; : > "$W/UNCOMMITTED.diff"
fi
{ echo "rustle $stamp"; echo "commit $commit"; echo "uncommitted paths $dirty"; echo "built $(date -Is) on $(hostname)"
  echo "pixi.lock $lock"; } > "$W/VERSION"
tar -C "$W" -rf "$W/src.tar" VERSION UNCOMMITTED UNCOMMITTED.diff
apptainer build --force --build-arg DEPS="$O/rustle-deps.sif" --build-arg SRC="$W/src.tar" --build-arg BUNDLE="$B" \
  --build-arg REPO="$R" --build-arg JOBS="$JOBS" "$O/rustle-$stamp.sif.tmp" "$C/app.def"
mv "$O/rustle-$stamp.sif.tmp" "$O/rustle-$stamp.sif"; ln -sfn "rustle-$stamp.sif" "$O/rustle.sif"
apptainer test "$O/rustle.sif"
echo "built $O/rustle-$stamp.sif ($(du -h "$O/rustle-$stamp.sif" | cut -f1)); $O/rustle.sif -> it"
