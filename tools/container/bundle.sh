#!/bin/bash
# Freeze every input of the Rustle container into one local folder (the ONLY step that needs the internet).
# After this, tools/container/build.sh builds the images with no network at all; keep BUNDLE safe (copy it with the images)
# and the container can be rebuilt even if conda-forge, bioconda, crates.io, GitHub or Docker Hub disappear.
#
#   tools/container/bundle.sh BUNDLE_DIR [what...]      what = base envs cargo git (default: all four)
#
#   base   BUNDLE/base.sif              AlmaLinux 9 + system commands (base.def)
#   envs   BUNDLE/env-{full,bench,graph}.sh   self-extracting pixi-pack archives of the LOCKED envs (pixi.lock), every
#                                        conda package inside; rerun when pixi.lock changes (build.sh checks the hash)
#   cargo  BUNDLE/cargo-vendor/         every crate of Cargo.lock (cargo vendor); rerun when Cargo.lock changes
#   git    BUNDLE/git/*.git             mirrors of minimap2 (minimap2-gate) and SEDEF at their pinned commits
set -euo pipefail
B=$(readlink -m "${1:?usage: bundle.sh BUNDLE_DIR [base envs cargo git]}"); shift
R=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
what=${*:-base envs cargo git}
mkdir -p "$B"
has() { [[ " $what " == *" $1 "* ]]; }
ENVS=(full bench graph)
PIXI_PACK=0.7.12

if has base; then
  apptainer build --force "$B/base.sif.tmp" "$R/tools/container/base.def"
  mv "$B/base.sif.tmp" "$B/base.sif"
fi
if has envs; then
  mkdir -p "$B/.partial"
  for e in ${ENV_LIST:-${ENVS[@]}}; do
    pixi exec --spec "pixi-pack==$PIXI_PACK" pixi-pack --environment "$e" --platform linux-64 --create-executable --use-cache "${PIXI_PACK_CACHE:-$B/../pixi-pack-cache}" \
      --output-file "$B/.partial/env-$e.sh" "$R/pixi.toml"   # pixi-pack sets the extension itself
    mv "$B/.partial/env-$e.sh" "$B/env-$e.sh"
  done
  sha256sum "$R/pixi.lock" | cut -d' ' -f1 > "$B/pixi.lock.sha256"
fi
if has cargo; then
  rm -rf "$B/cargo-vendor.tmp"
  pixi run --manifest-path "$R/pixi.toml" -e full cargo vendor --locked --versioned-dirs --manifest-path "$R/Cargo.toml" \
    "$B/cargo-vendor.tmp" > /dev/null
  rm -rf "$B/cargo-vendor"; mv "$B/cargo-vendor.tmp" "$B/cargo-vendor"
  sha256sum "$R/Cargo.lock" | cut -d' ' -f1 > "$B/Cargo.lock.sha256"
fi
if has git; then
  mkdir -p "$B/git"
  for u in https://github.com/lh3/minimap2 https://github.com/vpc-ccg/sedef; do
    d=$B/git/$(basename "$u").git
    if [ -d "$d" ]; then git -C "$d" fetch -q --all; else git clone -q --mirror "$u" "$d"; fi
  done
fi
( cd "$B" && find . -type f ! -name MANIFEST.sha256 ! -path './cargo-vendor/*' ! -path './git/*' -print0 | sort -z | xargs -0 sha256sum ) > "$B/MANIFEST.sha256"
du -sh "$B"/* | sed 's/^/  /'
echo "bundle ready: $B"
