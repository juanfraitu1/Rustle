#!/bin/bash
# Turn a built rustle .sif into a Docker image archive (no Docker needed to make it):
#   tools/container/docker_archive.sh IMAGES/rustle-X.sif OUT.tar.gz [TAG]
# On a machine with Docker:  docker load < OUT.tar.gz && docker run --rm -v $PWD:/w -w /w rustle:TAG all --bam ... --out ...
# (podman load works too). The image is the .sif's filesystem as one layer, with its environment written out as ENV.
# Check without Docker: apptainer build check.sif docker-archive://OUT.tar.gz   (build.sbatch does this)
set -euo pipefail
SIF=$(readlink -f "${1:?usage: docker_archive.sh IMAGE.sif OUT.tar.gz [TAG]}"); OUT=$(readlink -m "${2:?OUT.tar.gz}")
TAG=${3:-rustle:$(apptainer exec "$SIF" head -1 /opt/rustle/VERSION | cut -d' ' -f2)}
W=$(mktemp -d "${APPTAINER_TMPDIR:-${TMPDIR:-/tmp}}/dockerarc.XXXX"); trap 'chmod -R u+w "$W" 2> /dev/null; rm -rf "$W"' EXIT
apptainer build --sandbox "$W/root" "$SIF" > /dev/null
# the environment %environment produces, minus what belongs to the host or to Apptainer
apptainer exec --cleanenv --no-home "$SIF" env -0 | tr '\0' '\n' | grep -E '^[A-Za-z_][A-Za-z0-9_]*=' |
  grep -v -E '^(HOME|PWD|OLDPWD|SHLVL|_|USER|LOGNAME|HOSTNAME|TERM|SHELL|PS1|PROMPT_COMMAND|APPTAINER[A-Z_]*|SINGULARITY[A-Z_]*|LD_LIBRARY_PATH)=' > "$W/env.txt"
chmod -R u+rwX "$W/root"   # /etc/shadow etc. are 000 and unreadable to a non-root tar; root in Docker ignores modes
mkdir -p "$W/arc/layer"
tar -C "$W/root" --numeric-owner --owner=0 --group=0 --exclude=./proc/* --exclude=./sys/* --exclude=./dev/* -cf "$W/arc/layer/layer.tar" .
python3 - "$W" "$TAG" <<'PY'
import hashlib, json, os, sys
w, tag = sys.argv[1], sys.argv[2]
h = hashlib.sha256()
with open(f'{w}/arc/layer/layer.tar', 'rb') as f:
    for b in iter(lambda: f.read(1 << 24), b''): h.update(b)
env = [l.rstrip('\n') for l in open(f'{w}/env.txt') if l.strip()]
cfg = {'architecture': 'amd64', 'os': 'linux',
       'config': {'Env': env + ['HOME=/tmp'], 'Entrypoint': ['/opt/rustle/tools/rustle_pipeline.sh'], 'WorkingDir': '/'},
       'rootfs': {'type': 'layers', 'diff_ids': ['sha256:' + h.hexdigest()]}}
c = json.dumps(cfg).encode(); cid = hashlib.sha256(c).hexdigest()
open(f'{w}/arc/{cid}.json', 'wb').write(c)
# the full `docker save` layout: manifest.json (docker / podman load) AND the legacy per-layer VERSION + json + repositories
lid = hashlib.sha256((cid + h.hexdigest()).encode()).hexdigest()
os.rename(f'{w}/arc/layer', f'{w}/arc/{lid}')
open(f'{w}/arc/{lid}/VERSION', 'w').write('1.0')
json.dump({'id': lid, 'created': '1970-01-01T00:00:00Z', 'os': 'linux', 'architecture': 'amd64', 'config': cfg['config']}, open(f'{w}/arc/{lid}/json', 'w'))
json.dump([{'Config': f'{cid}.json', 'RepoTags': [tag], 'Layers': [f'{lid}/layer.tar']}], open(f'{w}/arc/manifest.json', 'w'))
repo, t = tag.rsplit(':', 1)
json.dump({repo: {t: lid}}, open(f'{w}/arc/repositories', 'w'))
assert any(e.startswith('PATH=') and '/opt/envs/full/env/bin' in e for e in env), 'no container PATH captured'
PY
tar -C "$W/arc" -cf - . | gzip -1 > "$OUT.part"; mv "$OUT.part" "$OUT"
echo "docker archive $OUT ($(du -h "$OUT" | cut -f1)), tag $TAG"
