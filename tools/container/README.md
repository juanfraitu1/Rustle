# Rustle in a container (Apptainer / Singularity)

One `.sif` file holds the pipeline and every tool it calls, so it runs on any x86-64 Linux with Apptainer or
SingularityCE, no install and no network. A frozen **bundle** holds every input of the image. With it the image can be
rebuilt even after the original download sites are gone.

## Run

```bash
apptainer run  rustle.sif all --bam x.bam --fasta genome.fa --out out/x --threads 16   # = tools/rustle_pipeline.sh all ...
apptainer exec rustle.sif rustle_pipeline.sh map --reads r.fq.gz --reads-type flnc --fasta genome.fa --out out/r
apptainer exec rustle.sif minimap2 --version                                             # any bundled tool
apptainer exec rustle.sif cat /opt/rustle/VERSION                                        # commit + uncommitted state built in
```

Your home directory and the current directory are mounted automatically. Mount other data with `--bind /data`.
`--cleanenv` keeps host variables such as PYTHONPATH and RUSTLE_* out of the container; to set a switch, use
`--env RUSTLE_X=1`.

Inside the image:
- `/opt/rustle` is the repository snapshot.
- `target/release` holds its binaries.
- `/opt/envs/{full,bench,graph}` are the pixi envs: tools, Rust and C toolchains, the opt-in bench and graph tools.
- `minimap2-gate` is built in.
- `/opt/bundle/git/sedef.git` is the SEDEF source (`SEDEF_SRC`).

The FLAIR, SQANTI3 and IsoCon comparator envs are not included.

## Docker / Podman

Docker can't run a `.sif` file. `docker_archive.sh` writes the same image as a Docker archive, and needs no Docker to
do it:

```bash
tools/container/docker_archive.sh IMAGES/rustle.sif rustle-docker.tar.gz          # on Fritz
docker load < rustle-docker.tar.gz                                                 # on the other machine (apptainer: gunzip first, then docker-archive://)
docker run --rm -v $PWD:/w -w /w rustle:<tag> all --bam x.bam --fasta g.fa --out out/x --threads 16
```

## Working on the code without rebuilding the image

```bash
apptainer exec --bind ~/Rustle rustle.sif rustle-dev ~/Rustle build                # offline cargo build -> ~/Rustle/target-container
apptainer exec --bind ~/Rustle,/data rustle.sif rustle-dev ~/Rustle all --bam ... # your live scripts + those binaries
```

## Rebuild the image after changing the code (no network needed)

```bash
sbatch -p singlenode -t 1:00:00 --wrap "tools/container/build.sh BUNDLE IMAGES app"   # a few minutes
```

`build.sh` packs the repository as it is on disk: tracked files plus new files that are not ignored, uncommitted
edits included. Each build is a new `IMAGES/rustle-<date>-<commit>[-dirty].sif`, and `IMAGES/rustle.sif` points at the newest.
`build.sh BUNDLE IMAGES all` also rebuilds `rustle-deps.sif` when `pixi.lock`, `deps.def` or the minimap2-gate patch changed.

## When dependencies change (the only step that needs the internet)

| changed | run (login node) | then |
|---|---|---|
| `pixi.lock` (a tool added or updated) | `tools/container/bundle.sh BUNDLE envs` | `build.sh BUNDLE IMAGES all` |
| `Cargo.lock` (a crate added) | `tools/container/bundle.sh BUNDLE cargo` | `build.sh BUNDLE IMAGES app` |
| first time, or the base OS layer | `tools/container/bundle.sh BUNDLE` | `build.sh BUNDLE IMAGES all` |

`build.sh` refuses to build if `pixi.lock` or `Cargo.lock` no longer matches the bundle, so a stale image can't be made
by accident.

## What to keep, so it still works if this cluster or the download sites go away

- **The image** (`rustle-*.sif`, about 2 GB) runs on its own. That is all a user of the pipeline needs.
- **The bundle** (about 2.7 GB) is everything needed to rebuild:
  - `base.sif`: AlmaLinux 9 with the system tools;
  - `env-*.sh`: self-extracting archives of every conda package in `pixi.lock`;
  - `cargo-vendor/`: every crate;
  - `git/`: minimap2 and SEDEF mirrors;
  - `MANIFEST.sha256`: checksums.

  Copy it together with the repository.
- The recipes are `tools/container/*` in this repository.
- On Fritz the workspace expires (31 Jan 2027 at last check). A copy of the bundle, the image and the recipes is in
  `$HPCVAULT/rustle_container/` (tar + sha256). An off-Fritz copy is on PSU Roar: `/storage/group/kdm16/default/jxi21/fritz/container_2026-12-18/`
  (bundle, images, recipes).
- Tested 2026-12-18 on Roar (RHEL 8.10, glibc 2.28, Apptainer 1.5.4). The shipped image ran there, and so did an image
  rebuilt from the bundle alone, with the source taken back out of the image (no git, no Fritz). Both gave products
  byte-identical to Fritz.
