# Checking the Rustle container on another machine (about 5 minutes)

The files are on Roar (`/storage/group/kdm16/default/jxi21/fritz/container_2026-12-18/`) and on Fritz
(`~/ws/container/images/`):
- `images/rustle-docker.tar.gz` (3.0 GB): the Docker version;
- `images/rustle.sif` (2.0 GB): the Apptainer / Singularity version;
- `container/expected_usage_example.sha256`: the expected results.

Copy whichever one your machine can run, plus the `.sha256` file, for example:
`rsync -a psu:/storage/group/kdm16/default/jxi21/fritz/container_2026-12-18/{images/rustle-docker.tar.gz,container/expected_usage_example.sha256} .`

## With Docker (or Podman: replace `docker` by `podman`)

```bash
docker load < rustle-docker.tar.gz                    # prints: Loaded image: rustle:20261218-0851-4ad7f114-dirty
mkdir -p w
docker run --rm -v "$PWD/w:/w" --entrypoint bash rustle:20261218-0851-4ad7f114-dirty \
  /opt/rustle/test_data/usage_example/run.sh /w/out 8
(cd w/out && sha256sum -c ../../expected_usage_example.sha256)      # every line should say OK
```

On a Mac with Apple silicon, add `--platform linux/amd64` to `docker run`. The image is x86-64, so it runs under
emulation and takes longer.

## With Apptainer / Singularity

```bash
mkdir -p w
apptainer exec --containall --cleanenv --bind "$PWD/w:/w" rustle.sif bash /opt/rustle/test_data/usage_example/run.sh /w/out 8
(cd w/out && sha256sum -c ../../expected_usage_example.sha256)      # every line should say OK
```

## What to report back

- Did it finish? The last line names the transcripts file, e.g. `transcripts: 85 in /w/out/x.final.gtf`.
- Do all 21 lines say `OK`? If any say `FAILED`, send those lines and the last 30 lines of `w/out/x.final.log`.
- The machine: OS, and `docker --version` or `apptainer --version`.
- No internet is needed for any of this. To prove it, run with networking off: add `--network none` to `docker run`.

## Running your own data

```bash
docker run --rm -v /path/to/data:/data rustle:<tag> all --bam /data/x.bam --fasta /data/genome.fa --out /data/out/x --threads 16
apptainer run --bind /path/to/data rustle.sif all --bam /path/to/data/x.bam --fasta /path/to/data/genome.fa --out /path/to/data/out/x
```
