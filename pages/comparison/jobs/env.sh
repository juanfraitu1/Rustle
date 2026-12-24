# env.sh: sourced by every job here. Submit the jobs from this folder (jobs/). Set the variables below in the shell, or edit the defaults.
: "${PAGES_RUNS:?run root: the jobs write runs/ score/ mm/ fair/ cat/ under it}"
: "${PAGES_DATA:?root of the inputs that samples.tsv and tools.tsv name (reads, genomes, annotations, assemblies of the other tools)}"
RUSTLE_REPO=${RUSTLE_REPO:-$HOME/Rustle}                  # tools/rustle_pipeline.sh, pages/lib/famtruth.py
RUSTLE_BIN=${RUSTLE_BIN:-$HOME/rustle_target/release}     # the Rustle binaries
RUSTLE_ENV=${RUSTLE_ENV:-}                                # optional file to source: the repo's bench environment + the DENOVO_* truth files (docs/PIPELINE.md, Datasets)
PAGES_PATH=${PAGES_PATH:?directories, colon-separated, with python3, gffcompare 0.12.10, samtools, stringtie 3.0.4 and pixi}
SQANTI_BIN=${SQANTI_BIN:-}                                # bin of the SQANTI3 6.1 environment (sqanti3_qc.py)
FLAIR_PATH=${FLAIR_PATH:-}                                # directories with flair 3.0.1
ISOQUANT_TOML=${ISOQUANT_TOML:-}                          # pixi manifest of the IsoQuant 4.1.0 environment
J=${SLURM_SUBMIT_DIR:-$PWD}; [ -s $J/samples.tsv ] || { echo "submit from jobs/"; exit 1; }
PL=$J/../../lib                                           # pages/lib: the scorers shared by the tabs
export PAGES_RUNS PAGES_DATA RUSTLE_REPO
# samples.tsv: STEM, species tag, BAM, genome FASTA, RefSeq GTF, guide prefix (PREFIX.guide.gtf, PREFIX.guide_decoy.gtf from pages/lib/guide.py split)
# tools.tsv  : STEM, StringTie, FLAIR, IsoQuant, bambu, StringTie -G, FLAIR guided, IsoQuant guided polyA-trimmed (or -), IsoQuant guided, bambu guided, guide support table
row() { awk -F'\t' -v n="$2" '$1==n' "$J/$1" | envsubst '$PAGES_DATA $PAGES_RUNS $HOME'; }
