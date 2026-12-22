# Settings of the jobs; every path comes from here. Copy, fill in, and export TREES_CONFIG=/path/to/your/copy (default: this file).
: "${RUN:?set RUN = folder for the lifts, alignments and logs (about 30 GB)}"
: "${RUSTLE:?set RUSTLE = checkout of the Rustle repository}"   # tools/xlift.py, tools/minilift.py (state used: commit 517e08b6)
RUSTLE_BIN=${RUSTLE_BIN:-$RUSTLE/target/release}                  # built binaries (minilift)
THREADS=${THREADS:-${SLURM_CPUS_PER_TASK:-8}}
: "${CHM13:?set CHM13 = chm13v2.0.fa}"
: "${ASM:?set ASM = folder with SP/g.final.gtf, the Rustle assembly of each species on its own genome, SP = HSA PTR PPA GGO PPY PAB}"
: "${GENOMES:?set GENOMES = folder with SP/SP.fa for PTR PPA GGO PPY PAB}"
: "${SSY_FA:?set SSY_FA = siamang genome FASTA (one haplotype)}"
: "${MFA_FA:?set MFA_FA = macaque genome FASTA (one haplotype)}"
: "${PANEL:?set PANEL = folder with NAME.fa.gz for every NAME of ../tables/haps.txt (HPRC release 2, see panel.urls.tsv)}"
fa() { [ "$1" = HSA ] && echo "$CHM13" || echo "$GENOMES/$1/$1.fa"; }
lift() { python3 "$RUSTLE/tools/xlift.py" lift "$1" "$2" "$3" "$4" --threads "$THREADS" --bin "$RUSTLE_BIN"; }   # GTF, its genome, target genome, output prefix
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=$RUSTLE/tools${PYTHONPATH:+:$PYTHONPATH}   # pan.py imports xlift
# numpy matmul inside a process pool: one math thread per process, or a 72-core node stalls
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# on PATH: python3 with numpy and pysam, minimap2, samtools, gffread, mafft, iqtree2, Rscript with the package ape
