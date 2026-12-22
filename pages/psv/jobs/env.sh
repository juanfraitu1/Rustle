# env.sh: sourced by every job here. Submit the jobs from this folder (jobs/). Set the variables in the shell, or edit the defaults.
: "${PSV_RUN:?run root: the jobs write tpl.pkl full/ tops/ real/ own/ self/ under it (about 13 GB)}"
: "${PSV_PATH:?directories, colon-separated, with python3 (pysam, numpy), minimap2 2.30 and samtools}"
RUSTLE_REPO=${RUSTLE_REPO:-$HOME/Rustle}   # tools/psv_labels.py
: "${CHM13_FA:?CHM13 v2.0 FASTA with .fai}"
: "${CHM13_MMI:?minimap2 index of CHM13_FA (minimap2 -x splice -I8G -d)}"
: "${PSV_FAMSIM:?folder with fam.json, counterparts.tsv, haps/mat.fa.gz, haps/pat.fa.gz (HG002 v1.1, bgzip + faidx), annot/chm13v2.0_CAT_Liftoff.slim.gff3.gz}"
: "${PSV_HG002:?folder with mat.mmi and pat.mmi, minimap2 indexes of the two HG002 v1.1 haplotypes}"
# 4_real.sbatch only: PSV_REAL_READS PSV_REAL_BAM PSV_WTC11_BAM PSV_A119B_BAM PSV_HG002_BAM (see HOWTO.txt)
J=${SLURM_SUBMIT_DIR:-$PWD}; [ -s $J/sweep.py ] || { echo "submit from jobs/"; exit 1; }
export PSV_RUN RUSTLE_REPO CHM13_FA PSV_FAMSIM PATH=$PSV_PATH:$PATH PYTHONDONTWRITEBYTECODE=1
RATES=(0 0.001 0.005 0.01 0.02 0.05 0.10 0.15); MM="-uf --eqx -Y -N 50 --secondary=yes"
mkdir -p $PSV_RUN
