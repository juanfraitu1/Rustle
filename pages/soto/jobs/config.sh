# Settings of the jobs; every path comes from here. Copy, fill in, and export SOTO_CONFIG=/path/to/your/copy (default: this file).
: "${RUN:?set RUN = folder for the assemblies and logs}"
: "${RUSTLE:?set RUSTLE = checkout of the Rustle repository}"        # tools/rustle_pipeline.sh, bench/denovo_eval/{toolcompare,famtruth}.py
RUSTLE_BIN=${RUSTLE_BIN:-$RUSTLE/target/release}                       # built Rustle binaries
THREADS=${THREADS:-${SLURM_CPUS_PER_TASK:-8}}
# 1_assemble.sbatch: CHM13 v2.0 genome and the two long-read BAMs (minimap2 with secondary alignments, sorted, indexed)
FASTA=${FASTA:-}; BAM_A119B=${BAM_A119B:-}; BAM_HG002=${BAM_HG002:-}
# 2_tables.sbatch: assemblies of the other tools on A119b (fixed, not rerun here) and the annotations
STRINGTIE_GTF=${STRINGTIE_GTF:-}; FLAIR_GTF=${FLAIR_GTF:-}; FLAIR_PARALOGS_GTF=${FLAIR_PARALOGS_GTF:-}; ISOQUANT_GTF=${ISOQUANT_GTF:-}; ISOQUANT_SECONDARY_GTF=${ISOQUANT_SECONDARY_GTF:-}
REFSEQ_GTF=${REFSEQ_GTF:-}                                             # RefSeq on CHM13 v2.0, for gffcompare
export RUSTLE DENOVO_CAT_GFF=${DENOVO_CAT_GFF:-} DENOVO_CAT_TSV=${DENOVO_CAT_TSV:-}   # CHM13 v2.0 gene annotation (gff3 + CAT/Liftoff gene table), read by famtruth.py
# on PATH: python3 with pysam, numpy, scipy; bedtools; gffcompare
