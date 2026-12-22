# Environment of rules/jobs and steps/jobs. Copy, fill in, `source` before sbatch (sbatch passes the environment on). SITE-SPECIFIC throughout.
export PAGE_RUN=/path/to/run_root            # outputs: rules/SET/ARM/, steps/, bam/ (links to the BAMs, so the run has its own score table beside them)
export PAGE_CODE=/path/to/Rustle             # checkout measured: tools/rustle_pipeline.sh, bench/famcmp/curve.py, bench/denovo_eval/pairscore.py
export PAGE_BIN=$PAGE_CODE/target/release    # binaries built from that checkout
export DATA=/path/to/data_root               # reads/, genomes/, truth files and the other tools' stored runs, as laid out in rules/jobs/sets.tsv and steps/jobs/fair.sbatch
export REFSEQ=/path/to/refseq_gtfs           # A119b.chm13v2.0_RefSeq.gtf.gz, GGO.GCF_029281585.2_RefSeq.gtf.gz
# export PAGE_SETS=/path/to/sets.tsv         # default: rules/jobs/sets.tsv
# PATH must hold what the pipeline calls (minimap2, samtools, mcl, gffread ...) and a python3 with pysam and parasail.
# steps.sbatch only, truth of bench/denovo_eval/pairscore.py (Ensembl Compara paralogs on CHM13 genes):
export DENOVO_CAT_GFF=/path/to/chm13v2.0_gencode.genes.gff3 DENOVO_CAT_TSV=/path/to/chm13v2.0_CAT_Liftoff.genes.tsv
export DENOVO_PARALOGS=/path/to/paralogs.tsv DENOVO_HGNC=/path/to/hgnc_complete_set.txt PAIRSCORE_SAME_SYMBOL=ignore
