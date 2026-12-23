#!/bin/bash
#SBATCH -p spr1tb -N1 -n1 -c 104 -t 12:00:00 -o %x.%j.out
set -u; : "${PAGE_RUN:?run root} ${PAGE_CODE:?Rustle checkout} ${PAGE_BIN:?folder of the release binaries} ${DATA:?data root} ${REFSEQ:?folder of the RefSeq truth GTFs}"; S=$PAGE_RUN; O=$S/steps; mkdir -p $S/bam
# environment (see ../../rules/jobs/env.example.sh); PATH must hold the pipeline's tools and a python3 with parasail + pysam
export PYTHONDONTWRITEBYTECODE=1
D="bash $PAGE_CODE/tools/rustle_pipeline.sh"; FA=$DATA/home_moved/data/chm13/chm13v2.0.fa   # SITE-SPECIFIC: CHM13 v2.0
# Pipeline steps tab: A119b `all` + `proteins` at the defaults of PAGE_CODE; 1 TB node: on 250 GB the copies stage is killed for memory, then family pair precision / recall
python3 -c 'import parasail, pysam' || exit 1
mkdir -p $O/all; B=$S/bam/A119b_all.bam; ln -sf $(readlink -f $DATA/reads/HSA/A119b.t2t_slim.bam) $B; ln -sf $(readlink -f $DATA/reads/HSA/A119b.t2t_slim.bam.bai) $B.bai
export RUSTLE_PROTEINS_REPEATS=$DATA/genomes/rmsk/hs1.te_simple.bed
for st in all proteins; do $D $st --bam $B --fasta $FA --out $O/all/g --bin $PAGE_BIN --threads 72 > $O/$st.log 2>&1; echo "$st exit $? at $SECONDS s"; done
: "${DENOVO_PARALOGS:?pairscore.py truth variables, see env.example.sh}"; cd $PAGE_CODE/bench/denovo_eval; P=$O/all/g
python3 pairscore.py --gtf $P.families.gtf $P.fam.copies.tsv > $O/dna.txt 2> $O/dna.err &
python3 pairscore.py --wide-level eutheria --gtf $P.families.gtf $P.proteins.pf.union.copies.tsv > $O/union.wide.txt 2> $O/union.err &
wait; cat $O/dna.txt $O/union.wide.txt | cut -c1-400; echo "done $SECONDS s"
