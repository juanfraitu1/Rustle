#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 05:00:00
# usage: sbatch 04_pooled.sbatch   (after the twelve replicate jobs of 03_quant)   RERUN after a Rustle default changes.
# One pooled assembly of the 12 human cDNA-PacBio replicates, with per-replicate counts (Rustle's multi-sample route).
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; D=$LRGASP_RUN/run/pooled; mkdir -p $D; cd $D
FA=$R/grch38.fa; GUIDE=$R/v38.gtf; REF=$LRGASP_DATA/qref/v38_sirvs.gtf
S=wtc1,wtc2,wtc3,mix1,mix2,mix3,h1_1,h1_2,h1_3,de1,de2,de3; B=$(for s in ${S//,/ }; do printf '%s,' $LRGASP_RUN/run/$s/x.bam; done); B=${B%,}
[ -s x.pooled.bam ] || $DR pool --bam $B --samples $S --out $D/x > pool.log 2>&1; echo "pool exit $? at $SECONDS s"
PB=$(ls $D/x.pooled.bam 2>/dev/null || ls $D/*.bam | head -1)
mkdir -p u g
t0=$SECONDS; [ -s u/x.final.gtf ] || $DR all --bam $PB --fasta $FA --out $D/u/x --bin $RUSTLE_BIN --threads $T > u.log 2>&1; echo "unguided exit $? wall $((SECONDS - t0)) s"
t0=$SECONDS; [ -s g/x.guided.gtf ] || $DR all --bam $PB --fasta $FA --guide $GUIDE --out $D/g/x --bin $RUSTLE_BIN --threads $T > g.log 2>&1; echo "guided exit $? wall $((SECONDS - t0)) s"
$RUSTLE_BIN/utilities sample-counts --gtf u/x.final.gtf --bam $B --samples $S --out u.counts.tsv 2> u.counts.log &
$RUSTLE_BIN/utilities sample-counts --gtf g/x.guided.gtf --bam $B --samples $S --out g.counts.tsv 2> g.counts.log &
sq u $D/u/x.final.gtf $REF $FA & sq g $D/g/x.guided.gtf $REF $FA &
wait; echo "counts: $(wc -l < u.counts.tsv) / $(wc -l < g.counts.tsv) lines; done $SECONDS s"
