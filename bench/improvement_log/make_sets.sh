#!/bin/bash
# make_sets.sh OUTDIR > OUTDIR/sets.tsv: the datasets of chain_log.py, from the sets files of the pages (needs their env files: SIM_ENV, CMP_ENV, LRG_ENV)
# set  kind  bam  fasta  reference  simulated-reads table  contig prefix  Rustle run (primary)  Rustle run (secondary)  NAME=GTF,...
set -euo pipefail; J=$(cd "$(dirname "$0")/../../pages" && pwd); OUT=$1;
join() { local IFS=,; echo "$*"; }
line() { local n=$1; for f in ${!#//,/ }; do [ -s ${f#*=} ] || { echo "$n: no ${f#*=}" >&2; return; }; done; (IFS=$'\t'; echo "$*"); }
( . $SIM_ENV; . $J/pseudocode/simulations/jobs/config.sh
for s in sce dre dme mmu heart es; do ( . $J/pseudocode/simulations/jobs/paths.sh $s
  P=$RUN/runs/$n/now/x; M=$RUN/multimap/$n; U=$RUN/guided/$n; kind=real; e=-; case $n in sce|dre|dme|mmu) kind=sim_row; e=$(dirname $REF)/truth.tsv; REF=$(dirname $REF)/ref.gtf;; esac
  T=(Rustle.primary=$P.final.gtf StringTie.primary=$ST FLAIR.primary=$FL IsoQuant.primary=$IQ Rustle.secondary=$M/def/x.final.gtf FLAIR.secondary=$M/fl_par.isoforms.gtf IsoQuant.secondary=$M/iq_sec/x/x.transcript_models.gtf)
  [ $n = sce ] || T+=(Rustle.annotation=$U/sc.rustle.gtf StringTie.annotation=$U/sc.stringtie.gtf FLAIR.annotation=$U/sc.flair.gtf IsoQuant.annotation=$U/sc.isoquant.gtf)
  line $n $kind $BAM $FA $REF $e $KEEP $P $M/def/x $(join ${T[@]}) ); done )
( . $CMP_ENV; while IFS=$'\t' read -r t _ fa _; do case $t in wtc*) continue;; esac; D=$PAGES_RUNS/quant/run/$t; eval fa=$fa
  line sim_$t sim_row $D/x.bam $fa $D/ref.gtf $D/truth.tsv - $D/rP/x $D/rM/x $(join Rustle.primary=$D/rP/x.final.gtf StringTie.primary=$D/st.gtf FLAIR.primary=$D/flP.isoforms.gtf IsoQuant.primary=$D/iqP/x/x.transcript_models.gtf Rustle.secondary=$D/rM/x.final.gtf FLAIR.secondary=$D/flM.isoforms.gtf IsoQuant.secondary=$D/iqM/x/x.transcript_models.gtf); done < $J/comparison/jobs/quant/samples.tsv )
( . $LRG_ENV; for n in wtc1 h1_1 de1; do D=$LRGASP_RUN/run/$n; T=$LRGASP_RUN/tools/$n                   # judged by GENCODE; every tool with its own multimapper switch only
  line $n real $D/x.bam $LRGASP_DATA/ref/grch38.fa $LRGASP_DATA/ref/v38.gtf - chr - $D/u/x $(join Rustle.secondary=$D/u/x.final.gtf StringTie.primary=$T/st_u.gtf FLAIR.secondary=$T/fl_u.isoforms.gtf IsoQuant.secondary=$T/iq_u/x/x.transcript_models.gtf); done )
( . $CMP_ENV; cd $J/comparison/jobs; SLURM_SUBMIT_DIR=$PWD; . ./env.sh; A=$PAGES_RUNS; cut -f1 samples.tsv | while read -r n; do
  IFS=$'\t' read -r _ t b fa REF g < <(row samples.tsv $n); IFS=$'\t' read -r _ ST FL IQ BD STG FLG IQGP IQG _ < <(row tools.tsv $n); [ $IQGP = - ] || IQG=$IQGP
  X=$A/fair/$n; [ $n = A119b ] && X=$A/mm/a1; [ $n = OR6737 ] && X=$A/mm/or; D=$A/runs/$n
  line $n real $b $fa $REF - - $D/pri/x $D/def/x $(join Rustle.primary=$D/pri/x.final.gtf StringTie.primary=$ST FLAIR.primary=$FL IsoQuant.primary=$IQ Rustle.secondary=$D/def/x.final.gtf FLAIR.secondary=$X/fl_par.isoforms.gtf IsoQuant.secondary=$X/iq_sec/x/x.transcript_models.gtf Rustle.annotation=$D/pri/x.guided.gtf StringTie.annotation=$STG FLAIR.annotation=$FLG IsoQuant.annotation=$IQG); done )
