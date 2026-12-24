#!/bin/bash
# make_sets.sh OUTDIR > OUTDIR/sets.tsv: the datasets of chain_log.py, from the sets files of the pages (needs their env files: SIM_ENV, CMP_ENV) and row 2607 (Q)
# set  kind  bam  fasta  reference  simulated-reads table  contig prefix  Rustle run (primary)  Rustle run (secondary)  NAME=GTF,...
set -euo pipefail; J=$(cd "$(dirname "$0")/../../pages" && pwd); OUT=$1; Q=${Q:?row 2607 folder}
join() { local IFS=,; echo "$*"; }
line() { local n=$1; for f in ${!#//,/ }; do [ -s ${f#*=} ] || { echo "$n: no ${f#*=}" >&2; return; }; done; (IFS=$'\t'; echo "$*"); }
( . $SIM_ENV; . $J/pseudocode/simulations/jobs/config.sh
for s in sce dre dme mmu heart es; do ( . $J/pseudocode/simulations/jobs/paths.sh $s
  P=$RUN/runs/$n/now/x; M=$RUN/multimap/$n; U=$RUN/guided/$n; kind=real; e=-; case $n in sce|dre|dme|mmu) kind=sim_id; e=$(dirname $REF)/truth.counts.tsv;; esac
  T=(Rustle.primary=$P.final.gtf StringTie.primary=$ST FLAIR.primary=$FL IsoQuant.primary=$IQ Rustle.secondary=$M/def/x.final.gtf FLAIR.secondary=$M/fl_par.isoforms.gtf IsoQuant.secondary=$M/iq_sec/x/x.transcript_models.gtf)
  [ $n = sce ] || T+=(Rustle.annotation=$U/sc.rustle.gtf StringTie.annotation=$U/sc.stringtie.gtf FLAIR.annotation=$U/sc.flair.gtf IsoQuant.annotation=$U/sc.isoquant.gtf)
  line $n $kind $BAM $FA $REF $e $KEEP $P $M/def/x $(join ${T[@]}) ); done )
while IFS=$'\t' read -r t _ fa ref; do case $t in wtc*) continue;; esac; D=$Q/run/$t; N=$OUT/rustle/$t
  line sim_$t sim_row $D/x.bam $fa $ref $D/truth.tsv - $N/pri/x $N/def/x $(join Rustle.primary=$N/pri/x.final.gtf StringTie.primary=$D/st.gtf FLAIR.primary=$D/flP.isoforms.gtf IsoQuant.primary=$D/iqP/x/x.transcript_models.gtf Rustle.secondary=$N/def/x.final.gtf FLAIR.secondary=$D/flM.isoforms.gtf IsoQuant.secondary=$D/iqM/x/x.transcript_models.gtf); done < $Q/samples.tsv
( . $CMP_ENV; cd $J/comparison/jobs; SLURM_SUBMIT_DIR=$PWD; . ./env.sh; A=$PAGES_RUNS; cut -f1 samples.tsv | while read -r n; do
  IFS=$'\t' read -r _ t b fa REF g < <(row samples.tsv $n); IFS=$'\t' read -r _ ST FL IQ BD STG FLG IQGP IQG _ < <(row tools.tsv $n); [ $IQGP = - ] || IQG=$IQGP
  X=$A/fair/$n; [ $n = A119b ] && X=$A/mm/a1; [ $n = OR6737 ] && X=$A/mm/or; D=$A/runs/$n
  line $n real $b $fa $REF - - $D/pri/x $D/def/x $(join Rustle.primary=$D/pri/x.final.gtf StringTie.primary=$ST FLAIR.primary=$FL IsoQuant.primary=$IQ Rustle.secondary=$D/def/x.final.gtf FLAIR.secondary=$X/fl_par.isoforms.gtf IsoQuant.secondary=$X/iq_sec/x/x.transcript_models.gtf Rustle.annotation=$D/pri/x.guided.gtf StringTie.annotation=$STG FLAIR.annotation=$FLG IsoQuant.annotation=$IQG); done )
