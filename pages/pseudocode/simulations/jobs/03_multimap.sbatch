#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 12:00:00
# usage: sbatch -J SET 03_multimap.sbatch   (SET = dme mmu dre sce es heart; after 00 and 01, same settings: see config.sh)
# The two tables the Performance tab needs besides 02_tables: tables/fair/SET.txt = every tool with its multimapper switch on (as
# comparison/jobs/2c + 3b: FLAIR --allow_paralogs, IsoQuant --use_secondary, Rustle's default seeding; StringTie has no switch), and
# tables/guided/SET.classes.txt = the guided runs against the whole truth (as comparison/jobs/3a gcheck.txt). Tools that are done are not rerun.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; . $H/paths.sh $SLURM_JOB_NAME; ARM=${ARM:-now}
D=$RUN/multimap/$n; R=$RUN/runs/$n; T=$H/../tables; mkdir -p $D $D/tmp $T/fair; cd $D; [ -n "${FLAIR_BIN:-}" ] && FP=$FLAIR_BIN:$PATH || FP=$PATH
run() { local s=$SECONDS; "${@:2}" > $D/$1.log 2>&1; echo "$1 exit $? $((SECONDS-s)) s"; }
[ -s def/x.final.gtf ] || { mkdir -p def; run def bash $RUSTLE/tools/rustle_pipeline.sh assemble --threads 24 --bin $RUSTLE_BIN --bam $BAM --fasta $FA --seed-pool own --out $D/def/x; } &
[ -s iq_sec/x/x.transcript_models.gtf ] || run iq_sec $ISOQUANT -d pacbio_ccs --bam $BAM --reference $FA -o $D/iq_sec -p x -t 24 --use_secondary &
[ -s fl_par.isoforms.gtf ] || { samtools fastq -@ 8 -F 0x900 -0 tmp/reads.fastq $BAM 2> /dev/null; $RUSTLE_BIN/rustle bam-to-bed12 $BAM tmp/flair.bed
  PATH=$FP run fl_par flair collapse -q tmp/flair.bed -g $FA -r tmp/reads.fastq -o $D/fl_par -t 24 --trust_ends --allow_paralogs --temp_dir $D/tmp/fl; } &
wait; rm -rf tmp; F=(Rustle_def=$D/def/x.final.gtf Rustle_pri=$R/$ARM/x.final.gtf StringTie=$ST FLAIR=$D/fl_par.isoforms.gtf IsoQuant=$D/iq_sec/x/x.transcript_models.gtf); A=()
for f in "${F[@]}"; do [ -s ${f#*=} ] || { echo "MISSING $f"; exit 1; }; keep ${f#*=} ${f%%=*}.gtf $KEEP; A+=(${f%%=*}=${f%%=*}.gtf); done; keep $REF ref.gtf $KEEP
$CE table ref.gtf "${A[@]}" > $T/fair/$n.txt
if [ $n != sce ]; then gffcompare -r ref.gtf -o cmp Rustle_def.gtf StringTie.gtf FLAIR.gtf IsoQuant.gtf > gffcompare.log 2>&1; echo "gffcompare exit $?"; mkdir -p $T/gffcompare; sed -E 's|^#\S*/gffcompare |#gffcompare |' cmp.stats > $T/gffcompare/$n.mm.stats; U=$RUN/guided/$n
  keep $ST st.gtf $KEEP; keep $FL fl.gtf $KEEP; keep $IQ iq.gtf $KEEP
  $CE guided-classes ref.gtf $GP "Rustle=$U/sc.rustle_dn.gtf" "Rustle guided=$U/sc.rustle.gtf" StringTie=st.gtf "StringTie -G=$U/sc.stringtie.gtf" FLAIR=fl.gtf "FLAIR guided=$U/sc.flair.gtf" IsoQuant=iq.gtf "IsoQuant guided=$U/sc.isoquant.gtf" > $T/guided/$n.classes.txt; fi
cat $T/fair/$n.txt; [ $n = sce ] || cat $T/guided/$n.classes.txt; echo "end $SECONDS s"
