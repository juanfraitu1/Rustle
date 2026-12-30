#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 20:00:00 -o rules.%x.%j.out
# Row 2222 measured again at the defaults of PAGE_CODE (last: the commit in COMMIT, 2026-12-23; binaries PAGE_BIN; own as-table beside bam/ links; the three rescues of 9 Dec are off in the ladder steps and come back as its last step): one decision off per arm, and a ladder from no rule to the defaults.
# usage: sbatch -J SET arms.sbatch   (SET = a name in sets.tsv)
# environment (see env.example.sh): PAGE_RUN PAGE_CODE PAGE_BIN DATA REFSEQ, PAGE_SETS (default: sets.tsv in the submit folder); PATH must hold the pipeline's tools (minimap2, samtools, python3 ...)
set -uo pipefail
: "${PAGE_RUN:?run root} ${PAGE_CODE:?Rustle checkout} ${PAGE_BIN:?folder of the release binaries} ${DATA:?data root} ${REFSEQ:?folder of the RefSeq truth GTFs}"
PR=$PAGE_RUN; R=$PR/rules; D=$R/$SLURM_JOB_NAME; T=$PAGE_CODE/tools; mkdir -p $PR/bam
IFS=$'\t' read _ grp BAM FA rest < <(awk -F'\t' -v n=$SLURM_JOB_NAME '$1==n' ${PAGE_SETS:-$SLURM_SUBMIT_DIR/sets.tsv}); eval "BAM=$BAM FA=$FA"; [ -s "$BAM" ] || { echo "no BAM for $SLURM_JOB_NAME"; exit 2; }
ln -sf $(readlink -f $BAM) $PR/bam/$SLURM_JOB_NAME.bam; ln -sf $(readlink -f $BAM.bai) $PR/bam/$SLURM_JOB_NAME.bam.bai; BAM=$PR/bam/$SLURM_JOB_NAME.bam
export RUSTLE_PTC=0
mkdir -p $D; [ -s $R/driver.sh ] || cp -p $T/rustle_pipeline.sh $R/driver.sh; cp -p $R/driver.sh $TMPDIR/base.sh
G=RP_ASM_JUNCTIONS=majority
F="RUSTLE_MIN_CHAIN_READS=1 RUSTLE_DUP_COUNT=0"; S=RUSTLE_POLISH_JUNCTION_SNAP=off; J=RUSTLE_POLISH_JUNCTION_RATIO=0
I="RUSTLE_POLISH_ISOFORM_FRACTION=0 RUSTLE_POLISH_SPLICED_SHARE=0"; M="RUSTLE_POLISH_ISM_RATIO=0 RUSTLE_POLISH_RETAINED_RATIO=0"
E5="RUSTLE_POLISH_TSS=off RUSTLE_TRUNC5_RATIO=0"; X="RUSTLE_FRAC_RESCUE=0 RUSTLE_END_RESCUE=0 RUSTLE_ONEREAD=0 RUSTLE_FAMILY_MEMBERS=0"; L="RUSTLE_FINAL_SUBCHAIN=off RUSTLE_CHAINSCORE=0 $X"
# arm = NAME|sed expression on the driver ('' = none)|environment
ARMS=("base||" "floor1||RUSTLE_MIN_CHAIN_READS=1" "dup0||RUSTLE_DUP_COUNT=0" "gate_off||$G" "snap_off||$S" "jratio0||$J" "frac0||RUSTLE_POLISH_ISOFORM_FRACTION=0"
  "share0||RUSTLE_POLISH_SPLICED_SHARE=0" "ism0||RUSTLE_POLISH_ISM_RATIO=0" "ret0||RUSTLE_POLISH_RETAINED_RATIO=0" "tss_off||RUSTLE_POLISH_TSS=off" "trunc5_off||RUSTLE_TRUNC5_RATIO=0"
  "sub_off||RUSTLE_FINAL_SUBCHAIN=off" "cs_off||RUSTLE_CHAINSCORE=0" "ext_on||RUSTLE_EXTEND_TRANSFRAGS=1" "resc_off||$X" "csr||RUSTLE_CHAINSCORE=0 $X" "frac_resc0||RUSTLE_FRAC_RESCUE=0" "mis0||RUSTLE_MISALIGNED=0" "cont0||RUSTLE_CONTAINED=0" "sep0||RUSTLE_SEPARATE_LOCI=0" "prim0||RUSTLE_PRIMED_PIECES=0" "unsp0||RUSTLE_UNSPANNED=0" "end_resc0||RUSTLE_END_RESCUE=0" "oneread0||RUSTLE_ONEREAD=0" "longi0||RUSTLE_LONG_INTRON_RIVAL=0" "endx0||RUSTLE_END_EXONS=0" "frac2||RUSTLE_POLISH_ISOFORM_FRACTION=0.02" "own0||RUSTLE_SEED_POOL=own" "own3||RUSTLE_SEED_POOL=own RUSTLE_SEED_TIE_GAP=3" "overlap0||RUSTLE_POLISH_MONO_OVERLAP=0" "primed_end0||RUSTLE_MONO_PRIMED_CONTIG_END=0"
  "mfloor0||RUSTLE_POLISH_MONO_QUANTILE=0" "primed0||RUSTLE_POLISH_MONO_PRIMED=0" "clust0||RUSTLE_FINAL_END_LAYERS=none" "nested0||RUSTLE_MONO_RULE=fallback,either,min200" "len0||RUSTLE_MONO_RULE=fallback,either,nested" "strand0||RUSTLE_READ_STRAND=0" "sx0||RUSTLE_SHORTEXONS=0"
  "L0||$G $F $S $J $I $M $E5 $L" "L1||$G $S $J $I $M $E5 $L" "L2||$S $J $I $M $E5 $L" "L3||$J $I $M $E5 $L" "L4||$I $M $E5 $L" "L5||$M $E5 $L" "L6||$E5 $L" "L7||$L")
arm() {
  local n=${1%%|*} rest=${1#*|}; local sed_e=${rest%%|*} envs=${rest#*|} s=$SECONDS drv=$TMPDIR/$n.sh
  if [ -n "$sed_e" ]; then sed "$sed_e" $TMPDIR/base.sh > $drv; cmp -s $drv $TMPDIR/base.sh && { echo "$n: sed changed nothing"; return 1; }; else cp $TMPDIR/base.sh $drv; fi
  [ -e $D/$n.ok ] && { echo "$n kept"; return 0; }; mkdir -p $D/$n
  env $envs RP_DRIVER_DIR=$T RP_SNAPSHOT=$drv RP_OWNER_PID=0 bash $drv assemble --bam $BAM --fasta $FA --out $D/$n/x --threads 36 --bin $PAGE_BIN > $D/$n.log 2>&1; local e=$?
  [ $e = 0 ] && [ -s $D/$n/x.final.gtf ] && touch $D/$n.ok
  echo "$n exit $e $((SECONDS-s)) s; $(grep -c -P '\ttranscript\t' $D/$n/x.gtf) / $(grep -c -P '\ttranscript\t' $D/$n/x.final.gtf 2>/dev/null) transcripts"
}
# SLICE=k/n (optional): only every n-th arm from the k-th, for n jobs side by side after one that made base (SLICE=0/0)
if [ -n "${SLICE:-}" ]; then k=${SLICE%/*} n=${SLICE#*/}; A=("${ARMS[0]}"); for ((i = 1; n && i < ${#ARMS[@]}; i++)); do [ $((i % n)) = $k ] && A+=("${ARMS[i]}"); done; ARMS=("${A[@]}"); fi
arm "${ARMS[0]}"   # alone first: it may write a table shared beside the BAM
for ((i = 1; i < ${#ARMS[@]}; i += 2)); do arm "${ARMS[i]}" & [ $((i + 1)) -lt ${#ARMS[@]} ] && arm "${ARMS[i+1]}" & wait; done
echo "done $SECONDS s"
