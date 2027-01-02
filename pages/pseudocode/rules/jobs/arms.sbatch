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
mkdir -p $D; [ -s $R/driver.sh ] || cp -p $T/rustle_pipeline.sh $R/driver.sh; cp -p $R/driver.sh $TMPDIR/base.sh
grep -q "^step_on()" $TMPDIR/base.sh || { echo "this recipe names the steps as words (register row 2701): $R/driver.sh is an older Rustle that would ignore them; use the recipe of that commit"; exit 2; }
G=RP_ASM_JUNCTIONS=majority
F="--min-chain-reads=1 RUSTLE_DUP_COUNT=0"; S=--polish-junction-snap=off; J=--polish-junction-ratio=0
I="--polish-isoform-fraction=0 --polish-spliced-share=0"; M="--polish-ism-ratio=0 --polish-retained-ratio=0"
E5="--polish-tss=off RUSTLE_TRUNC5_RATIO=0"; X="-frac-rescue -end-rescue -oneread RUSTLE_FAMILY_MEMBERS=0"; L="-final-subchain -chainscore $X"
# arm = NAME|sed expression on the driver ('' = none)|settings: -word = RUSTLE_OFF, --option=value = RUSTLE_ASSEMBLE_ARGS, NAME=value = environment
ARMS=("base||" "floor1||--min-chain-reads=1" "dup0||RUSTLE_DUP_COUNT=0" "gate_off||$G" "snap_off||$S" "jratio0||$J" "frac0||--polish-isoform-fraction=0"
  "share0||--polish-spliced-share=0" "ism0||--polish-ism-ratio=0" "ret0||--polish-retained-ratio=0" "tss_off||--polish-tss=off" "trunc5_off||RUSTLE_TRUNC5_RATIO=0"
  "sub_off||-final-subchain" "cs_off||-chainscore RUSTLE_TRUNC5_RATIO=0" "ext_on||--extend-transfrags" "resc_off||$X" "csr||-chainscore $X RUSTLE_TRUNC5_RATIO=0" "frac_resc0||-frac-rescue" "mis0||-misaligned" "cont0||-contained" "sep0||-separate-loci" "prim0||-primed-pieces" "unsp0||-unspanned" "end_resc0||-end-rescue" "oneread0||-oneread" "longi0||-long-intron-rival" "endx0||RUSTLE_END_EXONS=0" "frac2||--polish-isoform-fraction=0.02" "own0||RUSTLE_SEED_POOL=own" "own3||RUSTLE_SEED_POOL=own RUSTLE_SEED_TIE_GAP=3" "overlap0||-polish-mono-overlap" "primed_end0||RUSTLE_MONO_PRIMED_CONTIG_END=0"
  "mfloor0||--polish-mono-quantile=0" "primed0||--no-polish-mono-primed" "clust0||RUSTLE_FINAL_END_LAYERS=none" "nested0||RUSTLE_MONO_RULE=fallback,either,min200" "len0||RUSTLE_MONO_RULE=fallback,either,nested" "strand0||RUSTLE_READ_STRAND=0" "sx0||-shortexons"
  "L0||$G $F $S $J $I $M $E5 $L" "L1||$G $S $J $I $M $E5 $L" "L2||$S $J $I $M $E5 $L" "L3||$J $I $M $E5 $L" "L4||$I $M $E5 $L" "L5||$M $E5 $L" "L6||$E5 $L" "L7||$L RUSTLE_TRUNC5_RATIO=0")   # -chainscore took the 5' truncation rule away too until register row 2707
arm() {
  local n=${1%%|*} rest=${1#*|}; local sed_e=${rest%%|*} envs=${rest#*|} s=$SECONDS drv=$TMPDIR/$n.sh
  if [ -n "$sed_e" ]; then sed "$sed_e" $TMPDIR/base.sh > $drv; cmp -s $drv $TMPDIR/base.sh && { echo "$n: sed changed nothing"; return 1; }; else cp $TMPDIR/base.sh $drv; fi
  [ -e $D/$n.ok ] && { echo "$n kept"; return 0; }; mkdir -p $D/$n
  local t off=ptc args= e=(); for t in $envs; do case $t in --*) args+=" $t";; -*) off+=",${t#-}";; *) e+=("$t");; esac; done
  env ${e[@]+"${e[@]}"} RUSTLE_OFF=$off RUSTLE_ASSEMBLE_ARGS="$args" RP_DRIVER_DIR=$T RP_SNAPSHOT=$drv RP_OWNER_PID=0 bash $drv assemble --bam $BAM --fasta $FA --out $D/$n/x --threads 36 --bin $PAGE_BIN > $D/$n.log 2>&1; local rc=$?
  [ $rc = 0 ] && [ -s $D/$n/x.final.gtf ] && touch $D/$n.ok
  echo "$n exit $rc $((SECONDS-s)) s; $(grep -c -P '\ttranscript\t' $D/$n/x.gtf) / $(grep -c -P '\ttranscript\t' $D/$n/x.final.gtf 2>/dev/null) transcripts"
}
# SLICE=k/n (optional): only every n-th arm from the k-th, for n jobs side by side after one that made base (SLICE=0/0)
if [ -n "${SLICE:-}" ]; then k=${SLICE%/*} n=${SLICE#*/}; A=("${ARMS[0]}"); for ((i = 1; n && i < ${#ARMS[@]}; i++)); do [ $((i % n)) = $k ] && A+=("${ARMS[i]}"); done; ARMS=("${A[@]}"); fi
arm "${ARMS[0]}"   # alone first: it may write a table shared beside the BAM
for ((i = 1; i < ${#ARMS[@]}; i += 2)); do arm "${ARMS[i]}" & [ $((i + 1)) -lt ${#ARMS[@]} ] && arm "${ARMS[i+1]}" & wait; done
echo "done $SECONDS s"
