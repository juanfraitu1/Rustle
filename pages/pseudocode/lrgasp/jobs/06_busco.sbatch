#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 24:00:00
# usage: sbatch 06_busco.sbatch ARM   (after 02_c1 es: ARM = u; after 08_tools_score es: st_u, fl_u, iq_u)   Rerun u after a Rustle default changes.
# BUSCO completeness (eutheria_odb10, transcriptome mode) of the mouse ES transcripts without the annotation -> $LRGASP_RUN/busco/ARM.txt,
# the C: line that 05_tables.sbatch collects.
# Needs BUSCO_BIN (folder with busco), BUSCO_LINEAGE (the unpacked eutheria_odb10 folder) and gffread on PATH.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; a=$1; D=$LRGASP_RUN/busco; mkdir -p $D; cd $D
case $a in u) I=$LRGASP_RUN/c1/es/u/x.final.gtf;; *) I=$LRGASP_RUN/tools/es/$a.norm.gtf;; esac
$RUSTLE_BIN/rustle chain-eval prep $I $TMPDIR/$a.all.gtf 2> /dev/null; grep -v -E '^(SIRV|ERCC)' $TMPDIR/$a.all.gtf > $TMPDIR/$a.gtf   # new names: BUSCO refuses the / in FLAIR's
gffread -w $D/$a.fa -g $R/grcm39.fa $TMPDIR/$a.gtf; echo "$(grep -c '>' $D/$a.fa) transcripts"
PATH=${BUSCO_BIN:?}:$PATH busco -i $D/$a.fa -m transcriptome -l ${BUSCO_LINEAGE:?} --offline -c $T -o out_$a --out_path $TMPDIR -f > $D/$a.log 2>&1; echo "busco exit $? at $SECONDS s"
grep -h 'C:' $TMPDIR/out_$a/short_summary*.txt | tee $D/$a.txt
