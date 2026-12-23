#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 03:00:00
# usage: sbatch 06_busco.sbatch   (after 02_c1 es)   RERUN after a Rustle default changes.
# BUSCO completeness (eutheria_odb10, transcriptome mode) of Rustle's mouse ES transcripts without the annotation: the "Rustle" row
# of the BUSCO table, typed by hand in build/template.html from the C: line printed here.
# Needs BUSCO_BIN (folder with busco), BUSCO_LINEAGE (the unpacked eutheria_odb10 folder) and gffread on PATH.
set -uo pipefail
H=$(cd "$(dirname "$0")" && pwd); [ -f "$H/config.sh" ] || H=$SLURM_SUBMIT_DIR; . $H/config.sh; D=$LRGASP_RUN/busco; mkdir -p $D; cd $D
grep -v -E '^(SIRV|ERCC)' $LRGASP_RUN/c1/es/u/x.final.gtf > $TMPDIR/u.gtf; gffread -w $D/u.fa -g $R/grcm39.fa $TMPDIR/u.gtf; echo "$(grep -c '>' $D/u.fa) transcripts"
PATH=${BUSCO_BIN:?}:$PATH busco -i $D/u.fa -m transcriptome -l ${BUSCO_LINEAGE:?} --offline -c $T -o out_u --out_path $D -f > $D/u.log 2>&1; echo "busco exit $? at $SECONDS s"
grep -h 'C:' $D/out_u/short_summary*.txt
