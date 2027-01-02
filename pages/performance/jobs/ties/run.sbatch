#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 04:00:00 -o log/%x.%j.out
# arms L0 (no rule) of pages/pseudocode/rules/jobs/arms.sbatch, on primaries (L0) and with exact ties (L0own)
set -uo pipefail
. /anvme/workspace/v138da13-rustle/pages_runs/rules_run/env
N=/anvme/workspace/v138da13-rustle/pages_runs/ties; n=$SLURM_JOB_NAME
IFS='|' read _ k b f r x p d < <(grep "^$n|" $N/sets.txt)
export RUSTLE_OFF=ptc,final-subchain,chainscore,frac-rescue,end-rescue,oneread RUSTLE_ASSEMBLE_ARGS="--min-chain-reads=1 --polish-junction-snap=off --polish-junction-ratio=0 --polish-isoform-fraction=0 --polish-spliced-share=0 --polish-ism-ratio=0 --polish-retained-ratio=0 --polish-tss=off"
L0="RP_ASM_JUNCTIONS=majority RUSTLE_DUP_COUNT=0 RUSTLE_TRUNC5_RATIO=0 RUSTLE_FAMILY_MEMBERS=0"
for a in "L0 primary" "L0own own"; do set -- $a; mkdir -p $N/run/$n/$1
 ( env $L0 bash $PAGE_CODE/tools/rustle_pipeline.sh assemble --seed-pool $2 --as-table $b.as_table.tsv --bam $b --fasta $f --out $N/run/$n/$1/x --threads 36 --bin $PAGE_BIN > $N/run/$n/$1.log 2>&1; e=$?; echo "$1 exit $e $SECONDS s $(grep -c -P '\ttranscript\t' $N/run/$n/$1/x.gtf)"; [ $e = 0 ] && touch $N/run/$n/$1.ok ) & done; wait
# reads: all, with an exact tie of the best score (ms), of these the spliced ones
awk -F'\t' '!/^#/{t++; if($4>1&&$7==$8){e++; s+=$11}} END{print "reads",t,e+0,s+0}' $b.as_table.tsv > $N/run/$n/reads.txt; cat $N/run/$n/reads.txt
