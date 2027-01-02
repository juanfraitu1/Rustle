#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 04:00:00 -o log/%x.%j.out
# arms L0 (no rule) of pages/pseudocode/rules/jobs/arms.sbatch, on primaries (L0) and with exact ties (L0own)
# The switch names are those of the copy of Rustle it runs (5f111084); a newer one stops on them and prints the new word (header of tools/rustle_pipeline.sh).
set -uo pipefail
. /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rules_run/env
N=/anvme/workspace/v138da13-rustle/ties_and_rules_2026-12-31; n=$SLURM_JOB_NAME
IFS='|' read _ k b f r x p d < <(grep "^$n|" $N/sets.txt)
export RUSTLE_PTC=0
L0="RP_ASM_JUNCTIONS=majority RUSTLE_MIN_CHAIN_READS=1 RUSTLE_DUP_COUNT=0 RUSTLE_POLISH_JUNCTION_SNAP=off RUSTLE_POLISH_JUNCTION_RATIO=0 RUSTLE_POLISH_ISOFORM_FRACTION=0 RUSTLE_POLISH_SPLICED_SHARE=0 RUSTLE_POLISH_ISM_RATIO=0 RUSTLE_POLISH_RETAINED_RATIO=0 RUSTLE_POLISH_TSS=off RUSTLE_TRUNC5_RATIO=0 RUSTLE_FINAL_SUBCHAIN=off RUSTLE_CHAINSCORE=0 RUSTLE_FRAC_RESCUE=0 RUSTLE_END_RESCUE=0 RUSTLE_ONEREAD=0 RUSTLE_FAMILY_MEMBERS=0"
for a in "L0 primary" "L0own own"; do set -- $a; mkdir -p $N/run/$n/$1
 ( env $L0 bash $PAGE_CODE/tools/rustle_pipeline.sh assemble --seed-pool $2 --as-table $b.as_table.tsv --bam $b --fasta $f --out $N/run/$n/$1/x --threads 36 --bin $PAGE_BIN > $N/run/$n/$1.log 2>&1; e=$?; echo "$1 exit $e $SECONDS s $(grep -c -P '\ttranscript\t' $N/run/$n/$1/x.gtf)"; [ $e = 0 ] && touch $N/run/$n/$1.ok ) & done; wait
# reads: all, with an exact tie of the best score (ms), of these the spliced ones
awk -F'\t' '!/^#/{t++; if($4>1&&$7==$8){e++; s+=$11}} END{print "reads",t,e+0,s+0}' $b.as_table.tsv > $N/run/$n/reads.txt; cat $N/run/$n/reads.txt
