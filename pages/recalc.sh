#!/bin/bash
# pages/recalc.sh TAB... [--go]: recalculate the tables of a tab of the public page after a Rustle default changed.
# Without --go it only prints the jobs. Tabs: rules steps simulations lrgasp comparison soto (psv and trees: see their HOWTO).
# Each tab's jobs read their paths from the environment (see the tab's HOWTO and jobs/env or config file) and stop when
# one is missing. A step that waits for earlier jobs is submitted with --dependency=afterok.
# When the jobs are done: build (python3 pages/site.py OUT), read the page, then  python3 pages/check.py --stamp TAB
# and commit tables + measured.tsv. Texts that quote numbers or defaults are typed in the builders: each HOWTO lists them.
# State 2026-12-22: the job scripts were ported from the cluster workspace and mostly only syntax-checked in this form.
set -euo pipefail; H=$(cd "$(dirname "$0")" && pwd); GO=0; TABS=()
for a in "$@"; do [ "$a" = --go ] && GO=1 || TABS+=("$a"); done
[ ${#TABS[@]} -gt 0 ] || { sed -n 2,4p "$0"; exit 2; }
sub() {  # sub DEPENDENCY_IDS sbatch-arguments... -> prints the job id
  local dep=$1; shift
  if [ $GO = 1 ]; then sbatch --parsable ${dep:+--dependency=afterok:$dep} "$@"; else echo "  sbatch ${dep:+--dependency=afterok:<the jobs above> }$*" >&2; echo 0; fi
}
join() { local IFS=:; echo "$*"; }
for t in "${TABS[@]}"; do echo "== $t" >&2; case $t in
  rules) cd "$H/pseudocode/rules/jobs"; ids=()
    for s in dme mmu dre es heart OR6737; do ids+=("$(sub '' -J $s arms.sbatch)"); done
    sub "$(join "${ids[@]}")" -J rules_score score.sh ;;
  steps) cd "$H/pseudocode/steps/jobs"; sub '' -J steps steps.sbatch; sub '' -J A119b fair.sbatch; sub '' -J OR6737 fair.sbatch
    echo "  then edit ../index.html by hand from the outputs (../counts.txt); check all.log for 'multi-copy extension FAILED'" >&2 ;;
  simulations) cd "$H/pseudocode/simulations/jobs"; ids=()
    for n in dme mmu dre es heart sce; do ids+=("$(sub '' -J $n 01_rustle_set.sbatch)"); done
    sub "$(join "${ids[@]}")" 02_tables.sbatch
    for n in dme mmu dre es heart sce; do sub "$(join "${ids[@]}")" -J $n 03_multimap.sbatch; done ;;   # tab Assembly and quantification
  lrgasp) cd "$H/pseudocode/lrgasp/jobs"; ids=()
    for n in wtc es hsim msim; do ids+=("$(sub '' -J c1_$n 02_c1.sbatch $n)"); done
    for n in hsim msim wtc1 wtc2 wtc3 mix1 mix2 mix3 h1_1 h1_2 h1_3 de1 de2 de3; do ids+=("$(sub '' -J q_$n 03_quant.sbatch $n)"); done
    p=$(sub "$(join "${ids[@]}")" 04_pooled.sbatch); b=$(sub "${ids[1]}" -J busco_u 06_busco.sbatch u); sub "$p:$b" 05_tables.sbatch ;;
  comparison) cd "$H/comparison/jobs"; ids=()
    while IFS=$'\t' read -r stem _; do case $stem in ''|\#*|stem|STEM) continue ;; esac
      r=$(sub '' -J $stem 1_rustle.sbatch); ids+=("$(sub "$r" -J $stem 3a_score.sbatch)" "$(sub "$r" -J $stem 3b_fair.sbatch)")
    done < samples.tsv
    sub "$(join "${ids[@]}")" 4_reduce.sbatch
    echo "  multimapper tab and quant tab: by hand, steps 2 (3c, 3d) and 4 of comparison/HOWTO.txt" >&2 ;;
  soto) cd "$H/soto/jobs"; a=$(sub '' 1_assemble.sbatch); sub "$a" 2_tables.sbatch ;;
  *) echo "no recalculation recipe for '$t' (see its HOWTO)" >&2; exit 2 ;;
esac >/dev/null; done
[ $GO = 1 ] || echo "(nothing submitted; add --go)" >&2
