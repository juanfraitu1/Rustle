# name | group | bam | genome | truth | keep | rules (primary) gtf | rules + ties gtf | as_table
. /anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/rules_run/env
C=$PAGES_RUNS; J=$RUSTLE_REPO/pages
{ while IFS=$'\t' read -r n t b f r g; do case $n in ''|\#*) continue;; esac
    eval "echo \"$n|real|$b|$f|$r|-|$C/runs/$n/pri/x.final.gtf|$C/runs/$n/def/x.final.gtf\""; done < $J/comparison/jobs/samples.tsv
  while IFS=$'\t' read -r n b f r q; do case $n in ''|\#*|wtc*) continue;; esac
    eval "echo \"sim_$n|sim|$C/quant/run/$n/x.bam|$f|$C/quant/run/$n/truth.gtf|-|$C/quant/run/$n/rP/x.final.gtf|$C/quant/run/$n/rM/x.final.gtf\""; done < $J/comparison/jobs/quant/samples.tsv
  while IFS=$'\t' read -r n g b f r k; do case $n in ''|\#*|OR6737) continue;; esac
    k0=real; case $n in dme|mmu|dre) k0=sim;; esac
    eval "echo \"$n|$k0|$PAGE_RUN/bam/$n.bam|$f|$r|$k|$PAGE_RUN/rules/$n/base/x.final.gtf|$PAGE_RUN/rules/$n/own0/x.final.gtf\""; done < $PAGE_SETS
} > sets.txt
