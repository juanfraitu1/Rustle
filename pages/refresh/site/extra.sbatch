#!/bin/bash
#SBATCH -N1 -n1 -c 72 -t 02:00:00
# tables made by hand steps: agree, whole, whole_own, threshold (submit from comparison/jobs/quant, after 5_wtc, the comparison runs and the simulation tables)
set -u; source ../env.sh; J=$PWD/..; export PATH=$PAGES_PATH:$PATH PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; Q=$PAGES_RUNS/quant/out; I=$PAGES_DATA/iq_polya_rerun_2026-12-25
for n in $(cut -f1 ../samples.tsv); do IFS=$'\t' read _ ST FL IQ _ < <(row tools.tsv $n); python3 agree.py $n $PAGES_RUNS/runs/$n/pri/x.final.gtf $ST $FL $IQ > $Q/agree.$n.log 2>&1 || echo "agree $n FAILED" & done
for t in HSA GGO PTR PPA PPY PAB; do IQ_RERUN=$I python3 whole.py $t > $Q/whole.$t.log 2>&1 || echo "whole $t FAILED" & done
for t in dme mmu dre sce; do RUN=$SIMRUN SETS=$I/sim/sets.tsv python3 whole_own.py $t > $Q/whole_own.$t.json 2> $Q/whole_own.$t.log || echo "whole_own $t FAILED" & done
python3 threshold.py $Q/threshold.json || echo "threshold FAILED"; wait; ls -la $Q; echo "finished $SECONDS s"
