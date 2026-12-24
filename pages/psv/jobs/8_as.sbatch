#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 04:00:00 -J psv_as
# the AS subtab: the alignments of jobs 1, 2, 5, 6 scored again with AS in place of ms (same primary, nothing mapped) -> $PSV_AS_RUN, ../tables_as. 7 min
set -uo pipefail; MS=${PSV_RUN:?run root of jobs 1-7}; : "${PSV_AS_RUN:?run root for AS}"; source ${SLURM_SUBMIT_DIR:-.}/env.sh; T=$(realpath $J/../tables_as)
: "${PSV_REAL_READS:?}" "${PSV_REAL_BAM:?}" "${PSV_WTC11_BAM:?}" "${PSV_A119B_BAM:?}" "${PSV_HG002_BAM:?}"; export PSV_REAL_READS PSV_REAL_BAM PSV_TAG=AS PSV_RUN=$PSV_AS_RUN
mkdir -p $PSV_RUN/{full,tops,real,self,own}; ln -sfn $MS/tpl.pkl $PSV_RUN/tpl.pkl; ln -sfn $MS/own/own.tsv $PSV_RUN/own/own.tsv; ln -sf $MS/self/{mat,pat}.{bam,fa} $PSV_RUN/self/
for d in $MS/full/*/; do ln -sfn $d $PSV_RUN/full/$(basename $d).d; done; cd $PSV_RUN/full
python3 $J/sweep.py --selftest && python3 $J/tops.py --selftest || exit 1
sc() { local x=$1; for i in $(seq 0 23); do python3 $J/sweep.py score $PSV_RUN/tpl.pkl $x.d/a.bam $x.p$i $i 24 || echo "FAILED $x $i" & done; wait
  { head -1 $x.p0; for i in $(seq 0 23); do tail -n +2 $x.p$i; done; } > $x.tsv; rm $x.p[0-9]*; echo "$x $(wc -l < $x.tsv) $SECONDS s"; }
ls -d *.d | sed 's/\.d$//' | { while mapfile -t -n 3 b && [ ${#b[@]} -gt 0 ]; do for x in "${b[@]}"; do sc $x & done; wait; done; }
cd ../tops; tp() { local x=splice_hq.$1; for i in $(seq 0 17); do python3 $J/tops.py $PSV_RUN/tpl.pkl ../full/$x.d/a.bam $x.p$i $i 18 || echo "FAILED tops $x $i" & done; wait; cat $x.p[0-9]* > $x.tsv; rm $x.p[0-9]*; echo "tops $x $(wc -l < $x.tsv) $SECONDS s"; }
for g in "0 0.001 0.005 0.01" "0.02 0.05 0.10 0.15"; do for r in $g; do tp $r & done; wait; done
cd ../real; python3 $J/real_hg.py > hg_truth.tsv & python3 $J/gaps.py $PSV_WTC11_BAM 1 WTC11_r1.tsv & python3 $J/gaps.py $PSV_A119B_BAM 20 A119b.tsv & python3 $J/gaps.py $PSV_HG002_BAM 20 HG002.tsv &
( cd ../self; for h in mat pat; do for i in $(seq 0 29); do python3 $J/self.py score $h $h.bam $h.p$i $i 30 || echo "FAILED self $h $i" & done; done; wait; cat mat.p* pat.p* > self.tsv; rm mat.p* pat.p*; python3 $J/self.py table > table.txt ) &
wait; echo "real + self $SECONDS s"; wc -l *.tsv
cd $PSV_RUN; for s in data dots; do python3 $J/$s.py $T || echo "FAILED $s"; done; python3 $J/agg.py full/*.tsv > agg.txt; python3 $J/why.py > why.txt 2>&1; tail -20 why.txt; cat self/table.txt; ls -la $T | wc -l; echo "done $SECONDS s"
python3 $J/table_numbers.py $T/page.json real/hg_truth.tsv   # update build/as_text.py from this, why.txt and self/table.txt
