#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 02:00:00 -J ps_score -o log/%x.%j.out
# scripts of rows 1802 / 1804 / 2209 (frozen snapshot), same thresholds; other tools' assemblies = pages/comparison/jobs/tools.tsv
set -uo pipefail
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$PATH PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
W=/anvme/workspace/v138da13-rustle; N=$W/pages_runs/paralog; S=$W/r1802_crosscopy_sites/snap/bench/crosscopy; DEV=$W/crosscopy_2026-11-18/dev/v3_2026-12-01/or; cd $N
genome() { case $1 in A119b|HG002*) echo CHM13;; *) echo ${1%%_*};; esac; }
fasta() { case $1 in CHM13) echo $HOME/data/chm13/chm13v2.0.fa;; *) echo $W/genomes/$1/$1.fa;; esac; }
POOL=(); TOOLS=(); bad=0
one() { x=run/$1/x; g=$(genome $1); python3 $S/calls.py $x.fam.psi.tsv $x.calls.tsv && python3 $S/site_cause.py score $x.fam.psi.tsv $x.psi.introns.tsv $x.fam.loci.gated.paf $x.gtf $(fasta $g) $x.sites.tsv; }
L=$(ls run); for n in $L; do one $n > log/sites.$n.txt 2>&1 & done; wait
for n in $L; do g=$(genome $n); x=$N/run/$n/x; echo "== $n"; cat log/sites.$n.txt; [ -s $x.sites.tsv ] || { echo "MISSING $n"; bad=1; }
  IFS=$'\t' read -r _ st fl iq _ < <(PAGES_DATA=$W envsubst '$PAGES_DATA' < $W/pages_runs/code/pages/comparison/jobs/tools.tsv | awk -F'\t' -v n=$n '$1==n')
  for f in $st $fl $iq; do [ -s $f ] || { echo "MISSING $f"; bad=1; }; done
  POOL+=($g=$x.sites.tsv); TOOLS+=($g,$x.fam.psi.tsv,$x.sites.tsv,rustle=$x.gtf,rustle_final=$x.final.gtf,stringtie=$st,flair=$fl,isoquant=$iq); done
[ $(ls run | wc -l) = 10 ] && [ $bad = 0 ] || { echo "stopped: input missing"; exit 1; }
python3 $S/site_cause.py pool --dev GGO=$DEV.sites.tsv "${POOL[@]}" > A.txt & python3 $S/tool_table.py --dev GGO=$DEV.sites.tsv "${TOOLS[@]}" > tools/T.txt &
O=$W/r2209_replicate_copy_splicing; wtc=$O/wtc1.introns.tsv,$O/wtc2.introns.tsv,$O/wtc3.introns.tsv; cd rep
python3 $W/pages_runs/code/pages/paralog_splicing/jobs/people.py $N/run/A119b A119b HG002=$N/run/HG002_kinnex.t2t/x.psi.introns.tsv WTC11=$wtc GM12878=$O/gm.introns.tsv > A119b.score.txt &
python3 $W/pages_runs/code/pages/paralog_splicing/jobs/people.py $N/run/HG002_kinnex.t2t HG002 A119b=$N/run/A119b/x.psi.introns.tsv WTC11=$wtc GM12878=$O/gm.introns.tsv > HG002.score.txt &
wait; cd ..; cat A.txt tools/T.txt rep/*.score.txt; echo "finished $SECONDS s"
