#!/bin/bash
#SBATCH -p singlenode -N 1 --time 01:30:00
# row 2444 step 7 (goal step 3): step7.sbatch TAG   real near-tied reads the truth decides: M5 / M6 (ms band) and M8 / M9
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; E=$W/r2440_near_tie_psv/$t; O=$J/real_$t; mkdir -p $O; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1 NEAR_TIE_BAND=ms
case $t in kb) FA=$W/genomes/GGO/GGO.fa; B=$W/reads/GGO/GGO_KB3781_fib_mm.bam;; hg) FA=$HOME/data/hg002/hg002.pat.fa; B=$W/stage/hg002.pat.bam;; esac
T=$HOME/Rustle/bench/copies_families/near_tie_psv.py
python $T --selftest && python realign.py --selftest && python real.py --selftest || exit 1
$HOME/.pixi/bin/time -f "TIME $t realign %e s" python realign.py $t $FA $E/sel.bam - $O/realign.tsv 72 || { echo "realign FAILED"; exit 1; }
$HOME/.pixi/bin/time -f "TIME $t near_tie_psv %e s" python $T $E/sel.bam $B $W/r2429_family_sites/$t/g.copies.ties.tsv.gz $O/assign_ms.tsv 72 || { echo "tool FAILED"; exit 1; }
python real.py $t $O/assign_ms.tsv $O/realign.tsv
echo "done $SECONDS s"
