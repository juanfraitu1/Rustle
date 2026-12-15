#!/bin/bash
#SBATCH -p singlenode -N 1 --time 01:00:00
# row 2444 step 6 (goal step 2): step6.sbatch APE   plant (seed 2445), align, count test, on one ape sample's default run (apes/APE)
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; J=$W/r2444_similar_copy_psvs; t=$1; O=$J/ape_$t; mkdir -p $O; cd $J
export PATH=$HOME/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin:$HOME/.pixi/bin:$PATH PYTHONDONTWRITEBYTECODE=1
FA=$W/genomes/$t/$t.fa; GTF=$J/apes/$t/g.multicopy.gtf
[ -s $GTF ] && [ -s $J/apes/$t/g.fam.copies.tsv ] || { echo "$t: default run incomplete, not planted"; exit 1; }
python plant_tiers.py --selftest && python score4.py --selftest || exit 1
python plant_tiers.py $t $FA $O 150 2445 || exit 1
minimap2 -ax splice:hq -uf --eqx -Y -N 50 -p 0.1 --secondary=yes -t 72 $FA.splice.I8G.mmi $O/reads.fq 2> $O/mm2.log | samtools sort -@ 16 -o $O/planted.bam - && samtools index $O/planted.bam || { echo "align FAILED"; exit 1; }
$HOME/Rustle/target/release/as_table --bam $O/planted.bam --out $O/as_table.tsv --threads 72 > $O/as_table.log 2>&1 || { echo "as_table FAILED"; exit 1; }
python $HOME/Rustle/tools/recurrence_test.py $GTF $O/planted.bam $O/as_table.tsv $FA $O/sequences.tsv --threads 72 --editing 2 --ties $O/copies.ties.tsv.gz > $O/recurrence.log 2>&1 || { echo "recurrence_test FAILED"; tail -5 $O/recurrence.log; exit 1; }
tail -1 $O/recurrence.log; python score4.py $O/sequences.tsv $O/haps.fa $O/planted.tsv $O/reads.fq
echo "done $SECONDS s"
