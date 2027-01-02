#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 05:00:00 -o /anvme/workspace/v138da13-rustle/pages_runs/usage/log/%x.%j.out
# H1 v endoderm and the replicate splits on the pooled assembly of this run (the other tools' tables are the stored ones); then the junction level
set -uo pipefail; . /anvme/workspace/v138da13-rustle/pages_runs/usage/jobs/env.sh; Q=$W/pages_runs; D=$N/real; cd $D; S="wtc1 wtc2 wtc3 mix1 mix2 mix3 h1_1 h1_2 h1_3 de1 de2 de3"; PB=$Q/lrgasp/run
cp $PB/pooled/u/x.final.gtf rustle.gtf; ln -sfn rustle.gtf x.final.gtf
$RUSTLE_BIN/rustle sample-counts --threads 72 --gtf rustle.gtf --bam $(for s in $S; do echo -n "$PB/$s/x.bam,"; done | sed 's/,$//') --samples ${S// /,} --share-ties --shared x.counts.shared.tsv --out x.counts.tsv 2> x.samples.log || { echo "counts FAILED"; exit 1; }; cp x.counts.tsv rustle.counts.tsv; echo "counts $SECONDS s"
for t in flair isoquant rustle stringtie; do
  bash $J/tests.sh $t.counts.tsv $D/h1de/$t h1_1,h1_2,h1_3 de1,de2,de3 &
  for c in wtc:wtc1:wtc2:wtc3 h1:h1_1:h1_2:h1_3 de:de1:de2:de3; do IFS=: read n a b c3 <<< $c
    bash $J/tests.sh $t.counts.tsv $D/null/$n.1/$t $a,$b $c3 & bash $J/tests.sh $t.counts.tsv $D/null/$n.2/$t $a,$c3 $b & bash $J/tests.sh $t.counts.tsv $D/null/$n.3/$t $b,$c3 $a & done; wait; echo "$t $SECONDS s"; done
python3 $J/score.py events && python3 $J/example.py && python3 $J/score.py null || echo "score FAILED"; echo "done $SECONDS s"
