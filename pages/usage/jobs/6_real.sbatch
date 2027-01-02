#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 04:00:00 -o /anvme/workspace/v138da13-rustle/pages_runs/usage2/log/%x.%j.out
# stem cells v endoderm and the nine replicate splits: usage with the junction level and rMATS's model, on the pooled assembly of the LRGASP tab
set -uo pipefail; W=/anvme/workspace/v138da13-rustle; . /anvme/workspace/v138da13-rustle/pages_runs/usage/jobs/env.sh; N=$W/pages_runs/usage2; O=$N/real; cd $O; Q=/anvme/workspace/v138da13-rustle/pages_runs/usage/real; B=/anvme/workspace/v138da13-rustle/pages_runs/lrgasp/run; export RUSTLE_BIN=$N/bin/old; P=$N/code/tools/rustle_pipeline.sh
ln -sfn $Q/x.counts.tsv x.counts.tsv; ln -sfn $Q/x.counts.shared.tsv x.counts.shared.tsv; ln -sfn $(readlink -f $Q/x.final.gtf) x.final.gtf; ln -sfn $B/pooled/x.pooled.bam.as_table.tsv x.molecules.tsv; ln -sfn $B/pooled/x.pooled.bam.as_table.tsv.asbin x.molecules.tsv.asbin
X=$HOME/.pixi/envs/rmats/rMATS/rMATS_C/rMATSexe; mkdir -p shared
de() { echo "sample condition bam"; for x in $1; do echo "$x A $B/$x/x.bam"; done; for x in $2; do echo "$x B $B/$x/x.bam"; done; }
de "h1_1 h1_2 h1_3" "de1 de2 de3" > h1de.txt
for c in wtc:wtc h1:h1_ de:de; do n=${c%:*} p=${c#*:}; de "${p}1 ${p}2" ${p}3 > $n.1.txt; de "${p}1 ${p}3" ${p}2 > $n.2.txt; de "${p}2 ${p}3" ${p}1 > $n.3.txt; done
run() { bash $P usage $O/x $1.txt $O/$1 --contrast B:A --threads $2 --rmats $X > $1.log 2>&1 || echo "$1 FAILED $(tail -2 $1.log)"; echo "$1 $SECONDS s"; }
run h1de 72; for n in wtc h1 de; do ( run $n.1 24; for k in 2 3; do mkdir -p $n.$k/junctions; cp -p $n.1/junctions/* $n.$k/junctions/; run $n.$k 24; done ) & done; wait; ls h1de; echo "done $SECONDS s"
