#!/bin/bash
#SBATCH -p singlenode -N1 -n1 -c 72 -t 05:00:00 -o /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/log/%x.%j.out
# H1 v endoderm and the replicate splits, on the pooled assemblies of the LRGASP tab (four tools, no annotation)
set -uo pipefail; . /anvme/workspace/v138da13-rustle/usage_page_2026-12-29/jobs/env.sh; D=$N/real; P=$LRGASP_RUN/tools/pooled; mkdir -p $D; cd $D
cp $W/usage_rerun_2026-12-28/lrgasp/x.counts.tsv rustle.counts.tsv; cp -L $W/usage_rerun_2026-12-28/lrgasp/x.final.gtf rustle.gtf
cp $P/fl_u.counts.tsv flair.counts.tsv; cp $P/fl_u.norm.gtf flair.gtf; cp $P/iq_u.counts.tsv isoquant.counts.tsv; cp $P/iq_u.norm.gtf isoquant.gtf; cp $P/st_u.norm.gtf stringtie.gtf
python3 - $P $LRGASP_RUN/run <<'P'
import sys, pysam; sys.path.insert(0, '/anvme/workspace/v138da13-rustle/usage_page_2026-12-29/jobs'); import st
P, run = sys.argv[1:]; L = 'wtc1 wtc2 wtc3 h1_1 h1_2 h1_3 de1 de2 de3'.split(); T = st.models('stringtie.gtf'); rl = {}
for l in L:
    n = s = 0
    for a in pysam.AlignmentFile(f'{run}/{l}/x.bam'):
        if a.flag & 0x900 or not a.query_length: continue
        n += 1; s += a.query_length
        if n == 200000: break
    rl[l] = s / n
print(rl); st.table(T, st.st_counts(T, {l: f'{P}/st_u.{l}.gtf' for l in L}, rl), L, 'stringtie.counts.tsv')
P
for t in flair isoquant rustle stringtie; do
  bash $J/tests.sh $t.counts.tsv $D/h1de/$t h1_1,h1_2,h1_3 de1,de2,de3 &
  for c in wtc:wtc1:wtc2:wtc3 h1:h1_1:h1_2:h1_3 de:de1:de2:de3; do IFS=: read n a b c3 <<< $c
    bash $J/tests.sh $t.counts.tsv $D/null/$n.1/$t $a,$b $c3 & bash $J/tests.sh $t.counts.tsv $D/null/$n.2/$t $a,$c3 $b & bash $J/tests.sh $t.counts.tsv $D/null/$n.3/$t $b,$c3 $a & done; wait; echo "$t $SECONDS s"; done
wc -l h1de/*.table.tsv; echo "done $SECONDS s"
