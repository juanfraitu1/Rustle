#!/bin/bash
# components.sh : families by connected components against MCL, on the runs rest/fam of pages_runs_2026-12-29c
W=/anvme/workspace/v138da13-rustle; O=$W/step_effect_2027-01-02; R=$W/pages_runs_2026-12-29c; . $W/r1662_edgemiss/env.sh; . $W/r2642_dna_family_wise/truth.sh; export DENOVO_GGO_GFF
for a in a1:A119b:human hg:HG002_kinnex.t2t:human or:OR6737:gorilla kb:GGO_KB3781_fib_mm:gorilla; do IFS=: read s n q <<< $a; f=$R/rest/fam/$s/base; g=$O/graph/$n
  sd=$(awk -F'\t' '$1=="sd_down_weight_bed"{print $2}' $f/x.fam.params.tsv); sdo=(); [ -s "$sd" ] && sdo=(--sd-down-weight-bed $sd)
  $R/bin/rustle mcl-families --paf $f/x.fam.loci.gated.paf --gff $f/x.fam.loci.gff3 --min-exonic-bp 1 --min-shared-exon-frac 0.0 --min-exon-share 0.5 --inflation 2.0 "${sdo[@]}" --dump-graph $g.graph.tsv --out $g > $g.log 2>&1 || { echo "$n FAILED"; tail -3 $g.log; continue; }
  cmp $g.clusters.tsv $f/x.fam.clusters.tsv && echo "$n clusters identical to the run"
  python3 $O/components.py $g.graph.tsv $f/x.fam.loci.gff3 $g.clusters.tsv $g
  for k in comp mcl; do $R/bin/rustle pair-score --species $q --gtf $R/rest/famscore/gtf/$n/truth.gtf $g.$k.tsv > $g.$k.score 2>&1; tail -1 $g.$k.score | cut -f2-; done; tail -1 $R/rest/famscore/score/$n/base.score | cut -f2-
done
