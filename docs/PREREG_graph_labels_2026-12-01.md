# PREREG: a tighter family from the all-isoform graph, with fusions and pseudogenes as labels (register 2029, 2026-12-01; DEVELOPMENT)

## Current state
Registered before any result. RUN 2026-12-01 (login node, seconds, from row 2028's graphs): T1-T4 all fail; `r2029_graph_labels/SAMPLE.txt`, `SAMPLE/NAME.labels.tsv`; the judge was corrected once after the first run (`first_run/`). `bench/o2_truth/graph_recruit.py labels`, workspace `r2029_graph_labels`.

## Question (user, after row 2028)
Use the all-isoform exon graph to tighten the family definition, and give gene fusions and pseudogenes a place in it instead
of counting them as errors.

## Rule (on row 2028's graphs; core = nodes that a quarter of the other seed loci walk)
- MEMBER: a locus with an isoform that has >= 0.30 of its bases on the core.
- FUSION: no such isoform, but an isoform carrying >= 200 core bases (family exons inside a transcript that is mostly
  something else). Attached to the family, not a member.
- DROPPED (the tightening): a locus of the stage's family that is neither (shares no exon with the family).
- Member subtypes: UNSPLICED (every isoform single-exon), PARTIAL (carries under half the core bases a typical member
  carries), FULL.
- Judge: gene names. named (pattern), relative (`chm13.related`, readthrough excluded), READTHROUGH PARTNER (the annotation
  links it by a readthrough relation to a named gene or a relative), outsider.
Samples: the five human samples of row 2028 (all seen: development). NPIP is judged; TBC1D3 and GOLGA8 on A119b are reported.

## Claims (NPIP, each of the five samples unless said)
- T1 tightening is safe: no dropped locus is on a named gene or a relative, and no named gene loses its member label
  against row 2028 arm B.
- T2 fusions: pooled over the samples, >= 0.50 of the annotated genes labelled FUSION are named, relatives or readthrough
  partners.
- T3 with readthrough partners allowed as members: >= 0.90 of member genes are named, relatives or readthrough partners.
- T4 pseudogenes: PARTIAL members are annotated pseudogenes more often than FULL members (pooled).

## Predictions
T1 holds. T2 fails (the fusion label mostly catches PKD1 / SMG1 pseudogene neighbours, which the annotation does not link to
NPIP). T3 holds on A119b, HG002, WTC11 r2 and fails on WTC11 r1 and r3 (PKD1, PKD1P6 are members by the rule). T4 holds weakly.
