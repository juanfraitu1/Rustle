# PREREG: the family graph built and scored with every isoform (register 2028, 2026-12-01; DEVELOPMENT)

## Current state
Registered before any result. RUN 2026-12-01 (job 4528251): I1 and I3 hold (arm B, every isoform: NPIP meets both bars on five samples, 53 of 54 genes), I2 fails (arm C adds PKD1). `r2028_graph_isoforms/SAMPLE.{B,C}.txt`. `bench/o2_truth/graph_recruit.py prep-isoforms / iso-score / genes`, workspace `r2028_graph_isoforms`.

## Question (user, after row 2027)
Cohesion: the NPIP genes off the graph are the same few (NPIPA1 in three samples, NPIPB6 in two, NPIPA7). The user's idea:
use a transcript and all of its isoforms instead of one representative transcript per locus.

## Method
Rows 2025-2027 unchanged (exon sequences with repeats masked, seed = the stage's family, a node counts when a quarter of the
seed LOCI other than the scored one walk it, line 0.30, per gene, annotated relatives are members) except:
- Arm B (all isoforms): every transcript of every locus is a sequence; the graph holds all isoforms of the seed loci and
  of the candidates; a seed locus walks a node when any of its isoforms does; a gene's score = its best transcript.
- Arm C (B + the other direction): a transcript also counts by the share of the family core (the counted nodes) that it
  walks; its score is the larger of the two.
- Arm A = rows 2026 / 2027 at a quarter (one transcript per locus), as measured.
Samples: A119b, HG002, WTC11 r1, r2, r3. ALL FIVE WERE SEEN in rows 2025-2027: this row is development. No unused human sample
has NPIP expressed; a confirmation needs the gorilla samples with their own family names.

## Claims (NPIP)
- I1: arm B meets K1 (>= 0.80 of named genes on the graph) and K2 (>= 0.80 of genes on the graph are named or relatives) on
  all five samples.
- I2: arm C meets both on all five samples.
- I3: neither arm loses an NPIP gene that arm A has on the graph.

## Predictions
B recovers NPIPA1 where another isoform of it is NPIP-like, not everywhere; NPIPB6 stays off. I1 holds on four samples, not
five. C recovers NPIPA1 everywhere but brings readthrough genes (PDXDC1, PDXDC2P-NPIPB14P) onto the graph: K2 fails on one
or two WTC11 replicates, so I2 fails. I3 holds.
