# PREREG: does graph-to-graph similarity separate a family from its older relatives? (register 2036, 2026-12-01)

## Current state
Registered before any result. RUN 2026-12-01 (job 4528303): A1 and A2 fail on all three samples (junction AUC 0.52 / 0.70 / 0.70; identity 0.57 / 0.71 / 0.75). `r2036_graph_pair_similarity/SAMPLE.txt`, `SAMPLE.pairs.tsv`. `bench/o2_truth/graph_pair_similarity.py`, workspace `r2036_graph_pair_similarity` (reads row
2035's sequences, alignments and edges).

## Question (user, 2026-12-01: "what if we did a graph to graph alignment?")
Row 2035's exon edges link real relatives but chain families through OLDER relatives. A graph-to-graph comparison of two
loci (corresponding exons, shared junctions, shared isoform chains) is worth using as the weight of an edge only if it is
lower between older relatives than inside a family, and only if it does that better than plain sequence identity.

## Method
- Each locus = its merged exons (nodes), the junctions its isoforms use (edges), its isoforms (paths).
- Exon correspondence between two linked loci from the base-level alignment of their joined exons (aligned bases >= half of
  the shorter exon).
- Per linked pair of row 2035 (spliced edges): E (corresponding exons / exons of the smaller locus), J (junctions of the
  locus with fewer junctions that the other also has, between corresponding exons), P (1 when a whole isoform chain of one
  maps onto an isoform chain of the other), ID (matches / aligned length).
- Truth per protein-coding gene pair, as `pairscore.py`: SAME (Compara paralogues at the default level), OLDER (related at
  any level, or one HGNC group), UNRELATED. One row per gene pair (its best-identity locus pair).
- Samples: A119b, HG002, WTC11 r1 (row 2035's runs).

## Claims, each sample
- A1: the junction score J separates SAME from OLDER with AUC >= 0.80.
- A2: J's AUC is at least 0.03 above ID's (the graph adds to sequence identity).
Graph-to-graph similarity is worth carrying into the clustering only if both hold on all three.

## Predictions
Both FAIL. Exon structure is conserved between paralogues far older than the family level, so J will be high for SAME and
OLDER alike (AUC about 0.6), while identity separates them by age (AUC about 0.85).
