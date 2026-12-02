# PREREG r2006: a parallel splice-graph path builder, and introns carried in clipped read ends (2026-11-30)

## Current state
Registered before any run. User, after row 2005: can a separate graph assembly path recover the missed chains whose introns
are all in reads (class `recombine`), and can the "invented intron" class (`part`) be countered.

## Setting
Samples and assemblies of row 2005 (WTC11 r2 = development, WTC11 r1 and KB3781 = check; RefSeq chains; `x.gtf` of row 1996).
Script `bench/o2_truth/graph_paths.py`, workspace `r2006_graph_paths_clipped_introns`. Nothing is added to the pipeline.

## Arm G: graph paths
Nodes = introns of primary alignments. Edge i -> j when >= E reads have j directly after i. A path starts at an intron that is
first in >= E reads and ends at one that is last in >= E reads. Variant T: every three consecutive introns of a path are in
one read. Paths per start capped at 500 (a start above the cap gives none, counted). NEW = paths that are no read's whole
chain and not in the assembly. E in 1, 2, 5, each with and without T.
- G1 (worth building): some setting has NEW precision (annotated / NEW) >= the precision of the sample's two-read chains
  AND recovers >= 5% of the `recombine` class, on all three samples.
- Prediction: G1 FAILS on precision everywhere (rows 1639, 1893: chains StringTie builds beyond read chains are 19% annotated
  on WTC11); recovery of `recombine` at E = 1 without T is above 30%.

## Arm C: clipped ends (descriptive)
For `part` chains whose missing introns are at an end: primary reads that end within 2 bp of the splice site next to the
first missing intron, with a soft clip >= 8 bases there whose bases next to the junction match the annotated neighbouring
exon (<= 1 mismatch in up to 20 bases).
- C1 (worth a realignment step): >= 10% of the end-missing `part` chains have >= 2 such reads at every missing end.
- Prediction: C1 FAILS (under 5%).

## Arm S: the short-exon repair inside `all` (existing switch `RUSTLE_SHORTEXONS=1`, row 1878)
`all --to assemble` on WTC11 r2 with the switch; count row 2005's missed chains now assembled, by class, and chains lost.
- Prediction: recovers under 1% of the `part` class.
