# PREREG: multimapping-read candidates filtered by locus coverage (register 2070, 2026-12-02)

## Current state
Registered before any result.

## Question (user /goal, 2026-12-02, after rows 2067 / 2069)
More members found AND fewer unrelated recalled. Rows 2067 / 2069: intron-inclusive locus coverage removes unrelated pairs
(precision 0.60-0.92) but finds no new members; it is a FILTER, not a source. Row 1915: multimapping reads reach members
(A119b union recall 0.92) at low precision (0.23-0.27); rows 1772 / 1773: reads are a near-complete CANDIDATE list for
sibling loci, not a locus-finding rule. This row joins the two: reads propose, coverage disposes.

## Arm R (`exon_families.py families PREFIX SPANS.paf 0.30 0.30 CAND.paf`)
Row 2067's G, plus an edge for every read-candidate pair whose locus coverage is >= 0.30 (the gate's own bar: no new
threshold) and which does not overlap on the genome.
- Candidates: `tools/member_discovery.py RUN.gtf BAM OUT --as-table BAM.as_table.tsv --exclude satellite_only.bed`, row
  1915's defaults (>= 5 reads, >= 100 bases, AS ratio >= 0.3); pair = (source locus, assembled locus at the place); places
  without an assembled locus are not used (no locus, no span).
- Coverage: whole spans (introns included, repeats as N) of every locus in a candidate pair, minimap2 `-c -X -x asm20 -N 50
  -p 0.1` all against all, filtered to the candidate pairs; the lower of the two loci, as rows 2037 / 2067.
Single-exon loci are included here (a read source can be either).

## Samples, scoring
As row 2067: A119b, HG002, WTC11 r1, held-out WTC11 r3 (their own BAMs and score tables). `pairscore.py` default level,
same-symbol pairs set aside; members placed = distinct genes in hit pairs. Compared with B (row 2035), G (row 2067) and the
`families` stage. Wall limit 4 h for the job (the A119b read pass took 54 min in row 1915); a sample not finished FAILS.

## Claims, each sample
- R1 more members: members placed (R) >= members placed (B).
- R2 fewer unrelated: R precision >= B precision + 0.10.
- R3 the reads add members: members placed (R) >= members placed (G) + 5% of G's.
Goal met = R1 and R2 on all four samples.

## Predictions
R2 holds on all four. R3 holds on all four. R1: holds on the WTC11 samples (B's members there are few and reads reach most),
FAILS on A119b (B's chained 5,265-locus component holds members no read pair links at 0.30). Headline fails on A119b only.
