# PREREG: can locus coverage FIND members the exon links miss? (register 2069, 2026-12-02)

## Current state
Registered before any result.

## Question (user /goal, 2026-12-02, after row 2067)
Row 2067: the intron-inclusive locus coverage gate (G, >= 0.30) cuts false pairs 5-14 fold but loses members (K2 failed on
all four samples), and its add arm found no new member gene, because it only linked loci already in spliced exon edges. The
goal asks for MORE members found AND fewer unrelated recalled.

## Arm M (`exon_families.py families PREFIX SPANS.paf 0.30 0.50 ADD.paf`)
G of row 2067, plus an edge between ANY spliced locus (>= 2 exons) and a locus of the spans set (loci in a spliced exon edge
of row 2035) when their locus coverage (whole spans, introns included, repeats as N, the lower of the two) is >= 0.50 and
they do not overlap on the genome. ADD.paf = minimap2 `-c -X -x asm20 -N 50 -p 0.1` of every spliced locus's span (query)
against the spans set (target). Thresholds fixed by row 2067 (not tuned). Single-exon loci are not added (shortcut).

## Samples, scoring
A119b, HG002, WTC11 r1, held-out WTC11 r3 (as row 2067). `pairscore.py` default level, same-symbol pairs set aside; members
placed = distinct genes in hit pairs. Compared with row 2067's B (row 2035, no coverage) and G. Wall limit 3 h for the job;
a sample not finished by then FAILS.

## Claims, each sample
- M1 more members: members placed (M) >= members placed (B).
- M2 fewer unrelated: M precision >= B precision + 0.10.
- M3 new members are right: members placed (M) > members placed (G) on every sample.
"Coverage finds more members and recalls fewer unrelated" = M1 and M2 on all four samples.

## Predictions
M2 holds on all four (G's precision gain is large and the 0.50 bar is strict). M3 holds on three of four. M1 FAILS on
A119b and HG002 (B's chained components hold many members that are not linked to anything by 0.50 span coverage); on the
WTC11 samples a coin toss. Headline fails.
