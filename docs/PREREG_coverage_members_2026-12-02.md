# PREREG: can locus coverage FIND members the exon links miss? (register 2069, 2026-12-02)

## Current state
Registered before any result (the `-X` note under Arm M was corrected before the run). RUN 2026-12-02: M1 FAILS on all four (predicted on A119b and HG002): members placed B / G / M A119b 491 / 376 / 386, HG002 225 / 153 / 156, WTC11 r1 151 / 88 / 90, held-out WTC11 r3 157 / 98 / 98. M2 HOLDS on all four: precision B -> M 0.652 -> 0.917, 0.628 -> 0.911, 0.273 -> 0.690, 0.269 -> 0.595 (recall 0.656 -> 0.540, 0.654 -> 0.667, 0.552 -> 0.278, 0.570 -> 0.280). M3 holds on three (+10, +3, +2), fails on WTC11 r3 (+0). Headline FAILS. Span edges from every spliced locus: 622 / 71 / 8 / 11; they restore pair recall on HG002 (0.667 at 0.911) but add at most 10 member genes. SAY: locus coverage cannot find members B does not already have; B's extra members sit in exon-linked pairs of low intron coverage (row 2037: 14-50% of same-family pairs under 0.30) or are reached only by chaining. Coverage and member recall trade off; with rows 2067 / 2069 the coverage line is closed (do not tune the 0.30 / 0.50 bars: gate relaxation class). Job 4534097 (first try 4534083 failed on a missing link, no result). `r2069_coverage_members/SAMPLE.{M,pairscore}.txt`

## Question (user /goal, 2026-12-02, after row 2067)
Row 2067: the intron-inclusive locus coverage gate (G, >= 0.30) cuts false pairs 5-14 fold but loses members (K2 failed on
all four samples), and its add arm found no new member gene, because it only linked loci already in spliced exon edges. The
goal asks for MORE members found AND fewer unrelated recalled.

## Arm M (`exon_families.py families PREFIX SPANS.paf 0.30 0.50 ADD.paf`)
G of row 2067, plus an edge between ANY spliced locus (>= 2 exons) and a locus of the spans set (loci in a spliced exon edge
of row 2035) when their locus coverage (whole spans, introns included, repeats as N, the lower of the two) is >= 0.50 and
they do not overlap on the genome. ADD.paf = minimap2 `-c -x asm20 -N 50 -p 0.1` of every spliced locus's span (query)
against the spans set (target); no `-X` (it drops pairs by name order across two files; self hits are skipped by the overlap check). Thresholds fixed by row 2067 (not tuned). Single-exon loci are not added (shortcut).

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
