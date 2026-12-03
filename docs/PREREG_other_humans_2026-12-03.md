# PREREG row 2086: HG002's reads on eight haplotypes of four other humans (2026-12-03; goal step 3)

Registered before any result of this row AND before row 2085's result was read (its job was running).
Goal `docs/GOAL_close_assembly_2026-12-03.md`, step 3. Rules 2 of row 2085, frozen (`OGS_RULES=2`, mode `third`).
Workspace `~/ws/r2086_other_humans`.

## Question
With one rule, how does the share of HG002's family reads placed right change from reference to reference, and do the
same families fail on every reference?

## Data
- Reads and origin: HG002, as row 2085's D1 (haplotype alignments of row 2077; origin copies and flanks of row 2085).
- References: the maternal and paternal assemblies of HG00438, HG02257, HG03516, HG01891 (`hprc_panel_2026-12-01`,
  downloaded for row 2033; unseen by this method). For each: copies from the human cDNAs, HG002's family reads mapped with
  row 2077's parameters, counterparts of HG002's maternal and paternal copies from their flanks.
- These assemblies are contig-level, not telomere-to-telomere: a duplicated region broken or collapsed there counts
  against the reference. That is part of what "an assembly of another individual" is, and it is said with the result.

## Gates
Per reference: >= 1,000 copies found; scored share >= 0.80. A reference that fails a gate is not read.

## Bars
- B1: right >= 0.98 on at least 6 of the 8 references (those that pass the gates; fewer than 6 passing = not read).
- B2: among families (>= 50 scored reads) under 0.98 on at least one reference, at least half are under 0.98 on at least
  half of the references (the failures belong to the family, not to one reference).
- Reported: the per-reference figure with and without HLA class I, wrong v absent v off a copy, the families that fail
  on every reference, and CHM13 (row 2085's D1) beside them.

## Prediction
Gates hold. B1 FAILS: I expect 0.96-0.98 on most, lower than CHM13, because of absent or broken copies in contig-level
assemblies. B2 holds.

## Reading
B2 holds -> "close enough" is a property of a short list of families, and the list is given. B1 holds as well -> the
overall figure does not depend on the reference chosen. B1 fails -> the figure depends on the quality or the content of
the reference; the split wrong / absent / off a copy says which.

## Current state (2026-12-03, jobs 4537579 and 4537651)
Two references (HG03516 maternal, HG01891 paternal) were killed for memory in the first job (eight genome indexes at
once) and re-run alone with the same code and rules.

| reference | reads scored | right | wrong copy | absent | off a copy |
|---|---|---|---|---|---|
| CHM13 (row 2085, beside) | 125,509 | 0.9946 | 597 | 5 | 79 |
| HG01891 maternal | 122,893 | 0.9907 | 895 | 12 | 235 |
| HG03516 maternal | 109,910 | 0.9890 | 909 | 19 | 285 |
| HG02257 paternal | 123,192 | 0.9872 | 1,287 | 0 | 289 |
| HG01891 paternal | 120,407 | 0.9853 | 311 | 1,234 | 228 |
| HG02257 maternal | 123,594 | 0.9815 | 1,988 | 0 | 300 |
| HG00438 paternal | 124,018 | 0.9812 | 2,116 | 10 | 205 |
| HG03516 paternal | 120,598 | 0.9799 | 2,240 | 3 | 185 |
| HG00438 maternal | 121,710 | 0.9722 | 1,362 | 1,382 | 641 |
Gates hold (scored share 0.845-0.936).
- B1 HOLDS: 6 of 8 at >= 0.98 (I predicted a failure).
- B2 HOLDS: 28 families under 0.98 somewhere, 16 on at least half of the references.
- 129 families have >= 50 reads on every reference; 109 are never under 0.98; three are under 0.98 on every reference:
  NBPF (0.78-0.92), NPIP (0.44-0.91), RGPD (0.78-0.97).
- Often but not always: FAM156A / B (0.51 on five), TCAF2 (0.00 on three), OR2T, NOMO1, LRRC37A, AGAP, ANKRD36,
  ZNF431 / 626, HLA-DRB.
Reading (registered): "close enough" is a property of a short list of families, and the overall figure does not depend
much on which human assembly is used (0.972-0.995), although these eight are contig-level.
Files: `~/ws/r2086_other_humans/*.txt`, `across.txt`.
