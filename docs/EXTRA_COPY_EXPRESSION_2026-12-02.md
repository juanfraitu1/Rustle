# Expression from copies the reference lacks (HG002 vs CHM13), 2026-12-02

Answers the advisor's worry about missing / unexpressed copies, and "Not answered yet" item 5 of `ADVISOR_QUESTIONS.md`
(a sample that gains a copy), on real data. Advisor page (visual, private until shared): claude.ai artifact
"Extra copy expression" (https://claude.ai/artifact/2G92YciC7aBr7Kb9sH5ibV). Nothing here is committed yet.

## Finding
Where HG002 has more units of a local array than CHM13, at least 13-26 % of the family's reads must come from units
CHM13 lacks (5 of 12 scorable families). Reads aligned to CHM13 pile those onto the reference units. Distant single extra
copies were silent (5 of 7 with 0 reads). HG002 only.

| family | genes (CHM13) | haplotype | lower bound | units CHM13 / HG002 |
|---|---|---|---|---|
| F110 | POLR2J2 / POLR2J3, UPK3BL1 / 2 (chr7 q22) | mat | 0.258 (316 of 1,225) | 5 / 10 |
| F343 | GTF2H2, GTF2H2C (chr5, SMA region) | mat | 0.217 (993 of 4,577) | 2 / 3 |
| F37 | LRRC37A / A2 / A3, LRRC37B (chr17 q21.31) | pat | 0.195 (126 of 645) | 4 / 5 |
| F66 | RASA4, RASA4B (chr7 q22) | mat | 0.152 (110 of 722) | 4 / 6 |
| F242 | OR2T2, OR2T35 (chr1 q44) | mat | 0.134 (95 of 709) | 2 / 3 |

Scored at 0: F0, F109, F161, F18, F90 (arrays where some unit has no reads, so the bound is 0 by construction and says
nothing) and F234, F84 (distant single extras with 0 reads: truly silent). All five positive loci are known
copy-number-variable regions.

## How it was measured (row 2066, `docs/PREREG_extra_expression_fixed_2026-12-02.md`)
1. Copy counts (row 2058): each annotated CHM13 copy's span aligned (asm20) to CHM13 and to both HG002 haplotypes; hits
   with cover >= 0.80 and identity >= 0.90, merged by overlap = places. 30 of 293 families have more places on a haplotype
   than on CHM13. Checked against DNA depth first (sign agreement 0.876, bar 0.70).
2. Pairing: every CHM13 place is paired one-to-one with a haplotype place by its identity profile to all copies, with a
   penalty across chromosomes. Unpaired places are the extras; their number equals the count of step 1.
3. Reads: the family's reads (pile of the copy_phasing dump, row 2056) aligned to each haplotype, MAPQ >= 10.
4. Lower bound: in an array (one contig, gaps <= 2 Mb) holding k extras, the reads of its k least-read units. This avoids
   deciding which unit is "the extra". Scored when >= 100 reads; reading bar >= 0.10 in >= 1/3 of scorable families.

## How we got here (all report-only rows, 2026-12-02)
- Row 2062: first version, "a place holding no copy's best hit is extra": 12 of 30 families >= 0.10. Not trustworthy
  (tandem arrays, families with a handful of reads).
- Row 2063: one-to-one matching with a 0.002 ambiguity margin: 3 of 8. A hand check
  (`docs/HANDCHECK_extra_expression_1to1_2026-12-02.md`) showed the margin sits in a continuum and that CHM13 places with
  no annotated copy could not be paired (F66 pat's 0.230 was an artefact: no extra there).
- Row 2066: the fixed method above; the code reproduces all 8 hand values (gate H0).
- Row 2068 (`docs/PREREG_ape_extra_expression_2026-12-02.md`): same frozen code on the chimp T2T individual (PTR
  AG18354 LCL; reference = its own pri haplotype, extras on alt). 25 families have extras, but the cell-line library gives
  only 12,594 family reads: 2 scorable families, too few to read. F114 0.330 on 100 reads (a distant extra, at the floor).

## What may be said
- **Say:** in HG002, extra units of local arrays carry a real share of expression (lower bounds 13-26 % in 5 families,
  all known CNV regions); a reference that lacks them misplaces those reads onto its own units. Distant extras checked were
  silent.
- **Do not say:** "a third of families" or any genome-wide rate (12 scorable families, one individual); that the ape data
  agree (underpowered, not tested); that a 0 bound means an array's extras are silent.
- **Caveats:** one individual; the method was corrected after a hand check on the same data (a cleaner measurement, not a
  replication); lower bounds by design and through MAPQ >= 10; the large arrays (F3, F5, F48) had under 100 reads.

## Possible next steps (not started)
Pool the four T2T apes with the frozen method (likely still underpowered); or a deeper library of an individual with
both haplotypes assembled.
