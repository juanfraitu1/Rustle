# PREREG row 2080 (description): the reads the own genome cannot place (2026-12-03)

Registered before any count. `bench/o2_truth/own_genome_sim.py ambiguous` (self-test passes), workspace
`~/ws/r2080_ambiguous_reads`. Data and rules of row 2079 (HG002); no new mapping.

## Question (user: step 2)
Row 2079 left out 9,525 reads (7.3%) as ambiguous: the maternal and the paternal copy fit within 3 differences and their
places on CHM13 are not the same. What are they?

## What is counted
Per ambiguous read: the relation of the two haplotype copies' places on CHM13: `same copy`, `compatible` (one names a
copy that lies inside the other's array place: row 2079's rule compared the two labels literally, so these were called
ambiguous although the places agree), `same array`, `two copies of one family`, `two arrays`, `two places`,
`two families`, `undefined or absent` (a counterpart is missing). Where the CHM13 primary is (at the maternal copy's
place, the paternal's, both, neither). The difference lead (0, 1, 2). The families.

## Predictions (no bar decides anything; stated to be checked)
- D1: at least half are not really ambiguous by place (`compatible`, `same array`, `same copy`): an artefact of comparing
  a copy-level label with an array-level one.
- D2: at most 30% are two different places of one family or of two families.
- The ten largest families hold at least half.

## Use
If D1 is right, row 2079's rule should treat `compatible` places as one, and its headline is re-read with those reads
scored (reported as a correction, the registered 0.9937 stays as registered).

## Current state (2026-12-03, 1 min)
| relation of the two haplotype copies' places on CHM13 | reads | share |
|---|---|---|
| counterpart undefined or absent for one copy | 4,942 | 0.519 |
| same array (both at array level, places overlap) | 4,122 | 0.433 |
| compatible (a copy inside the other's array place) | 381 | 0.040 |
| two copies of one family | 56 | 0.006 |
| two arrays / two places / two families | 12 / 9 / 3 | 0.003 |
- D1: 4,503 (0.473) only look ambiguous: predicted >= 0.50, just under. D2: 80 (0.008) are two really different places:
  holds. Ten families hold 0.934 (EIF3C / EIF3CL 2,221; SMN1/2 1,444; NPIP 1,355; UBE2L3 / UBE2L5 1,038; FAM72 961; POM121C 747; NOMO1 649).
- Difference lead: 0 for 7,543 reads, 1 for 1,316, 2 for 666.
- CHM13 primary for the 4,503: inside both places 3,325, inside one of them 1,167, neither 11.
Reading: the 7.3% of row 2079 is not "reads the own genome cannot place". About half is my rule comparing place labels
literally, about half is copies whose counterpart the flank rule cannot define; 80 reads (0.06% of all) fit two really
different places equally.
Row 2079 re-read with the 4,503 scored (post hoc; the registered 0.9937 stays as registered): 122,976 of 123,736 = 0.9939;
left out 5,022 (3.9%).
Open: the 4,942 with a missing counterpart (the flank rule, not the reads).
