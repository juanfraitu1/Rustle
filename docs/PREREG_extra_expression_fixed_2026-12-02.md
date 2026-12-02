# PREREG r2066 (report only): expression from the copies HG002 has and CHM13 lacks, with the hand-check fixes (2026-12-02)

User: "lets preregister and effctuate the fix" (after `docs/HANDCHECK_extra_expression_1to1_2026-12-02.md` invalidated rows
2062 / 2063 as computed). Rows 2064 and 2065 belong to another session; this is 2066.

## Method (same inputs, reads and placement as rows 2062 / 2063)
`bench/o2_truth/extra_expression_fixed.py`, workspace `r2066_extra_expression_fixed`. 30 extra-copy families of row 2058.
1. **Loci**: the family's copy hits (cover >= 0.80, identity >= 0.90) merged by overlap, on CHM13 and on each haplotype.
   EVERY CHM13 locus takes part (fixes flaw 2: places that hold no annotated copy).
2. **Matching by identity profile and chromosome** (fixes flaw 3): each locus has a profile = per copy, the best identity of
   its hits there (no hit = 0.85). Cost(L, H) = sum over copies |profile_L - profile_H| + 1.0 if the chromosomes differ.
   One-to-one minimum-cost matching (scipy). Unmatched haplotype loci = extras; their number is therefore
   haplotype loci - CHM13 loci, as in row 2058 (counts never come from labels).
3. **Label-free lower bound** (replaces the 0.002 margin): arrays = haplotype loci on one contig chained at gaps <= 2 Mb.
   The matching only says how many extras (k) an array holds; the bound takes the reads of that array's k least-expressed
   loci, whatever place is labelled extra. Share = bound / reads on the family's haplotype loci (MAPQ >= 10).
4. **Evaluable** family-haplotype: >= 1 extra and >= 100 reads on its loci. Family value = the larger evaluable share.

## Gate H0 (code check, before the reading)
The code must reproduce the hand check within 0.002: F343 mat 0.217, F242 mat 0.134, F66 mat 0.152, F110 mat 0.258,
F37 pat 0.195; no extra on F66 pat, F90 pat, F234 mat. If H0 fails, the reading is not taken; the cause is inspected
and reported.

## Reading (fixed here, report only)
Lower-bound share >= 0.10 in >= 1/3 of evaluable families = CHM13-based assignment misplaces a real share of expression;
fewer = extra copies mostly silent or minor; fewer than 5 evaluable families = too few to read (described only). Also
reported: extras in total, singleton extras (an array of one) and how many of those are silent (< 3 reads).

## Honesty notes
- Not independent of rows 2062 / 2063: same data. The fixes, the 2 Mb array gap (F37's cluster spans gaps of about 1 Mb),
  the 0.85 floor and the 1.0 chromosome penalty were all chosen after the hand check. H0 checks the code against my hand
  values, so it is a bug check, not a validation.
- The bound is low by design: within an array the extra is assumed to be the least-expressed unit. A larger array window
  only lowers it further. It is not the share "on the extra copy"; it is the share that must come from places CHM13 lacks.
- MAPQ >= 10 drops reads of near-identical copies, a second reason the share is a lower bound. HG002 only.

## Prediction
H0 holds. About 6-12 evaluable families; at least F343, F242, F110, F37 and F66 >= 0.10. The reading is borderline around
1/3; singleton extras are mostly silent.

## Current state (2026-12-02)
H0 HOLDS: 8 of 8 hand values reproduced. READING: lower bound >= 0.10 in 5 of 12 evaluable families -> "CHM13 misplaces a
real share of expression": F110 mat 0.258, F343 mat 0.217, F37 pat 0.195, F66 mat 0.152, F242 mat 0.134; F0, F109, F161,
F18, F234, F84, F90 at 0. Prediction held. 60 family-haplotypes: 16 evaluable, 22 no extra, 22 under 100 reads; 119 extras.

Post hoc, on how to read the zeros: in an array with unexpressed units (F0, F109, F161, F18, F90) the bound is 0 by
construction and says nothing about the extra copy. Only singleton extras are defined: 7 in total, 5 silent (F234 pat chr11
and chr4, F84 mat chr11, F345 chr9 x2); F345's chr8 extras have 5 reads each, under the read floor. So among the 7
families where the bound is informative, 5 carry >= 13 % of expression on places CHM13 lacks and 2 have a silent distant
extra. All 5 positive cases are local or tandem arrays (chr7 103.8 Mb x2, chr5 SMN region, chr17 46.8 Mb, chr1 243.5 Mb).
