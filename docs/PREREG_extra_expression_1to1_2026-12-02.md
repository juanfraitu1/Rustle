# PREREG r2063 (report only): row 2062 rerun with one-to-one matching of CHM13 places to haplotype places (2026-12-02)

User: "Yes, please set up the run" (after row 2062's report: its counterpart rule was not one-to-one in tandem arrays).

## What changes against row 2062 (same inputs, same reads, same placement)
- Counterpart: CHM13 loci (row 2058 CHM13 hits merged by overlap; each copy's own locus = its best CHM13 hit) are matched
  one-to-one to haplotype loci by maximum total weight (scipy linear_sum_assignment); weight = best cover x identity of a
  hit from a copy of that CHM13 locus onto that haplotype locus. Unmatched haplotype loci = EXTRA.
- AMBIGUOUS (count only): an extra locus X for which some matched pair (L, H) has w(L, X) >= w(L, H) - 0.002, i.e. X fits L
  about as well as L's own match, so which place is the extra one is undefined (tandem arrays). No share is read there.
- EVALUABLE family-haplotype: has an extra, not ambiguous, >= 100 reads on its loci. Family share = the larger evaluable one.
`bench/o2_truth/extra_expression_1to1.py`, workspace `r2063_extra_expression_1to1`.

## Reading (fixed here, report only)
Share >= 0.10 in >= 1/3 of evaluable families = CHM13-based assignment misplaces a real share of expression; fewer = extra
copies mostly silent or minor. Fewer than 5 evaluable families = too few to read (described only). Also reported: how many
family-haplotypes are ambiguous / under 100 reads, extra loci with < 3 reads among evaluable ones.

## Honesty notes
Not independent of row 2062: same data, and the 100-read floor and the need for one-to-one matching were learned from its
result (row 2062's post hoc clean subset had 3 families). This row fixes the definition; it does not confirm on new data.
The 0.002 margin is chosen here before the run. MAPQ >= 10 drops reads of near-identical copies (share = lower bound).

## Prediction
Few evaluable families (about 3-8), most tandem families ambiguous; the 3 post hoc families stay >= 0.10; reading likely
"real share" on a small n, or "too few to read".

## Current state (2026-12-02)
3 of 8 evaluable families >= 0.10 -> "real share" (F66 pat 0.230, F343 mat 0.217, F242 mat 0.134; F0 0.066, F110 0.041,
F234 0.031, F84 0, F90 0). 60 family-haplotypes: 23 ambiguous, 14 < 100 reads, 13 no extra, 10 evaluable. Evaluable extra
loci 33, 25 silent (< 3 reads). Prediction held. Same 3 families as row 2062's post hoc subset: cleaner, not independent.

## Hand check (2026-12-02, post hoc): `docs/HANDCHECK_extra_expression_1to1_2026-12-02.md`
The reading above is NOT VALID AS COMPUTED. (1) The 0.002 margin sits in a continuum (ambiguous family-haplotypes 13 / 23 /
33 at margins 0 / 0.002 / 0.005). (2) CHM13 loci that hold no copy's best hit get no row in the matching, so their HG002
counterparts are called extra: F66 pat (0.230) has no extra at all; the chr7:44 Mb "extras" of F66 / F110 and most of the
"silent" extras (F84, F90, F234) are CHM13 places. (3) Matching by cover x identity ignores position (F234 pat, F0). Survive
by hand: F343 mat 0.217, F242 mat 0.134 (each also the lowest share over any labelling). Label-free bounds in arrays (not
registered): F66 mat 0.152, F110 mat 0.258, F37 pat 0.195. A fixed rerun would be a new row.
