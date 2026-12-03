# Hand check: the six families that failed in row 2081 (2026-12-03; goal step 1, register row 2084)

Rule fixed before looking (`docs/PREREG_handcheck_families_2026-12-03.md`): of a family's failing reads, >= 2/3 at the
place the counterpart names = CONSTRUCTION, <= 1/3 = REAL, else MIXED. A hand check gives no number to quote.
Output: `~/ws/r2084_handcheck_families/kb.txt`, `hg.txt`, per-read tables `kb.reads.tsv`, `hg.reads.tsv`.

| sample | family | failing reads | at the expected place | verdict by the rule | what the reads show |
|---|---|---|---|---|---|
| KB3781 | ASAH2 / ASAH2B | 941 | 941 | CONSTRUCTION | paternal has two models (one inside the other), maternal one; the reads land at the right place on a stretch with no model |
| KB3781 | HLA class I | 8,655 | 42 | REAL | 8,461 reads of ONE maternal copy (47.66 Mb) go to a paternal model 200 kb from its counterpart; that model spans 98 kb (chained across genes) |
| KB3781 | RHCE / RHD | 5,765 | 1 | REAL | each haplotype has ONE model, from different source genes; the paternal gene's reads land on the maternal haplotype where no copy is modelled |
| HG002 | EIF3C / EIF3CL | 1,118 | 0 | REAL | maternal has one model, paternal two; the maternal copy's reads go to a paternal copy outside the place its flanks name |
| HG002 | SMN1 / SMN2 | 1,107 | 0 | REAL | both haplotypes have two copies and the reads go to them; the flank rule calls the copies ABSENT (its place holds no copy) |
| HG002 | GTF2H2 / GTF2H2C | 250 | 0 | REAL | 221 the same as SMN (same region): called ABSENT, the reads sit on a paternal copy |

## Reading
By the registered rule: 1 CONSTRUCTION, 5 REAL; my predictions (four CONSTRUCTION, two MIXED) were wrong by that rule.
The rule assumes that the expected place is right. In four of the five REAL families that assumption is what fails:
- **A copy model is missing on one haplotype** (RHCE / RHD: one model per haplotype where two genes exist; EIF3C / EIF3CL:
  one against two). Cause seen in the models: a cDNA hit chained across neighbouring genes (spans of 85-176 kb) joins
  two genes into one cluster, and only the best hit of a cluster is kept.
- **The flank rule says ABSENT where the other haplotype has the same number of copies** (SMN1 / 2, GTF2H2): in the SMA
  region the copy's own flanks are placed (MAPQ >= 20) at a spot that holds no copy.
HLA class I is the one case that may be biology: one maternal gene's reads fit another paternal place better. It also
involves a chained 98 kb model, so it is not settled either.

## What this justifies for step 2 (rules, not numbers)
1. Drop cDNA hits whose span is far larger than the gene's own (chained across neighbours) BEFORE clustering.
2. ABSENT at copy level only when the family's array place on the other genome is also empty; otherwise score at array
   level.
3. A read that fits the two haplotypes equally has two possible origins; count it right when the reference primary is at
   the place of either (one rule on every reference).
HG002 and KB3781 suggested these changes, so their re-score is development; a confirmation needs data this did not see.
