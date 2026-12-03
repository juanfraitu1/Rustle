# PREREG row 2076: is a close assembly "close enough" per family? (2026-12-03, report only)

Registered before any result. Scripts `bench/o2_truth/reference_fit.py` (self-test passes) and
`bench/o2_truth/eichler_haplotypes.py` (new optional output `EICHLER_AGREE_OUT`; its printed results are unchanged).
Workspace `~/ws/r2076_reference_fit`.

## Question (user, 2026-12-03)
"We cannot always have the same individual and its genome; it needs to be compared to a 'close enough' assembly."
CHM13 is that assembly for HG002. Row 1972: the CHM13 primary sits on the paralog HG002's own haplotypes retain for 91.5%
of family reads, 27% in TBC1D3. Is the disagreement spread over all families, or concentrated in the families whose copy
content differs between the individual and the reference (row 2058)?

## Method (no new mapping; a cross of two existing results)
- Per read (row 1972's score, rerun to write the per-read table): verdict on the own haplotypes, the retained paralog, the
  paralog under the CHM13 primary, tie status on CHM13. Retained reads that map on CHM13 only.
- Per family of row 2058 (the retained paralog's gene id in `goal_multicopy_dev/cc_all/in.copies.tsv`): AGREEMENT = share of
  its retained reads with the CHM13 primary on the same paralog. Families with >= 50 retained reads.
- A family DIFFERS when its loci on HG002 mat or pat != its loci on CHM13 (row 2058: 109 of 293; gain or loss).

## Gates
- S0: >= 0.80 of the retained reads fall in a row 2058 family (the two family systems overlap enough to read).
- S1: the rerun prints row 1972's headline again (retained 0.989; CHM13 primary on the same paralog 0.915).

## Bars (>= 10 families in each class, else too few)
- X1: median agreement of same-count families minus that of differing families >= 0.10
- X2: of the families with agreement < 0.80, >= 2/3 differ (>= 10 such families, else too few)
- X3: >= 0.60 of all disagreeing reads sit in differing families (their share of all reads is printed beside it)
Reported: agreement on clear reads only (no tie on CHM13) per family; families with agreement >= 0.90 per class; the table.

## Prediction
X3 holds; X1 holds narrowly; X2 FAILS (I expect several same-count families with identical copies, where the CHM13
primary is an arbitrary pick among ties: disagreement without any difference in copy content).

## Reading
X1 and X3 hold -> "close enough" is a property of the family: the next question is flagging such families without the
individual's genome. Neither holds -> the disagreement is not about copy content; say so and do not build the flag.
One individual, one reference; row 2058's counts are whole-gene hits (cover >= 0.80, identity >= 0.90).

## Current state (2026-12-03, job 4537381, 35 s)
S0 HOLDS (0.807 of retained reads in a row 2058 family). S1 HOLDS (retained 0.989, same paralog 0.915).
115 families with >= 50 retained reads: 40 differ, 75 same count.
- X1 FAILS: median agreement 0.996 (same count) v 0.964 (differ), gap 0.032.
- X2 FAILS: 20 families under 0.80; 12 differ (0.60, bar 2/3).
- X3 FAILS narrowly: 5,014 of 9,063 disagreeing reads in differing families (0.553); they hold 0.331 of the reads.
Reading (registered): the disagreement is not concentrated in families whose copy content differs; no flag is built.
My predictions for X1 and X3 were wrong.

Reported: differing families disagree more often (16% of their reads v 6.5%) but most are fine (24 of 40 at >= 0.90;
same count 65 of 75). The disagreement is concentrated in FEW FAMILIES of both kinds: the 20 under 0.80 hold 16% of the
reads and 83% of the disagreement.

| family | genes | CHM13 / mat / pat loci | reads | agreement |
|---|---|---|---|---|
| F77 | APOBEC3A, APOBEC3B | 1 / 1 / 1 | 1,237 | 0.014 |
| F233 | UGT2B15, UGT2B17 | 2 / 1 / 2 | 749 | 0.025 |
| F220 | PPP1R2, PPP1R2B | 2 / 2 / 2 | 1,603 | 0.269 |
| F18 | TBC1D3 | 11 / 15 / 16 | 52 | 0.269 |
| F110 | POLR2J2, POLR2J3, UPK3BL | 5 / 10 / 6 | 614 | 0.272 |
| F269 | EIF3C, EIF3CL | 2 / 1 / 2 | 2,218 | 0.504 |
| F0 | NPIPA / NPIPB | 26 / 27 / 28 | 1,760 | 0.603 |
| F297 | EIF2S3, EIF2S3B | 2 / 2 / 1 | 1,673 | 0.627 |
(full table: `~/ws/r2076_reference_fit/result.txt`)

Post hoc, NOT verified: APOBEC3B and UGT2B17 are known deletion polymorphisms (row 2058's whole-gene count does not see
a hybrid or a one-haplotype loss as a difference in every case); EIF2S3 / EIF2S3B, TAF1 / TAF1L, GK / GK3P, PPP1R2 / PPP1R2B
are parent / retrocopy pairs, where row 1972's own-haplotype mapping (the paper's parameters, maximum intron 8 kb) may
itself prefer the intronless copy, so the "own genome" answer is suspect in those families.

## Later (2026-12-03, row 2079)
CORRECTION 2026-12-03 (rows 2077, 2079, `docs/HANDCHECK_sim_vs_real_2026-12-03.md`): the figures "CHM13 primary on the paralog the haplotypes name" (91.5% overall, 27% TBC1D3, 51% NPIP) measure the paralog's NAME under the paper's rule, not where the read belongs. That rule compares haplotypes by alignment score (which charges every intron, so intronless retrocopies win) and names the copy by sequence. With the origin chosen by differences and the right copy by PLACE, the CHM13 primary is right for 99.4% of the 119,233 reads the own genome can place (7.3% of reads are ambiguous on the own genome and left out; array level inside arrays). The per-read agreement figures of this document are superseded by `docs/PREREG_truth_by_place_2026-12-03.md`.
