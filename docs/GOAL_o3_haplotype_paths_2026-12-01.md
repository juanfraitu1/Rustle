# GOAL: haplotype paths for O3 (written 2026-12-01 for `/goal`)

## Current state
ALL THREE STEPS RUN AND REPORTED 2026-12-01 (rows 2032, 2033, 2034; O3 page section drafted, not published: workspace `r2021_lookalike/page_o3_draft/index.html`). Verdict: with the individual's own haplotypes the paths find personal alleles and a few candidate extra copies (HG002: 8 + 2; KB3781: 4 + 2 + 1 unresolved); with a panel of other people most allele copies are still found (6 of 10) but neither extra copy is, and 36 panel paths fit reads better than the individual's own assembly: NOT a usable O3 method as built (one isoform per path). Step 1 DONE (row 2032: diverged class redefined as small differences >= 0.005; two candidate extra copies, both TBC1D3; the four NPIP copies are length alleles of CHM13 copies). Step 2 panel chosen: HPRC year-1 HG00438, HG02257, HG03516, HG01891 (8 haplotypes, workspace `hprc_panel_2026-12-01`). Follows register row 2031 (`docs/PREREG_hap_family_2026-12-01.md`, workspace `r2031_hap_family`).

## Goal
Take the haplotype-path result of register row 2031 to a confirmed or refuted O3 method, in three steps, each
pre-registered before its result is read.

**Step 1.** Check the five HG002-specific diverged copies of row 2031 (paternal NPIP chr16:21.7 Mb, maternal NPIP
chr16:21.5 Mb, paternal and maternal NPIP at chr16:12 Mb, paternal TBC1D3 chr17:37.6 Mb) and the maternal TBC1D3 copy that
takes 490 of 501 reads. For each one, say whether its difference from the nearest CHM13 copy is sequence or only a different
exon structure of the path, and whether it is an extra copy or an allele of a CHM13 copy (by its position on the haplotype
against CHM13). Done when a table with one verdict per copy exists and the "diverged" class is either kept or redefined.

**Step 2.** Realistic arm: repeat row 2031 with a haplotype panel that does NOT contain HG002's own assemblies (download on
the login node). Register the bars first, with WTC11 r1 and A119b as control individuals again. Done when the row reports how
many of the step-1 copies are still found, and how many copies are called that HG002's own assemblies do not have.

**Step 3.** Second individual: run the same on gorilla KB3781 with its own maternal and paternal assemblies and the gorilla
mainstay families (LRPAP1, MAPKBP1, JMJD7-PLA2G4B, SPTBN5), as the confirmation on a sample not used for rows 2021-2031.
Done when the row is run and reported.

## Rules
- Every step is a register row with a PREREG document and a stated prediction; failures are reported as failures; nothing is
  tuned after a result without a new row.
- Do not claim copy number from RNA. Do not call a copy "missing from the reference" without the haplotype position check
  of step 1.
- Change no pipeline default, wire nothing into the driver, commit nothing, copy nothing to the advisor share.
- Stop and ask if a step needs more than one node for 6 hours, a download over 50 GB, or a decision about what counts as a
  family member.

## Finished when
All three steps are reported with their tables, a page section for O3 is drafted but not published, and memory and
`RUNS_INDEX.md` are updated.

## Open before starting (the user's call)
- Which public human haplotype panel to use in step 2 (not yet checked for size or availability).
- The family-definition line (exon-based membership confirmed on gorilla) is NOT part of this goal.
