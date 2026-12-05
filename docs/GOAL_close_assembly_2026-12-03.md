# GOAL: is a close assembly enough to place a family's reads? (written 2026-12-03 for `/goal`)

## Current state
STEPS 1-3 RUN AND REPORTED 2026-12-03; step 4 written (N22, page draft in workspace `r2085_one_rule/page_draft/index.html`, not published).
- Step 1 = row 2084, `docs/HANDCHECK_failed_families_2026-12-03.md`: missing copy models (cDNA hits chained across
  neighbours), false ABSENT in the SMA region; HLA not settled.
- Step 2 = row 2085 (`OGS_RULES=2`): HG002 on CHM13 0.9946 and on its other haplotype 0.9876 (development, hold); gorilla
  0.8093 (fails); chimpanzee AG18354, unseen, 0.9786 (fails narrowly; 0.9809 without HLA class I, written beforehand).
  With a partner copy on the other haplotype: 0.9941 / 0.9902 / 0.9951.
- Step 3 = row 2086: HG002 on eight haplotypes of four other humans 0.972-0.991, six of eight >= 0.98; 109 of 129
  families never under 0.98; NBPF, NPIP, RGPD under 0.98 everywhere.
Statement and limits: N22 of `docs/ADVISOR_QUESTIONS.md`. Nothing committed, published or synced.
Left open: another individual of an ape. ANSWERED 2026-12-05 (row 2162, `PREREG_copy_on_other_haplotype_2026-12-05.md`): the gorilla's HLA class I is a real difference (diverged alleles), RHCE / RHD is a real difference (two genes on the maternal haplotype, one on the paternal; the second maternal gene also lacks a model), ASAH2 is models / placement.

## Goal
Reach a statement that can be defended to the advisor, with its limits, on this question: when the individual's own
genome is not available, does an assembly of the same species place the reads of multi-copy families where the own genome
would? Four steps, each pre-registered before its result is read.

**Step 1. Hand check the families that failed in row 2081.** Gorilla HLA class I, RHCE / RHD, ASAH2 / ASAH2B; HG002
SMN1 / SMN2, EIF3C / EIF3CL, GTF2H2 / GTF2H2C. For each: is the read misplaced on the other haplotype (real difference
between the two genomes), or is the copy model missing, chained across neighbours, or without a defined place (my
construction)? Read by read, as for EIF2S3 and CCZ1. Done when a table gives one verdict per family and the document
`docs/HANDCHECK_*` exists.

**Step 2. Repair the construction where step 1 finds it wrong, then re-score with one rule for every reference.**
A new row: the copy rule and the place rule changed only as step 1 justifies, frozen before scoring; equal-fit reads
handled the same way on every reference (compatible places count as one place, as row 2080 showed). Re-score HG002 on
CHM13, HG002 on its other haplotype, KB3781 on its other haplotype. Done when the three figures come from one rule, with
the share of reads left out and the per-family table beside them.

**Step 3. More references at known distance.** HG002's reads on the eight haplotypes of four other humans already on
disk (row 2033), with step 2's frozen rule. Done when the row reports, per reference, the share right and the families
under 98%, and whether the same families fail on every reference.

**Step 4. Write it up.** Update N22 of `docs/ADVISOR_QUESTIONS.md` and the correction notes; draft (not publish) one
visual page for the advisor: what a close assembly gets right, the list of families where it does not, and why.
Done when the page draft exists in the workspace and memory is updated.

## Rules
- Every step is a register row with a PREREG document, bars and a stated prediction; failures are reported as failures;
  a rule changed after a result is a new row, and data that suggested the change is development data only.
- A hand check is a look at reads, not a result: it may justify a new rule, never a number.
- The right copy is defined by place, the origin by number of differences; no figure built on alignment score between a
  gene and an intronless copy, and no paralog named by sequence.
- Say with every number: which individual, which reference, the share of reads left out, and that inside tandem arrays
  "right" means the right array, not the right unit.
- Do not re-offer closed lines: per-read PSV voting, clustering for assignment, a family-wide error background,
  a contradiction label, the family-wise layer.
- Change no pipeline default, wire nothing into the driver, copy nothing to the advisor share, publish nothing.
  Commit only when the user asks.
- Stop and ask if a step needs more than one node for 6 hours, a download over 50 GB, or a decision listed below.

## Finished when
Steps 1-4 are reported with their tables, N22 says what holds and what does not in words the advisor can check, the page
draft exists, and memory and the register are up to date.

## Open before starting (the user's call)
- Whether to download another gorilla or chimp assembly for a true "other individual" in an ape (the only other gorilla
  assembly is older and collapses duplications; not part of this goal unless you say so).
- Whether HLA stays inside the family set (it is a fifth of the gorilla's family reads and the most polymorphic locus).
- Whether a cross-species reference (an ape's reads on another species' assembly) should be added as a step 5.
- Rows 2080 and 2081 are recorded and not committed.
