# PREREG row 2084 (hand check): the families that failed in row 2081 (2026-12-03; goal step 1)

Registered before any read is looked at. Goal: `docs/GOAL_close_assembly_2026-12-03.md`, step 1.
`bench/o2_truth/own_genome_sim.py handcheck` (self-test passes), workspace `~/ws/r2084_handcheck_families`.
A hand check may justify a new rule in step 2; it gives no number to quote.

## Families
Gorilla KB3781: HLA class I (F259), RHCE / RHD (F380), ASAH2 / ASAH2B (F208).
HG002: SMN1 / SMN2 (F328), EIF3C / EIF3CL (F271), GTF2H2 / GTF2H2C (F391).

## What is looked at (data and rules of row 2081, nothing re-mapped)
Every read of the family that is not RIGHT on the other haplotype (wrong copy, absent, off a family copy): where its
primary on the other haplotype lies, against the place the origin copy's counterpart names (the flank place, or the span
of the right copy; 5 kb tolerance). Beside it: the family's copy models on both haplotypes.

## Verdict rule, fixed here
Per family, over its failing reads:
- CONSTRUCTION when >= 2/3 lie AT the expected place (the read is where it should be; the copy model is missing, chained
  with a neighbour, or the place rule names the wrong copy);
- REAL when <= 1/3 do (the read goes to another place on the other genome);
- MIXED otherwise.

## Prediction
RHCE / RHD, ASAH2, SMN, EIF3C / EIF3CL: CONSTRUCTION. HLA class I: MIXED. GTF2H2: MIXED.

## Current state (2026-12-03)
Run and written up: `docs/HANDCHECK_failed_families_2026-12-03.md`. By the rule: 1 CONSTRUCTION (ASAH2), 5 REAL; the
reads show the rule's assumption (the expected place is right) failing in four of the five.
