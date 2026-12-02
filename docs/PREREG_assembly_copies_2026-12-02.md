# PREREG r2058: an assembly-level truth for extra copies, then rows 2056 and 2057 re-scored (2026-12-02)

User: "sounds good, lets carry out the next step" (after row 2057: 8 of 10 families that row 2056's expressed-loci truth
called extra showed a DNA deficit, so that truth is suspect).

## Truth
Every cc_all copy's CHM13 gene span (1,243 copies, 25.4 Mb, longest 842 kb) aligned with minimap2 `-x asm20 -c -N 100
--secondary=yes -p 0.5` to CHM13 itself, HG002 v1.1 mat and HG002 v1.1 pat (`r1776_hg002_room`). A hit counts when it covers
>= 0.80 of the copy at >= 0.90 identity (PAF matches / block length). A family's hits on one genome merged by overlap = its
loci on that genome. EXTRA = max(mat loci, pat loci) > CHM13 loci (same method both sides). `bench/o2_truth/assembly_copies.py`,
workspace `r2058_assembly_copies`.

## Bars
T0 (truth sanity, judged first): on families where mat + pat - 2 x CHM13 != 0 and row 2057's DNA excess |E| >= 0.75, the
signs agree on >= 0.70. If T0 fails, no rule is judged on this truth either.
If T0 holds: row 2056 re-scored with its own K1 (drop >= 0.80, keep >= 0.50 on >= 5 calls); row 2057 with its own K1 + K2
(drop >= 0.80, family precision and recall >= 0.50). Same calls, same rule outputs; only the truth changes.

## Prediction
T0 holds (DNA depth and assembly copy counts should mostly agree). 2056 still fails (its over-count flags come from
over-splitting). 2057: recall improves a lot, precision is limited by depth noise in big families; leaning FAIL on precision.

## Current state (2026-12-02)
T0 HOLDS: 0.876 (autosomes alone 0.766, post hoc). 30 of 293 families carry an extra copy in HG002. Re-scored: counting rule
FAILS (precision 0, recall 0, drop 0.632, keep 0 of 5); DNA rule FAILS on precision (0.340, recall 0.533, drop 0.842, keep 1 of 5).
