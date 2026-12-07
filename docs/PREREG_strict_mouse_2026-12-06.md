# Pre-registration, row 2174: the strict family table on mouse, a species and samples no family row has used (2026-12-06)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

Goal of 2026-12-05, false-pair half: the reduction rests on one fresh human sample that missed its precision bar by
0.001 (row 2171); every human sample is used and the gorilla truth cannot judge the rule. Written before the mouse
paralogue table was downloaded and before any mouse family run existed. Workspace `r2174_strict_mouse`.

## Material
- Reads already mapped on disk: mouse adrenal, cortex, heart (`reads/MMU/MMU_{adrenal,cortex,heart}_mm.bam`), genome
  `genomes/MMU/MMU.fa`, annotation `gencode.vM27.gtf`. No family stage has been run on any of them.
- Truth: Ensembl Compara within-species paralogues of mouse (BioMart `mmusculus_gene_ensembl`, the query of
  `fetch_paralogs.sh` with the species changed), genes by their own Ensembl ids (`pairscore.py --ids own`).
- Run: `tools/rustle_pipeline.sh all --gff gencode.vM27.gtf` as committed (fbaa5117), nothing set by hand.
  So this is also the missing run of `all` from reads to the strict table on a new sample.
Rule, numbers and scripts frozen as committed.

## Levels (fixed here, by rule, before the table is seen)
"Rodent level" = every last-common-ancestor taxon of the table from Mus musculus up to and including Rodentia (the
counterpart of the simiiform level). "Mouse level" = Mus musculus up to and including Murinae (counterpart of the ape
level). Wide = rodent level plus Glires, Euarchontoglires, Boreoeutheria, Eutheria.

## Claims (three samples; stage family -> strict table; a claim holds on at least 2 of 3)
- U1 recall at the rodent level falls by at most 0.02.
- U2 the share of pairs related by no source falls to at most 0.75 of the stage's.
- U3 precision at the rodent level rises by at least 0.02.
- U4 recall at the mouse level falls by at most 0.01.
A sample whose stage family has fewer than 30 predicted coding pairs or fewer than 10 unrelated pairs cannot judge U2
/ U3 and is reported as such (counted as not holding).

## Predicted
U1 and U4 hold. U2 holds on two. U3 fails: somatic mouse tissues have few multi-copy families and few fusion
partners, so there is little to remove.

## Reading
U1 to U4 hold: the false-pair reduction is confirmed on an independent species and the goal's last half is met.
U1 or U4 fails: the strict step loses members outside human and its default is put back to the user.
U1 / U4 hold, U2 or U3 fails: harmless on mouse, gain not shown; stated as such.

## Result on the fixed units (2026-12-07, row 2201): the valid numbers
CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): U1 HOLDS (3 of 3; before HOLDS, 3 of 3); U2 FAILS (0 of 3; before FAILS, 0 of 3); U3 FAILS (0 of 3; before FAILS, 0 of 3); U4 FAILS (1 of 3; before HOLDS, 2 of 3). RULING CHANGED: U4 (awaits the user). Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| U1 | rodent recall, stage -> strict, falls <= 0.02 | mouse adrenal | 0.288 -> 0.271 | 0.288 -> 0.271 | holds |
| U1 | rodent recall, stage -> strict, falls <= 0.02 | mouse cortex | 0.263 -> 0.262 | 0.263 -> 0.263 | holds |
| U1 | rodent recall, stage -> strict, falls <= 0.02 | mouse heart | 0.217 -> 0.217 | 0.217 -> 0.200 | holds |
| U1 | rodent recall, stage -> strict, falls <= 0.02 | **VERDICT (needs 2 of 3)** | 3 of 3 | 3 of 3 | **HOLDS** |
| U2 | share of pairs related by no source <= 0.75 of the stage | mouse adrenal | 0.354 -> 0.356 | 0.354 -> 0.356 | fails |
| U2 | share of pairs related by no source <= 0.75 of the stage | mouse cortex | 0.433 -> 0.433 | 0.433 -> 0.431 | fails |
| U2 | share of pairs related by no source <= 0.75 of the stage | mouse heart | 0.449 -> 0.449 | 0.449 -> 0.457 | fails |
| U2 | share of pairs related by no source <= 0.75 of the stage | **VERDICT (needs 2 of 3)** | 0 of 3 | 0 of 3 | **FAILS** |
| U3 | rodent precision, stage -> strict, >= +0.02 | mouse adrenal | 0.631 -> 0.628 | 0.631 -> 0.628 | fails |
| U3 | rodent precision, stage -> strict, >= +0.02 | mouse cortex | 0.553 -> 0.553 | 0.553 -> 0.554 | fails |
| U3 | rodent precision, stage -> strict, >= +0.02 | mouse heart | 0.539 -> 0.539 | 0.539 -> 0.531 | fails |
| U3 | rodent precision, stage -> strict, >= +0.02 | **VERDICT (needs 2 of 3)** | 0 of 3 | 0 of 3 | **FAILS** |
| U4 | mouse-level recall, stage -> strict, falls <= 0.01 | mouse adrenal | 0.617 -> 0.580 | 0.617 -> 0.578 | fails |
| U4 | mouse-level recall, stage -> strict, falls <= 0.01 | mouse cortex | 0.613 -> 0.613 | 0.613 -> 0.613 | holds |
| U4 | mouse-level recall, stage -> strict, falls <= 0.01 | mouse heart | 0.469 -> 0.469 | 0.469 -> 0.433 | fails |
| U4 | mouse-level recall, stage -> strict, falls <= 0.01 | **VERDICT (needs 2 of 3)** | 2 of 3 | 1 of 3 | **FAILS** (was HOLDS) |

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Result (2026-12-06, jobs 4553383 run, 4553387 score; `r2174_strict_mouse/*.{rodent,mouse}.txt`)
Levels as fixed by the rule: mouse level = Mus musculus reference strain, Mus, Murinae; rodent level = those plus
Muroidea, Myomorpha, Rodentia. Deviations: `--no-flag` added to `all` (the missing-copy flag is not part of the family
tables); the download followed Ensembl's redirect to its June 2026 archive.
`all` ran from reads to the strict table on all three samples (750 to 983 s, exit 0).

| claim (stage -> strict) | adrenal | cortex | heart | result |
|---|---|---|---|---|
| U1 rodent-level recall (-0.02 at most) | 0.288 -> 0.271 | 0.263 -> 0.262 | 0.217 -> 0.217 | HOLDS, 3 of 3 |
| U2 unrelated share (to 0.75) | 0.354 -> 0.356 | 0.433 -> 0.433 | 0.449 -> 0.449 | FAILS, 0 of 3 |
| U3 rodent-level precision (+0.02) | 0.631 -> 0.628 | 0.553 -> 0.553 | 0.539 -> 0.539 | FAILS, 0 of 3 |
| U4 mouse-level recall (-0.01 at most) | 0.617 -> 0.580 | 0.613 -> 0.613 | 0.469 -> 0.469 | HOLDS, 2 of 3 |

Loci leaving: 3 of 398, 3 of 316, 1 of 274. Registered reading: **harmless on two samples, gain not shown on mouse.**
Not harmless on adrenal: one leaving locus, the zinc-finger gene Zfp931, takes 21 of the 25 true pairs lost (12 false
pairs go with it), so there the step costs more than it removes. My prediction was right (U1, U4 hold, U3 fails)
except U2, which I expected to hold on two.
Why there is nothing to gain here (description): the stage's false pairs on adrenal are 99 Gm-Gm, 77 Gm-Zfp, 22
Gm with one Rik gene, 10 Zfp-Zfp of 248: predicted genes and zinc-finger genes of one cluster, i.e. family members
the truth does not pair, not fusion partners. The human gain came from named fusion partners (row 2171); the mouse
tissues have none of that kind.
**So the false-pair reduction is NOT confirmed on an independent species.** Evidence for it remains six human samples
(one fresh, precision bar missed by 0.001). The default is put back to the user.
