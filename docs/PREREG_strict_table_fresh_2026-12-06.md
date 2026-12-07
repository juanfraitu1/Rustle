# Pre-registration, row 2171: the strict family table on a sample this line has not used (2026-12-06)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

Goal of 2026-12-05, false-pair half. Written before the run. Workspace `r2171_strict_fresh`.
Row 2170's rule was built and scored on the five human samples of row 2104. The human testis run of row 2087
(`r2087_pan_family_splicing/HSA`, CHM13) was never scored on the family line, and none of rows 2163 to 2170 touched
it. Its proteins and protein families exist from 2026-12-04 (`transcript_proteins_dev_2026-12-04/HSA`,
`protein_families_step4_2026-12-04/HSA2.all.tsv`), made before any of these rules. The rule, its two numbers and the
scripts are frozen as committed in row 2170.

## Claims (one sample, so each claim simply holds or fails; stage -> strict table, simiiform level)
- F1 recall falls by at most 0.02 (the largest loss seen in row 2170 was 0.021; the bar of 0.01 failed there and is
  not reused, which makes this a weaker bar, said here).
- F2 the share of pairs related by no source falls to at most 0.75 of the stage's.
- F3 precision rises by at least 0.02.
- F4 at the ape level recall falls by at most 0.01.
Reported: gorilla testis of row 2087 (GGO) the same way; loci flagged and leaving.

## Predicted
F1, F3, F4 hold; F2 holds. Risk: a testis sample is rich in tandem arrays (as A119b), where the stage's unrelated
share is already low (0.068), so F2 and F3 may have little to remove.

## Reading
F1 to F4 hold: the strict table has one fresh confirmation; proposed to the user as the default second step of the
family definition where proteins exist (the user's call). Any fails: it stays the opt-in table of the ruling of
2026-12-06, with this result stated.

## Result on the fixed units (2026-12-07, row 2201): the valid numbers
CORRECTION 2026-12-07 (row 2201; the unit bug of row 2199 is fixed, every table rebuilt and rescored): F1 FAILS (0 of 1; before HOLDS, 1 of 1); F2 HOLDS (1 of 1; before HOLDS, 1 of 1); F3 FAILS (0 of 1; before FAILS, 0 of 1); F4 FAILS (0 of 1; before HOLDS, 1 of 1). RULING CHANGED: F1, F4 (awaits the user). Numbers above are pre-fix; per-sample numbers in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

| claim | bar | sample | pre-fix (superseded) | on the fixed units | verdict |
|---|---|---|---|---|---|
| F1 | simiiform recall, stage -> strict, falls <= 0.02 | human testis | 0.806 -> 0.795 | 0.806 -> 0.777 | fails |
| F1 | simiiform recall, stage -> strict, falls <= 0.02 | **VERDICT (needs 1 of 1)** | 1 of 1 | 0 of 1 | **FAILS** (was HOLDS) |
| F2 | share of pairs related by no source <= 0.75 of the stage | human testis | 0.057 -> 0.038 | 0.057 -> 0.038 | holds |
| F2 | share of pairs related by no source <= 0.75 of the stage | **VERDICT (needs 1 of 1)** | 1 of 1 | 1 of 1 | **HOLDS** |
| F3 | simiiform precision, stage -> strict, >= +0.02 | human testis | 0.873 -> 0.892 | 0.873 -> 0.892 | fails |
| F3 | simiiform precision, stage -> strict, >= +0.02 | **VERDICT (needs 1 of 1)** | 0 of 1 | 0 of 1 | **FAILS** |
| F4 | ape recall, stage -> strict, falls <= 0.01 | human testis | 0.933 -> 0.931 | 0.933 -> 0.920 | fails |
| F4 | ape recall, stage -> strict, falls <= 0.01 | **VERDICT (needs 1 of 1)** | 1 of 1 | 0 of 1 | **FAILS** (was HOLDS) |

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Result (2026-12-06, job 4553352, `r2171_strict_fresh/{HSA,GGO}.{sim,ape}.txt`)
Human testis (5,473 stage loci, 1,109 with a protein; 165 flagged by the veto, 72 leaving):

| claim | stage -> strict | result |
|---|---|---|
| F1 recall, simiiform level (-0.02 at most) | 0.806 -> 0.795 | HOLDS |
| F2 pairs related by no source (to 0.75) | 0.057 -> 0.038 (0.67 of before) | HOLDS |
| F3 precision (+0.02) | 0.873 -> 0.892 (+0.019) | FAILS by 0.001 |
| F4 recall, ape level (-0.01 at most) | 0.933 -> 0.931 | HOLDS |

In pairs: 68 fewer predicted, 45 of them false (the 0.892 is 1,699 of 1,905). Ape-level precision 0.744 -> 0.770.
Registered reading: one claim fails, so **the strict table stays the opt-in table of the ruling of 2026-12-06**; it
is not proposed as a default. The fresh sample repeats row 2170 in direction and size on every measure: a third of
the unrelated pairs gone, two points of precision, one point of recall at the simiiform level, none at the ape level.
My prediction: F3 wrong, the rest right; the stated risk (a testis sample has little to remove) is what happened.
Gorilla testis (reported): precision 0.379 -> 0.377, recall 0.777 -> 0.749, unrelated share 0.136 -> 0.134: no gain,
as on the other gorillas. The rule helps on the human reference only.

## Why the gorillas show no gain (description after the fact, user question 2026-12-06; `r2171_strict_fresh/dump/`)
False pairs of the stage, testis runs, by gene:

| | human | gorilla |
|---|---|---|
| predicted pairs | 1,973 | 1,999 |
| false pairs | 251 | 1,241 |
| of them related by a source (older than the truth level) | 138 | 969 |
| related by no source ("unrelated") | 113 | 272 |
| unrelated pairs with a placeholder gene name (LOC...) | 0 | 261 |
| unrelated pairs removed by the strict rule | 41 | 12 |

- Human: the unrelated pairs are real mis-joins, a family gene with a neighbour or fusion partner (GOLGA with MTPAP
  36, NPIP with PKD1 19, NBPF with NOTCH2NL 18, RGPD with GCC2 5). Their proteins differ, so the rule removes them.
- Gorilla: at least 157 of the 272 "unrelated" pairs are two genes with the SAME product name in the RefSeq
  annotation (proline-rich protein 20: 91; FRG1: 36; LRPAP1: 21; CBFB, FAM153B, ERVK env: 9). They are copies of one
  family that the truth cannot name, because LOC genes have no entry in the paralogue table. Their proteins link, so
  the rule rightly keeps them, and the score counts them as false before and after.
So the gorilla figure measures the truth, not the rule: there is little there for the rule to remove (its 46 leaving
loci cost 27 true pairs for 12 unrelated ones), and the gorilla precision of 0.28 to 0.38 is mostly a truth without
gorilla-specific copies (969 + at least 157 of 1,241 false pairs are related or same-product).
Not checked: the 115 remaining gorilla pairs one by one (they include the same fusion types as human: GCC2 with
RGPD, PKD1, SMG1), and no gorilla truth with product names was built.

## User ruling (2026-12-06, question dialog, after the gorilla finding): adopted where proteins exist
**The multi-copy gene family is the stage's family after the strict step, wherever the `proteins` stage has run.**
Family definition as it now stands:
- multi-copy gene family = `PREFIX.fam.strict.copies.tsv` (the stage's family minus loci that the protein family AND
  the 0.97 DNA identity groups both put elsewhere); without the `proteins` stage, the stage's family as before;
- gene family = `PREFIX.proteins.pf.union.copies.tsv` (stage family or protein family).
Wired into `tools/rustle_pipeline.sh proteins` (needs blastp on PATH; `RUSTLE_STRICT_FAMILIES=0` skips it). The
`families` stage, its outputs and `all` are unchanged; `proteins` itself stays opt-in. Check: the wired step
reproduces the table scored in this row on the human testis run (same partition, 72 loci leaving).
Limits to state with it: registered bars failed narrowly (row 2170 recall on 3 of 5 seen samples; this row precision
by 0.001); reading frames come from the annotation where a gene overlaps; the gorilla truth cannot judge it; the
protein tier's pair count is dominated by one zinc-finger family.

## End-to-end check of the wired step (2026-12-06, job 4553360, `r2172_strict_end_to_end`; not a registered test)
`tools/rustle_pipeline.sh proteins` run through the driver on the WTC11 r2 run of row 2104 (a seen sample; links in a
separate folder): proteins, its own blastp, strict table and gene-family table, exit 0 in about two minutes.
Stage family -> the driver's strict table: predicted pairs 195 -> 171, false 56 -> 38, precision 0.713 -> 0.778,
recall 0.496 -> 0.475 (simiiform level); ape level precision 0.538 -> 0.614, recall 0.677 -> 0.677. The same figures
as the hand-made table of row 2170 on this sample (171 pairs, 133 hits, 38 false).

## Correction (2026-12-06, `docs/partner_genes/STRICT_REMOVED_PAIRS_2026-12-06.md`)
The sentence above "Their proteins differ, so the rule removes them" holds for GOLGA with MTPAP only. The rule does
not remove the NPIP - PKD1, NBPF - NOTCH2NL or RGPD - GCC2 pairs: they stay after the strict step. The 41 unrelated
pairs removed on this sample are the GOLGA family's partners MTPAP and AC005154.5 and single partners.
