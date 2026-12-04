# PREREG row 2104: does the family definition transfer from A119b to the other samples? (2026-12-04)

User question: "do we need to improve the family definition so it does not only work in A119b?" Before any change to
the definition, one table: the `families` stage at one recipe on seven samples, with the three existing diagnostics.
Nothing in the pipeline changes. Registered before any run of this row.

## Why a new table
The figures in hand are not on one baseline: A119b 0.902 / 0.808 (2026-11-13), HG002 0.727 / 0.444 (older defaults) and
0.912 / 0.734 (row 2035's run of 2026-11-23), WTC11 r1 / r3 0.675 / 0.384 and 0.711 / 0.441 (2026-11-30), gorilla by
symbol truth. Rows 2067-2072 compared seed-free families against the stage; they did not ask why the stage is lower
off A119b. Row 1662 split the missed pairs on A119b and HG002 only.

## Runs
`tools/rustle_pipeline.sh all --to families` at the defaults of commit HEAD of this pre-registration, binaries
`~/rustle_target/release`, no other switch. SEDEF BED given as in the headline runs (human
`sedef_dl/incoming/sedef_send/final_human.bed`, gorilla `sedef_dl/gorilla/final.bed`).

| tag | sample | reads | genome | role |
|---|---|---|---|---|
| a1 | A119b, human testis | `reads/HSA/A119b.t2t.bam` | CHM13 | the sample the rule was shaped on |
| hg | HG002 Kinnex | `reads/HSA/HG002_kinnex.t2t.bam` | CHM13 | other |
| wtc1, wtc2, wtc3 | WTC11 replicates 1-3 | `reads/HSA/WTC11_rN_mm.bam` | CHM13 | other (shallow) |
| or | OR6737, gorilla testis | `reads/GGO/GGO_mm.bam` | GGO | other species |
| kb | KB3781, gorilla fibroblast | `reads/GGO/GGO_KB3781_fib_mm.bam` | GGO | other species |

Files outside the row directory the jobs read (and must not rewrite): the BAMs and their `BAM.as_table.tsv`.
Truth: human = the standing one (`r1662_edgemiss/env.sh`, same-symbol pairs set aside); gorilla = RefSeq GFF with the
protein-hit map of row 1611 (`DENOVO_GGO_ENS_MAP`). The gorilla truth is a different truth: its columns are reported
beside the human ones, never pooled.

## Measures (existing tools, unchanged)
1. `pairscore.py --wide-level eutheria`: pair precision, recall, false pairs, false pairs that are older relatives.
2. `member_funnel.py`: findable truth members (expressed by primary reads, with an expressed partner) in four classes:
   placed, wrong_family, no_family, no_model.
3. `edgemiss.py --hits`: every missed truth pair by the first stage that drops it (no_record, short, low_id, no_exon,
   low_share, low_cov, edge = lost in clustering).

## Claims (each judged on the six samples other than A119b; a claim holds at 5 of 6)
- **T1, members once assembled.** placed / (placed + wrong_family + no_family) >= A119b's value - 0.10.
- **T2, precision.** precision with older relatives counted right (`precision_wide`) >= A119b's value - 0.10.
- **T3, same causes.** Of the missed pairs: lost in clustering (`edge`) <= 0.20, and no_record + low_share >= 0.60.

Described, no bar: no_model as a share of the findable members (the ceiling set by depth and tissue), and plain pair
precision / recall.

## Reading
- T1, T2, T3 hold: the definition transfers; the lower recall off A119b is members without a model. No work on the
  definition follows from this row.
- A claim fails: the stage or class that grows off A119b is named as the target. Any rule that follows is a new row
  with a held-out-first design (gate relaxations are a closed class).
- If only the gorilla samples fail, the truth is the first suspect and the row says so; it does not decide.

## Prediction (mine, before the runs)
T3 holds. T1 fails (WTC11 replicates and KB3781 under the bar). T2 fails (WTC11 r1 / r3 and both gorillas). So I expect
the table to say that precision, not only depth, is lower off A119b.

## Limits
One run per sample; WTC11 replicates are not independent individuals; HG002 on CHM13, not on its own genome; no
confidence intervals; the findable set depends on the read depth of each sample.

## Current state
Run 2026-12-04 (jobs 4545669-4545672, 4.2 node-hours; a first submission was cancelled before start). Outputs
`r2104_family_transfer/TAG/x.{pairscore,funnel,edgemiss}.txt`.

**Registered outcome: T1 FAILS (0 of 6), T2 FAILS (3 of 6), T3 HOLDS (6 of 6). As predicted.**

| sample | precision | recall | T1 placed / members with a model (bar 0.497) | T2 precision_wide (bar 0.753) | T3 lost in clustering / no_record + low_share |
|---|---|---|---|---|---|
| A119b (reference) | 0.848 | 0.763 | 0.597 | 0.853 | 0.11 / 0.85 |
| HG002 | 0.749 | 0.425 | 0.423 fails | 0.770 holds | 0.13 / 0.78 holds |
| WTC11 r1 | 0.734 | 0.453 | 0.461 fails | 0.764 holds | 0.07 / 0.88 holds |
| WTC11 r2 | 0.713 | 0.496 | 0.476 fails | 0.744 fails | 0.07 / 0.87 holds |
| WTC11 r3 | 0.743 | 0.494 | 0.487 fails | 0.767 holds | 0.10 / 0.84 holds |
| OR6737 (gorilla truth) | 0.276 | 0.520 | 0.474 fails | 0.276 fails | 0.07 / 0.88 holds |
| KB3781 (gorilla truth) | 0.281 | 0.440 | 0.424 fails | 0.287 fails | 0.09 / 0.83 holds |

Findable members (placed / wrong_family / no_family / no_model): A119b 1,098 (0.43 / 0.05 / 0.24 / 0.28); HG002 525
(0.28 / 0.06 / 0.33 / 0.33); WTC11 r1-r3 362, 334, 367 (0.35-0.37 / 0.04 / 0.34-0.37 / 0.25-0.26); OR6737 519
(0.33 / 0.04 / 0.33 / 0.30); KB3781 261 (0.32 / 0.04 / 0.39 / 0.24).

Missed truth pairs by stage (no_record / low_share / edge, of all missed): A119b 187 / 178 / 48 of 428; HG002
81 / 109 / 31 of 245; WTC11 r1 57 / 98 / 13 of 176; r2 43 / 79 / 10 of 141; r3 45 / 90 / 16 of 160; OR6737
78 / 107 / 15 of 211; KB3781 21 / 79 / 11 of 121.

Reading as registered: the definition does not transfer at A119b's level; the class that grows off A119b is the
exon-sharing gate (`low_share`: about 10% of the truth pairs on A119b, 24-37% elsewhere). Gorilla: only the gorilla
samples fail T2 by a wide margin and 462 of OR6737's 600 false pairs are related by another criterion, so the truth
is the first suspect there (not decided by this row).

Caveats: T1 is confounded by depth (a member whose partner has no model cannot be placed). A119b at this recipe is
0.848 / 0.763, under the headline 0.902 / 0.808 and row 2067's 0.883 / 0.819; HG002 is 0.749 / 0.425 against
0.912 / 0.734 for the run row 2035 used (`r1931_hg002_sequences/hg`, made with `RUSTLE_O2_SEQUENCES=1` at the defaults
of 2026-11-23). Neither difference was looked into: the headline figures must be re-derived before they are quoted.

### After the fact (not registered; scripts `r2104_family_transfer/{gate_look,common}.py`)
- My guess "the gate drops partial models" was WRONG. Truth pairs dropped by the gate have models at least as
  complete as linked pairs (median cover of the annotated exon union, weaker side: 0.42-0.73 against 0.38-0.61), but a
  lower identity (median 0.80-0.86 against 0.90-0.96) and a median exon share of 0.00-0.25: older relatives whose
  exons no longer align exon on exon.
- On the truth pairs a sample shares with A119b, recall there / on A119b: HG002 0.458 / 0.679 (371 pairs), WTC11 r1
  0.448 / 0.621 (290), r2 0.517 / 0.629 (259), r3 0.485 / 0.614 (293). Both miss 91-113; only the other sample
  misses 34-88; only A119b misses 2-6. So about half of the distance to A119b's 0.76 is which pairs a sample
  expresses (A119b has some 1,200 more linked pairs, easy ones), the other half is pairs linked on A119b and missed
  on the same genes elsewhere (cause not looked at). Gorilla shares too few named pairs (62, 83) to say anything.
- Wording: the stage has one weakness on every sample, relatives at about 80-85% identity; recovering them means
  relaxing the exon rule (a closed class: it cost precision each time).
