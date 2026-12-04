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
Registered. Jobs 4545622-4545625 were submitted on 2026-12-04 and CANCELLED the same day before they started (held by the account's node limit; the user is requesting more compute time). Nothing ran, no count exists. To resume: `cd $W/r2104_family_transfer && for g in a1 hg kb "or wtc1 wtc2 wtc3"; do sbatch -J r2104_${g%% *} run.sbatch $g; done`.
