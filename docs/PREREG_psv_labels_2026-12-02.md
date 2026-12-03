# PREREG row 2074: a sequence label for the loci tied reads seed (2026-12-02)

Registered before any result. Script `bench/o2_truth/psv_labels.py` (self-test passes), workspace `~/ws/r2074_psv_labels`.

## Question (user, 2026-12-02)
"Completely undecidable reads should be used to seed loci, then we will have all the possible places a read can belong to;
then checking for PSVs, or ensuring that the differences are not simple errors, should be the next step."
Step 1 is today's `o2` stage: near-tie secondaries seed every family place they fit (pool `good`); the EM labels
(`expressed` / `shared` / `homology_only`) come from READ COUNTS only (`em_filter.py`: `shared` = no read placed there alone).
Step 2 exists only as row 1870's check on annotated copies. This row runs that check on the `o2` loci, with an error filter.

## The label (per locus that shares a tied read with another)
For every read the tie table (`PREFIX.o2.ties.tsv.gz`, ms gap <= 10) lists at two loci A and B: its best-AS record at each
(`--eqx`). A read position where one record has `=` and the other `X` is DISTINGUISHING; the read votes for the locus it
matches, at that locus's reference position. A position is SUPPORT only when >= 2 different reads vote for it there
(MINREC = 2: a single read's error is not support).
- `identical`: no partner pair has a distinguishing position on any shared read (the reads cannot tell the places apart)
- `contradicted`: some covered partner has recurrent support and this locus has none against it
- `supported`: recurrent support against every covered partner
- `weak`: the rest (single-read votes only)

## Data
- Planted: the 12 sets of row 1991 (seeds 1994 / 1995; 3 / 2 / 1 reads per copy; scenarios E, S), sample = reference,
  `--eqx` BAMs, `o2` at `RUSTLE_O2_MIN_EM=1` (today's default; row 1994 showed planted sets identical under the locus rule
  change). Truth by unit (`units.tsv`, identical copies = one unit), transcripts to copies as `label_score.py`.
- Real: HG002 Kinnex on CHM13, row 1931's `g.multicopy.gtf`; labels rerun here with today's driver call (`em_filter.py
  --min-em 1 --label --weighted 1 --ties`). Truth: row 1785's judged reads (`r1785_truth_repair/hg/reads.tsv`), decidable
  only. A locus is EXPRESSED when >= 1 decidable read originates on it, SILENT when >= 2 decidable reads have a candidate on
  it and none originates there; other loci are not scored.

## Target and bars
Target loci = no read placed there alone (EM `shared` or `homology_only`, placed 0): the places only tied reads reach.
Each bar needs >= 20 loci in its denominator, else "too few". Planted pooled over the 12 sets; HG002 whole.
- P1: `supported` target loci are expressed >= 0.90
- P2: `contradicted` target loci are silent >= 0.80
- P3a: of silent target loci the EM calls `shared`, PSV calls `contradicted` >= 0.25 (it corrects the counts' false shares)
- P3b: of expressed target loci, `contradicted` <= 0.05 (it does not take away real places)
- D (description): share `identical`.
- S0 gate: every locus with a shared tied read gets a label (per run).

## Prediction
Planted: P1, P2, P3a, P3b hold (sample = reference, errors random). HG002: P1 holds, P2 FAILS (the individual's alleles are
not the reference copies' bases), P3a fails, P3b holds; `identical` is the majority (row 2044: 91% of undecidable near ties
are identical over the whole read).

## Reading
All four hold on HG002 -> offer the label as an opt-in column of `o2` (default is the user's call). Otherwise report what
holds; no change to the pipeline.

## Panel first
One planted set (s1994.n3 E) and HG002 chr15 + chr17, 1 h 30 wall: runtime and S0 only, bars not read on the panel.

## Run note (panel, before any bar was read)
First panel (job 4537070): planted part ran (S0 HOLDS, 126 of 126, 6 s); HG002 failed before labelling: row 1931's
`g.molecules.tsv` links into a deleted temporary folder. The labels now use the BAM's own score table
(`HG002_kinnex.t2t.bam.as_table.tsv`), which is the driver's fallback when PREFIX.molecules.tsv is absent. Nothing else changed.
Second panel (job 4537074): the label step for HG002 ran (40,627 loci: expressed 38,088, shared 213, homology_only 2,326);
the PSV labelling on chr15 + chr17 ran out of memory and time (tied reads chain the SD loci into a few giant components; a
per-base dictionary per record). Implementation changed, rule unchanged: records kept as = runs plus X positions, votes
per read without components, loci read in parallel. Check: the planted panel must give the same labels as the first run.

## Current state (2026-12-02, job 4537138, 3 min)
S0 holds on all 12 planted sets and on HG002 (3,004 of 3,004 loci).

| target loci | supported | weak | identical | contradicted |
|---|---|---|---|---|
| planted, expressed (599) | 111 | 137 | 128 | 223 |
| planted, silent (132) | 1 | 42 | 19 | 70 |
| HG002, expressed (40) | 8 | 17 | 2 | 13 |
| HG002, silent (73) | 5 | 37 | 1 | 30 |

| bar | planted | HG002 |
|---|---|---|
| P1 supported are expressed >= 0.90 | 111 of 112 = 0.991 HOLDS | 8 of 13, too few |
| P2 contradicted are silent >= 0.80 | 70 of 293 = 0.239 FAILS | 30 of 43 = 0.698 FAILS |
| P3a EM-shared silent called contradicted >= 0.25 | 0 of 11, too few | 0 of 4, too few |
| P3b expressed called contradicted <= 0.05 | 223 of 599 = 0.372 FAILS | 13 of 40 = 0.325 FAILS |

Prediction: wrong on planted (I expected all four to hold); on HG002 P2 fails as predicted, P3b fails against the
prediction, `identical` is NOT the majority among target loci (3 of 113; the row 2044 figure is per read, not per locus).
Reading (registered): not all bars hold -> reported, no pipeline change.
What holds: `supported` is a reliable positive on planted data (0.991) and marks 111 of 599 real tie-only places.
What does not: `contradicted` is not evidence of silence. Post hoc reading, not tested: a real copy with 1-3 reads cannot
reach 2 reads at one position while a deeper partner does, so "no recurrent support" is mostly thin coverage.
Files: `~/ws/r2074_psv_labels/result.planted.txt`, `result.hg.txt`, `hg.tsv`, `planted/*.tsv`.
