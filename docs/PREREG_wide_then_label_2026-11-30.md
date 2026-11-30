# PREREG row 2000: seed from a wider band, find out later which models have no expression

2026-11-30. Workspace `r2000_wide_then_label`. Scripts `bench/o2_truth/label_keep.py`, `silent_models.py`. Written before any
score of this row was made.

## Idea (user)

"We could assemble possible members but still find out they have no expression later." Earlier rows measured the two
halves apart: wider seeding pools add wrong transcripts (row 1959), and the labels of stage `o2` mark silent copies
(`homology_only`). This row measures them together: wide pool, then the transcripts the labels call `homology_only` removed.

## Part A: family copies (cached assemblies, scoring only)

Nine planted sets of row 1952 (seeds 1967-1969; E and S at 60 reads per isoform, E at 3 reads), all used before
(development data, said). Pools: today (AS >= 0.98 x best), 0.95, 0.90 (assemblies of row 1959). Labels:
`em_filter.py --label --weighted 1` (cached for 0.95 / 0.90, made here for today's). Keep rules: all; without
`homology_only`; `expressed` only. Scorer `bench/o2_families/score.py` (exact isoforms, isoform precision, false copies).

- **A1 (the idea gains)**: pool 0.90 without `homology_only` has >= 2% more exact isoforms than today's pool under the same
  rule, in >= 5 of 9 sets. Prediction: FAILS (row 1959: exact unchanged at 60 reads).
- **A2 (the later check removes the cost)**: its isoform precision is within 0.02 of today's pool under the same rule, in
  >= 7 of 9 sets. Prediction: FAILS (the label is per locus; wrong transcripts also sit on expressed loci).
- **A3 (the check is safe)**: removing `homology_only` loses <= 1% of the exact isoforms of the unfiltered assembly, in every
  set and pool. Prediction: holds at 60 reads, may fail at 3.

## Part B: genes and pseudogenes (new runs, small)

Row 1909's planted reads (150 genes + 417 processed pseudogenes; tandem and dispersed pairs with one mate silent).
Scenario G = genes expressed, pseudogenes silent; P = the reverse. Cached BAMs (`-p 0.1`). Pools 0.98 (today), 0.90 and
0.30 (the band of stage `members`), each: assemble, families, multicopy, labels (helper `arm` of row 1942).
`silent_models.py`: per planted locus, has a transcript / all its transcripts `homology_only` / exact model.

- **B1**: pool 0.30 gives a transcript to >= 50% of the silent pseudogenes (G) and of the silent genes (P).
  Prediction: FAILS (under 50%).
- **B2**: >= 90% of the silent loci with a transcript have only `homology_only` transcripts, each pool, both scenarios.
  Prediction: holds.
- **B3**: expressed loci with an exact model at pool 0.30 >= 99% of today's pool, both scenarios. Prediction: holds.

## Reading

The idea is worth building only if A1 holds, or if B1 + B2 + B3 hold together (silent relatives modelled, flagged and at no
cost: an "available members" layer made by the assembler). Anything else = the candidate list of stage `members` stays the
way to show relatives.

## Limits (known before the run)

- Planted reads; the sample equals the reference (no private variants, no alleles).
- Part A's sets were seen in rows 1952 and 1959 (not with these keep rules).
- "Later check" = the default labels (abundance and scores over reads). The opt-in sequence test is not an arm.
- The driver snapshot of the job is the working copy of 2026-11-30 (it carries another session's uncommitted edits).
- No real sample.

## Current state

Registered, not run.
