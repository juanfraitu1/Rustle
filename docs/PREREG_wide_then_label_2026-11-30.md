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

Run (job 4524278, 211 s). Outputs `r2000_wide_then_label/A/*/out.txt`, `B/`, `run.4524278.out`.

## Outcome

All six claims fail (A1, A2, B1 as predicted; A3, B2, B3 against my prediction).

Part A, pool 0.90 against today's pool, both without `homology_only` (exact isoforms; isoform precision):

| set | today | pool 0.90 |
|---|---|---|
| 1967 E, 60 reads | 194; 0.669 | 194; 0.562 |
| 1968 E | 196; 0.671 | 196; 0.573 |
| 1969 E | 196; 0.671 | 196; 0.558 |
| 1967 S, half silent | 96; 0.604 | 96; 0.558 |
| 1968 S | 104; 0.578 | 104; 0.510 |
| 1969 S | 103; 0.599 | 103; 0.557 |
| 1967 E, 3 reads | 155; 0.752 | 154; 0.700 |
| 1968 E, 3 reads | 152; 0.734 | 150; 0.761 |
| 1969 E, 3 reads | 156; 0.739 | 163; 0.668 |

- **A1 FAILS**: more exact isoforms in 1 of 9 sets. **A2 FAILS**: precision within 0.02 in 1 of 9.
- **A3 FAILS**: removing `homology_only` loses 0.5-1.5% of the exact isoforms (all expressed), 1-7% (half silent), 6-7%
  (3 reads). What it buys at today's pool on the half-silent sets: false copies 45 / 48 / 40 -> 15 / 15 / 18, precision
  0.45 / 0.42 / 0.49 -> 0.60 / 0.58 / 0.60.

Part B (loci with a transcript; of those, all transcripts `homology_only`; exact model):

| locus class | pool 0.98 | pool 0.90 | pool 0.30 |
|---|---|---|---|
| G: silent pseudogenes (417) | 0 | 0 | 16; 16; 0 |
| G: silent tandem mates (150) | 70; 37; 40 | 79; 45; 46 | 116; 90; 43 |
| G: silent dispersed mates (128) | 31; 26; 12 | 57; 52; 21 | 90; 84; 31 |
| G: expressed tandem copies (150), exact | 101 | 96 | 89 |
| P: silent genes (150) | 1; 0; 0 | 1; 0; 0 | 86; 86; 13 |
| P: expressed pseudogenes (417), with a transcript; exact | 139; 127 | 139; 125 | 82; 47 |

- **B1 FAILS**: silent pseudogenes 3.8%; silent genes 57% (that half holds).
- **B2 FAILS**: silent tandem mates are all `homology_only` in 53% (today's pool) to 78% (0.30).
- **B3 FAILS**: exact models of expressed tandem copies 101 -> 89, of expressed pseudogenes 127 -> 47. Cause not looked at.

Reading: not worth building. A wider seeding pool adds no exact isoform, costs precision and models of expressed loci, and
the labels do not undo that. One positive fact: from expressed pseudogenes the 0.30 band models 86 of 150 silent parent
genes, every one labelled `homology_only` (13 exact) - but in the same assembly the expressed pseudogenes lose their models,
so this belongs in a side list (stage `members`), not in the seeding pool.
