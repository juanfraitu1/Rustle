# PREREG row 2001: the primary layer with the `homology_only` transcripts also removed

2026-11-30. Workspace `r2001_primary_minus_homology`. Written before any score of this row.

## Question (user, after row 2000)

Row 1952: the primary-support layer raises isoform precision at no loss of exact isoforms. Row 2000: removing
`homology_only` cuts false copies but loses exact isoforms. Untested: both together.

## Data and arms (cached, scoring only)

The nine planted sets of row 1952 (seeds 1967-1969: E and S at 60 reads per isoform, E at 3 reads), today's pool
(`rg.multicopy.gtf`), all seen before. Labels of row 2000 (`r2000_wide_then_label/A/*/today.gtf`). Layers recomputed with
today's `support_tier.py --reads` on the cached provenance tables (contested primaries do not count).

Arms: all; `primary_tier` (>= 1 uncontested primary carries the chain); layer `primary` (>= 2); each of the two without
the transcripts labelled `homology_only` (`label_keep.py --labels`). Scorer `bench/o2_families/score.py`.

## Claims (combination = primary tier without `homology_only`, against the primary tier alone)

- **C1**: false copies lower by >= 25% in 3 of 3 half-silent sets. Prediction: holds.
- **C2**: exact isoforms lost <= 1% in each of the 9 sets. Prediction: FAILS (the exact isoforms row 2000 lost are
  primary-carried).
- **C3**: isoform precision >= +0.03 in 3 of 3 half-silent sets. Prediction: FAILS.

Worth a switch only if C1 and C2 hold. The same three numbers are reported for layer `primary`, without a claim.

## Limits

Planted reads, sample = reference, development seeds; no real sample; copies, not units.

## Current state

Run. Outputs `r2001_primary_minus_homology/s*/out.txt` (registered), `s*/old.out.txt` (post hoc).

## Outcome

Exact isoforms; false copies; isoform precision. Ranges over the three seeds.

| arm | all expressed, 60 reads | half silent, 60 reads | all expressed, 3 reads |
|---|---|---|---|
| everything | 197; 0; 0.65-0.66 | 103-105; 40-48; 0.42-0.49 | 162-168; 0; 0.73-0.76 |
| primary tier, today's definition | 65-67; 0; 0.83-0.87 | 32-34; 0; 0.81-0.92 | 48-49; 0; 0.75-0.78 |
| the same without `homology_only` | 65-67; 0; 0.83-0.87 | 32-34; 0; 0.81-0.92 | 46-49; 0; 0.74-0.78 |
| POST HOC: tier of row 1952 (every primary counts) | 197; 0; 0.80-0.82 | 103-105; 24-28; 0.61-0.63 | 140-146; 0; 0.81-0.84 |
| POST HOC: the same without `homology_only` | 194-196; 0; 0.81-0.83 | 96-104; 14-18; 0.67-0.69 | 136-137; 0; 0.81-0.84 |

- **C1 FAILS** (my prediction wrong): today's primary tier has no false copy to remove.
- **C2 FAILS**: two 3-read sets lose 2% and 4% of their exact isoforms.
- **C3 FAILS**: precision unchanged.
- Not registered, seen in the run: today's tier definition keeps a third of the exact isoforms on these sets (64% of the
  planted reads are near-tied, so most primaries are contested). Row 1952's "no exact isoform lost" belongs to the old
  definition.
- Post hoc: on the old tier, removing `homology_only` halves the remaining false copies at 1-7% of the exact isoforms.

No switch built.
