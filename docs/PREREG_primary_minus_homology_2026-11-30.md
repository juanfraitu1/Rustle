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

Registered, not run.
