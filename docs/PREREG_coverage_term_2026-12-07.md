# PREREG: coverage along the locus inside the EM of the `o2` labels (row 2205, 2026-12-07)

**Why.** The advisor's objection (relayed 2026-12-07): "expressed" cannot mean "a read with a primary alignment overlaps
the locus"; between near-identical copies the primary is arbitrary, a true copy can be overlooked and a shadow copy or
pseudogene with thin coverage overstated. The literature search (vault note `Topics/Expressed_Locus.md`) found one
definition the pipeline does not use: oarfish's coverage term, which penalises an assignment to a transcript whose
reads pile on one part of it. The user asked to implement it: "can we implement the penalization for a copy covered
only in part".

## What is built (opt-in, written before any run; no default changes)
- `bench/o2_families/coverage_term.py`: oarfish's coverage model on loci. A locus's merged exons are laid end to end and
  cut into 100-base segments. Every alignment the tie table counts (primaries, and secondaries within 10 `ms` of the
  read's best) adds to each segment the fraction of it that the alignment covers; 1% of the locus's alignments is added
  to every segment. With E = the mean segment count, a segment gets p = 1 / (1 + exp(-A (E - c) / E)), A = 2 (oarfish's
  default, not tuned). An alignment's probability = the mean of p over the segments it covers, weighted by the covered
  fraction. Static, as in oarfish. Standalone it writes a per-locus table (segments, alignments, `covered` = share of
  segments any alignment touches, `cv`).
- `bench/o2_families/em_filter.py --coverage A` (needs `--weighted`): a candidate's EM weight is multiplied by its
  coverage probability relative to the read's best-covered candidate. A read with one candidate stays placed, and
  `expressed` keeps its meaning, so only the EM count, and with it `shared` against `homology_only`, can change.
- Differences from oarfish, stated: loci of an assembly, not annotated transcripts; one profile per locus, not per
  isoform; the weighted mean over covered segments is normalised by the covered fraction.
- Self-tests: `coverage_term.py --selftest`, `em_filter.py --selftest` (both pass).

## Arms
`T1` = today's label call (`--min-em 1 --label --weighted 1`); `T1c` = the same with `--coverage 2`.
Two sets of loci:
- `dn`: the assembly the pipeline labels (`rg.multicopy.gtf`). This is the arm that decides.
- `an`: the planted copies as loci (`plant/loci.gtf`, silent copies included). Descriptive: here a locus's extent does
  not come from the reads, so a copy covered only in part can exist.

## Data (planted reads with ragged ends, all reused; nothing new is planted unless the claims hold)
Human named families, seeds 1920-1924, scenarios E and S (`r1918_rerun_ragged/lab`); Y-ampliconic E, D, S
(`r1918_rerun_ragged/yag`; D = one copy 10x, the others a third); gorilla own families E, S (`r1917_ragged_reads/g`);
human seeds 1927-1929, S (`r1921_weighted_em/c`). Scorer `label_score.py` (by unit). Not blind: the `T1`-like figures
of these sets are known from row 1921 (with `--min-em 2`); no `T1c` figure has been looked at.

## Claims (arm `dn`, `T1c` against `T1`)
- K1: over the eight human S sets (seeds 1920-1924, 1927-1929), silent units labelled `expressed` or `shared`, summed,
  fall by at least 3.
- K2: over all eighteen sets, expressed units labelled `homology_only`, summed, rise by at most 1.
- K3: gorilla S and Y-ampliconic S: silent units labelled `expressed` or `shared` do not rise.
K1 + K2 + K3 = confirm on one fresh seed, then a candidate; the default is the user's call. Otherwise the switch stays
an opt-in tool and is not offered again without a new design.

Reported, not deciding:
- The same three counts in arm `an`.
- Premise P1 (arm `an`, scenario S, the eight human sets; `premise.py` in the workspace): among copies with at least two
  alignments, a silent copy has a lower `covered` than an expressed one, AUC >= 0.70.

## Predictions (mine)
K1 FAILS (change of 0 to 2 units). In arm `dn` a locus assembled from tied reads is evenly covered by construction, so
the term has little to act on. K2 holds or fails by a unit or two: an expressed copy whose truncated reads pile at the
3' end may lose reads to a partner. K3 holds. P1 FAILS (AUC under 0.70): reads that tie between two copies are
near-identical over their whole length, so a silent copy they reach is covered like its partner. Arm `an` moves more
than `dn`, in both directions.

## Limits
- Processed pseudogenes are mostly outside the 10 `ms` band (row 1955: 0 of 291), so the EM never sees them and this
  term cannot act on them; the gene / pseudogene set of row 1909 is therefore not run.
- Planted reads, sample = reference. Real data have no truth for labels.
- A = 2 and 100-base segments are oarfish's defaults; no other value is tried.

## Cost
One job, about 0.3 node-hours (cap 1).

## Current state
RUN 2026-12-07 (job 4563689, all 72 label runs exit 0). **K2 FAILS: not a candidate.** The switch stays an opt-in tool.

### Outcome
Arm `dn` (the assembly's loci, deciding), `T1` -> `T1c`:

| claim | count | T1 | T1c | verdict |
|---|---|---|---|---|
| K1 | silent units labelled `expressed` or `shared`, eight human S sets | 36 | 27 | HOLDS (-9; I predicted it would fail) |
| K2 | expressed units labelled `homology_only`, all eighteen sets | 28 | 59 | **FAILS** (+31, bar +1) |
| K3 | silent units labelled `expressed` or `shared`, gorilla S / Y S | 3 / 3 | 3 / 3 | holds |

K2 rises in fifteen of the eighteen sets (for example gorilla S 0 -> 2, Y-ampliconic S 0 -> 3, D 2 -> 4, human seed
1927 S 1 -> 4), so it is not one set. No unit loses its transcript (absent units unchanged in every set): only labels
move.

Arm `an` (planted copies as loci, descriptive): K1 count 40 -> 30, K2 count 20 -> 48. The same trade; an annotation
does not rescue it.

Premise P1 (arm `an`, eight human S sets): 370 silent copies reached and 560 expressed ones, median `covered` 1.000 for
both, AUC 0.669: **FAILS** (bar 0.70, as predicted). A silent copy that tied reads reach is covered over its whole
length like its partner.

**Reading.** The term removes a quarter of the shadow labels (9 of 36) and pays for it with 31 truly expressed units
called `homology_only`: more than three true copies overlooked for each shadow copy removed. It trades the advisor's
first error for his second, as the unique-reads and MAPQ rules in the literature do. The reason is in P1: partial
coverage is not what distinguishes a shadow copy here, so the term mostly reacts to uneven coverage of real copies
(ragged read ends, isoforms that use different exons of one locus).

**My predictions.** K1 fails: WRONG (it holds). K2 "holds or fails by a unit or two": WRONG in size (+31). K3 holds:
right. P1 fails: right. Arm `an` moves more than `dn`: wrong, they move alike.

**Limits.** Planted reads, sample = reference. One profile per locus, so alternative isoforms make a real locus look
uneven; a per-isoform profile was not tried. A = 2 and 100-base segments only. Real data not run. Cost: about 0.01
node-hours (the job ran 44 s).
