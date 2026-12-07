# Which multimappers Rustle uses, and on which score (consolidated 2026-12-07)

One place for the decisions about secondary alignments: which score defines a tie, which secondaries seed and assemble,
what can be assigned, and what the switches are. Each line names the register row it rests on
(`docs/NEGATIVE_RESULTS_REGISTER.md`); the newest evidence is row 2204 (`docs/PREREG_ms_metric_and_psv_2026-12-07.md`,
workspace `r2204_ms_metric`).

## 1. The two scores

minimap2 gives every alignment two scores. `AS` is the full alignment score; in splice mode it pays about 24 per intron.
`ms` is the best-scoring segment and pays nothing for introns. minimap2 ranks on `ms`, breaks exact ties by a hash, and
never looks at `AS` when it picks the primary (source read 2026-11-25; `memory: minimap2-primary-selection`).

| statement | evidence | row |
|---|---|---|
| `ms` is the score to define ties and bands on | a primary below a rival on AS is right in 99.7-100% of judged reads: it won on `ms` and loses on AS only by its introns | 1954, 2002 |
| "take the best AS" is wrong | wrong for 17% (HG002) and 40% (KB3781) of reads with an AS lead of 11-50 | 1786 |
| AS favours intronless copies | 207 OR6737 reads on processed ribosomal copies tie exactly on `ms` with the spliced parent; the parent is 24 x introns behind on AS and outside the AS pool in all 207 | 1953 |
| `ms` does not untie AS ties | 3,643 of 3,679 `ms`-tied reads are also AS-tied | 2002 |

## 2. What a lead on `ms` means (truth: the individual's own haplotypes)

HG002 on CHM13 and KB3781 on its own assembly, family reads; primary P against the best other alignment R (row 2204 part B;
the lead columns agree with row 2002).

| `ms` lead | reads (HG002) | both places fit the individual | when one fits, it is P | read carries a differing site |
|---|---|---|---|---|
| 0 (exact tie) | 3,653 | 0.986 (KB3781 0.968) | coin toss | 0.107 (votes equal in 0.993) |
| 1-5 (about one site) | 1,810 | 0.888 (0.990) | 107 of 124 | 0.983 |
| 6-10 (about two sites) | 1,333 | 0.637 (0.813) | 285 of 292 | 0.979 |
| > 10 | 115,995 | 0.034 (0.007) | 57,480 of 57,519 | 0.999 |

- **An exact `ms` tie is unresolvable.** Nothing in the read separates the places (row 2044: 91% identical over the read
  on the individual's own copies). Claim B1 holds on HG002 and misses its first bar by 0.008 on KB3781.
- **A lead of 1-10 is a real sequence difference against the reference** (B2 holds, 0.98-0.99), **but it does not assign**:
  both of the individual's copies still fit in 0.64-0.99 of judged pairs (B4 fails: one-fits 0.21 and 0.03), and a
  PSV call from one or two sites is at the fitting place in 0.89 / 0.78 of the pairs where one fits (B3 fails).
- **Three or more differing sites assign.** HG002: at lead 6-10 with a margin of >= 3 sites the call is right in 111 of
  111 and one place fits in 0.88; at lead > 10 it is right in 14,602 of 14,602. So the usable rule is the vote margin,
  not "any `ms` difference".
- Per read, nothing beats keeping minimap2's primary (row 1949); the EM across reads is worse on one-origin molecules.

## 3. Which secondaries seed and assemble

The main assembly seeds from the **own pool** (row 1984, cutoff 0.99 by the user, row 2043): a secondary seeds where a
primary read is placed and with introns a primary shows. Until 2026-12-07 it compared AS (arm T below, called "today"
in the table); since then the default is arm W (section 5). The family stages use the `good` pool (AS >= 0.98).
Row 2204 part A, every arm against today's rule T (planted seeds 1951-1953 E / S; OR6737, KB3781, WTC11 r1 on RefSeq):

| arm | rule | secondaries kept (OR6737) | exact chains v T (OR / KB / WTC) | real precision v T | planted isoform precision (mean of 6) | verdict |
|---|---|---|---|---|---|---|
| T | AS >= 0.99, gated (today) | 62,138 | 24,361 / 23,421 / 25,074 | - | 0.679 | reference |
| M | `ms` >= 0.99, gated | 23,066 | +3 / +4 / 0 | 0 / 0 / +0.0001 | 0.670 | **holds A1-A4: candidate** |
| U | T + every exact `ms` tie | 65,393 | +2 / 0 / 0 | 0 / 0 / -0.0001 | 0.665 | fails A2 by 0.003 |
| W | M + every exact `ms` tie | 26,125 | +6 / +4 / 0 | 0 / -0.0001 / +0.0001 | 0.658 | fails A2 (-0.021) |
| X | exact `ms` ties only | 11,696 | -14 / -8 / -11 | +0.0011 / +0.0005 / +0.0005 | 0.624 | fails A2 (-0.055) |
| V | T + every secondary within 10 `ms` | 73,364 | +38 / +5 / +5 | 0 / -0.0002 / -0.0007 | 0.554 | fails A2 (-0.125) |

Planted copies found and isoform recall are the same in all six arms; every arm keeps >= 0.999 of T's exact chains.
- **The gates on `ms` (M) give today's assembly with about a third of the secondaries.** That is the measured form of
  "ms is the better metric" for seeding.
- **Letting every exact tie seed (U, W) costs little and gains little**: +0 to +6 exact chains on real data, one or two
  more false copies in two of the three half-silent planted sets, planted precision -0.013 / -0.021 against a bar of
  -0.01. It is the user's statement as a switch (below), not a measured gain. Earlier forms of the same idea: rows
  1951, 1953, 1958, 2003, 2143.
- **Near ties must not all seed (V).** They are unresolvable for assignment (section 2) but seeding them everywhere gives
  about 13 more silent copies a transcript per half-silent set. The gated rule already admits them where a primary
  supports the place (row 2043: additions of the near-tie band are 15-18% correct, exact ties 29%).

## 4. What each step reads today

| step | score | rule | switch |
|---|---|---|---|
| minimap2's primary | `ms` | best `ms`, hash on ties | - |
| main assembly (`all`): own pool | `ms` (default) or AS | ratio 0.99 + a placed primary + its introns | `--seed-metric as\|ms`, `--seed-ties gated\|all` |
| family stages: `good` pool | AS | AS >= 0.98 x best | `--seed-as-ratio` |
| tie table, EM labels, support tier | `ms` | rival within 10 `ms` | - |
| read classes | CIGAR | `shared` = identical alignment at the other place, `contested` = differs | `RUSTLE_O2_READ_CLASS` |
| merged counts | read classes | only `shared` reads merge genes (user 2026-12-06: within 10 is not reliable ambiguity) | `RUSTLE_O2_MERGED_COUNTS` |
| PSV label per locus | =/X votes | supported at >= 2 reads, one-sided | `RUSTLE_O2_PSV=1` (opt-in) |

## 5. The switches of row 2204

**Defaults since 2026-12-07 (user): `ms` + `all` = arm W.** An unresolvable read seeds every place it ties at.
- `--seed-metric as|ms` (`RUSTLE_SEED_METRIC`; default `ms`): the score the own pool compares.
- `--seed-ties gated|all` (`RUSTLE_SEED_TIES`; default `all`): `all` = every secondary that ties exactly on `ms` with
  the read's best seeds and assembles at its place, whatever the gates say (arm U with `as`, arm W with `ms`).
- **AS fallback:** `--seed-metric as --seed-ties gated` is the assembly before this date, byte for byte (arm T). A resume
  record made before the change differs from the new default, so the assembly is redone on the next run.
- Checked: the driver's `as`, `ms` and `as` + `all` give the same assembly as arms T, M and U on a planted set.
- Not covered by the switch: the `good` pool of the family stages reads AS inside the assembler (Rust).

## 6. Decided, and open

Decided by the user 2026-12-07: the own pool compares `ms` by default; every exact `ms` tie seeds by default (arm W:
real chains +6 / +4 / 0, real precision within 0.0001, planted isoform precision 0.658 against 0.679, one or two more
false copies in two of three half-silent planted sets; accepted knowingly, below the registered bar A2).
Open:
1. The `good` pool of the family stages still reads AS (inside the assembler).
2. A PSV assignment rule for reads with >= 3 differing sites: the table says it would be right, but those reads are
   almost all already right at the primary (lead > 10: 0.999), so it would change few reads. Not built.

## Limits

Both truth samples are seen for lead tables (row 2002); the vote columns are new. One reference per sample. A "site" here
is a difference between two places of the reference inside the read, not a site fixed across haplotypes (row 2111) and
not confirmed by a second read. The planted sets have sample = reference, which favours precision claims. Part A's real
samples are scored on RefSeq chains, which cannot see a correct transcript of an unannotated copy.
