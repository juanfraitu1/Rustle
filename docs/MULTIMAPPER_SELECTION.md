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
| PSV label per locus | =/X votes | supported at >= 2 reads, one-sided | `RUSTLE_O2_PSV` (default ON since 2026-12-07, row 2206; rule 3 = carry / fit / lack reads) |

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
0. Row 2211: counting over the places within 10 ms (today's merged counts use identical alignments only, user ruling
   2026-12-06); whether to trade precision for the +22 to +84 chains of a wider gate. Seeding stays as is otherwise.
1. The `good` pool of the family stages still reads AS (inside the assembler).
2. A PSV assignment rule for reads with >= 3 differing sites: the table says it would be right, but those reads are
   almost all already right at the primary (lead > 10: 0.999), so it would change few reads. Not built.

## 7. The largest pool that still helps (row 2211, 2026-12-08)

`docs/PREREG_effective_pool_2026-12-08.md`, workspace `r2211_effective_pool`. The BAMs hold secondaries down to 0.1 x the
best chain score (`minimap2 -N 50 -p 0.1`).

**Truth by gap** (`bench/o2_truth/pool_truth.py`): share of secondary places the molecule can come from, and the error of
counting a read equally at the primary and every place within G (total variation against its origin loci).

| ms gap to the primary | true place, HG002 | true place, KB3781 | counting rule | error HG002 (tied reads) | error KB3781 |
|---|---|---|---|---|---|
| 0 | 0.994 | 1.000 | primary only | 0.053 (0.500) | 0.0100 |
| 1-3 | 0.905 | 1.000 | + exact ties | 0.033 (0.044) | 0.0095 |
| 4-5 | 0.888 | 0.993 | + within 3 | 0.032 (0.043) | 0.0094 |
| 6-10 | 0.663 | 0.822 | + within 5 | 0.026 (0.040) | 0.0044 |
| 11-20 | 0.361 | 0.025 | + within 10 | **0.024 (0.038)** | **0.0041** |
| 21-50 | 0.180 | 0.034 | + within 20 | 0.028 (0.044) | 0.0153 |
| 51-100 | 0.013 | 0.012 | + within 50 | 0.052 (0.072) | 0.0369 |
| > 100 | 0.001 [226,000 places] | 0.001 [262,000] | + every secondary | 0.676 (0.129) | 0.737 |

B1-B5 hold. **For counting, the effective pool is the primary plus every place within 10 ms**; exact ties alone remove most
of the error of tied reads (0.50 -> 0.04); beyond 10 the error rises, and nine in ten of the BAM's secondary places are
more than 100 behind and true in 1 of 1,000.

**Seeding arms against the default W** (gates at ms >= 0.99 x best + exact ties; OR6737 / KB3781 / WTC11 r1):

| arm | secondaries kept (OR6737) | exact chains v W | real precision v W | planted isoform precision | false copies (3 S sets) | transcripts where no primary covers |
|---|---|---|---|---|---|---|
| P primaries only | 0 | -56 / -19 / -26 | +0.0014 / +0.0011 / +0.0010 | 0.705 | 72 | 7 / 7 / 4 |
| W default | 26,125 | 24,367 / 23,425 / 25,074 | - | 0.658 | 88 | 15 / 9 / 51 |
| W3: + within 3 ungated | 26,544 | +1 / 0 / 0 | 0 | 0.657 | 89 | 16 / 9 / 54 |
| W10: + within 10 ungated | 33,755 | +37 / +6 / +5 | 0 / -0.0001 / -0.0007 | 0.553 | 125 | 50 / 20 / 173 |
| G95: gate at 0.95 | 80,773 | +22 / +26 / +14 | -0.0030 / -0.0014 / -0.0015 | 0.638 | 88 | 21 / 11 / 54 |
| G90 | 125,833 | +41 / +29 / +25 | -0.0043 / -0.0025 / -0.0026 | 0.628 | 88 | 30 / 15 / 57 |
| G50 | 560,440 | +84 / +42 / +36 | -0.0054 / -0.0040 / -0.0046 | 0.597 | 89 | 115 / 62 / 128 |
| G10: every secondary, gated | 1,293,165 | +94 / +35 / +24 | -0.0062 / -0.0040 / -0.0060 | 0.572 | 89 | 296 / 132 / 223 |

- **Q1 FAILS on its bars, with a real gain:** secondaries add 19-56 exact chains over primaries only at -0.001 precision,
  but on planted reads primaries only is better on every measure (precision 0.705 v 0.658, 16 fewer false copies, 4 more
  expressed copies found). Planted reads have sample = reference, which favours the primary.
- **Q2 FAILS as a gain:** ties within 3 change nothing measurable (+1 chain, +1 false copy). Not worth a rule.
- **Q3: no gate below 0.99 is "not worse"** (my prediction of 0.95 / 0.90 was wrong). A wider gate is a trade: every step
  adds exact chains (up to +84) and loses precision (300-1,300 more transcripts per sample). The gate holds false copies
  flat; what grows is transcripts inside expressed places and, from 0.50 down, single-exon transcripts where no primary
  read lies (15 -> 296 on OR6737: the pseudogene artefact). Recall peaks at 0.50; at 0.10 it falls on two samples.
- Ungated within 10 (W10) is the worst choice for precision, yet 22 of its 38 multi-exon secondary-only transcripts on
  OR6737 are exact RefSeq chains: real copies with no primary read. They are not separable from the false ones here.

## Limits

Both truth samples are seen for lead tables (row 2002); the vote columns are new. One reference per sample. A "site" here
is a difference between two places of the reference inside the read, not a site fixed across haplotypes (row 2111) and
not confirmed by a second read. The planted sets have sample = reference, which favours precision claims. Part A's real
samples are scored on RefSeq chains, which cannot see a correct transcript of an unannotated copy.

## 8. Default since 2026-12-09 (user; row 2241, `PREREG_seed_mapq_ties_2026-12-09.md`); its mapping-quality cut was dropped the same day, see section 9

The main assembly reads only (a) primaries with mapping quality >= 20 and (b) every alignment of a read whose second
place is within 3 `ms` of its best, when the alignment is within 3 of that best. No other secondary; a primary under 20
without such a tie is left out. `--seed-ties strict` (`RUSTLE_SEED_MIN_MAPQ` 20, `RUSTLE_SEED_TIE_GAP` 3; 0 = exact
ties only). `--seed-ties all` is the default of sections 1-7 (arm W).

Against W: real reads keep 0.997-0.999 of the exact chains at +0.001 precision (OR6737, KB3781, WTC11 r1); planted
families find 580 v 587 of 609 copies, isoform recall 0.776 v 0.816, isoform precision 0.584 v 0.658. The user set
the default knowing the planted cost of row 2143.

## 9. Default of 2026-12-09, second change: no mapping-quality cut (rows 2242, 2243)

Seeding = every primary + every alignment within 3 ms of the read's best ms (`RUSTLE_SEED_MIN_MAPQ` unset = 0). The cut at 20 of section 8 dropped primaries of low quality that lead their second place by 4+ ms, the reads that reach a differing base; copies were then assembled from their tied shorter reads as parts of a model. Without the cut, on nine planted sets beyond the development one and five real samples: copies found and isoform recall equal to `--seed-ties all`, isoform precision 0.64 v 0.68, real exact chains 0.9992-0.9999 of `--seed-ties all` at 0.0005-0.001 higher precision. See `PREREG_false_copy_causes_2026-12-09.md` and `PREREG_seed_no_cut_confirm_2026-12-09.md`.

## 10. Default of 2026-12-09, third change: window 10 ms (user decision)

`RUSTLE_SEED_TIE_GAP` unset = 10 (3 in sections 8-9; `RUSTLE_SEED_TIE_GAP=3` gives the rule before). The user chose it
knowing row 2267 (`docs/PREREG_seed_gap_5_10_2026-12-09.md`): on the six planted sets the wider window finds 842 planted
isoforms against 838, with 125 false copies against 93 and isoform precision 0.702 against 0.783. Check on mouse + SIRV:
see the driver check of row 2268 (`docs/PREREG_one_read_cut025_2026-12-09.md`).

## 11. Default of 2026-12-10: window back to 3 ms (user decision)

User 2026-12-10: "10 is not useful". `RUSTLE_SEED_TIE_GAP` unset = 3 again. Every primary still seeds, whatever its
mapping quality or `ms` (`RUSTLE_SEED_MIN_MAPQ` unset = 0, row 2243); the window only decides which other alignments
of the same read seed too. Evidence against 10: row 2267 (no gain, more false copies) and the 12-sample comparison
page, where the 10 ms window gave from 53 fewer to 153 more correct transcripts than primary only (3 ms: 5 to 86
more on every sample), because the within-sample one-read score drops for the same chains (row 2276).
Driver check with every default of 2026-12-10 (job 4594871): mouse heart 13,066 / 21,613 (0.6045), SIRV 50 / 50;
mouse adrenal 14,324 / 23,576 (0.6076), SIRV 53 / 54 (the wrong chain is the old one). Driver tests 32 + 10 + 41 pass.
12-sample comparison page at 3 ms (round 6): default seeding against primary only gives 18 to 610 new loci and from 28 fewer to 97 more correct RefSeq transcripts per sample (10 ms: 53 fewer to 153 more), precision higher than at 10 ms on every sample. Still fewer on PPA_PR00251 (-28) and PAB_AG06213 (-9): the one-read step keeps fewer models under default seeding than under primary only on 11 of 12 samples (within-sample score, row 2276).
