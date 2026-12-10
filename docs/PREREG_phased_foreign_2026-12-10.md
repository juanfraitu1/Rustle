# Phased variants in a library that holds reads of another species: pre-registration (row 2335)

2026-12-10. Follows rows 2330-2332 (`PREREG_phased_variants`, `_blocks`, `_dense` of 2026-12-10), same user goal.
Written before the run.

## Current state

- RUN 2026-12-10 (jobs 4599540 and 4599541). **F1 FAILS (0.967, bar 0.98; predicted to hold: wrong). F2-F5 hold.**
  The switch takes most of the chimpanzee library's false sites (0.928 -> 0.967) and costs clean libraries nothing,
  but does not bring that library to the level of the clean ones. The warning works. Both stay opt-in / log only.

## Why

Rows 2331 / 2332: on the chimpanzee cell-line library `PTR_AG18354_lcl` the `PASS` sites are 0.657 true, 0.928 with
the `dense` flag. The reads behind the false sites fit the Bornean orangutan genome (0.31 differences per 100 bp
against 2.62 on chimpanzee; the chimpanzee's own reads 0.29). The claim to test: **the failure is the library, not the
method.** If so, leaving out the foreign reads must bring this library to the level of the clean ones.

## What is built (opt-in; unset = the stage as before)

- `HAP_MAX_SUBS=0.01` (read by `hap_phase.py`): a read whose substitutions exceed that share of its aligned bases is
  not read by the stage. One value, taken from the two means above (own reads about 0.1 % substitutions, foreign
  reads about 2 %); nothing was tuned. For accurate reads only (HiFi / Kinnex); not for noisy reads.
- A warning in the stage log (with `HAP_FASTA`) when `dense` blocks hold >= 0.15 of the block sites (0.03-0.06 in five
  clean libraries, 0.32 in the chimpanzee library).

## Test

The chimpanzee library is seen (rows 2331 / 2332): this is a test of the cause, not a fresh sample. Clean controls:
Sumatran orangutan AG06213 and HG002 (all autosomes), with and without the switch. Truth as in row 2330.

| | measure | bar | predicted |
|---|---|---|---|
| F1 | chimpanzee with the switch: `PASS` sites heterozygous | >= 0.98 | holds (0.98-0.99) |
| F2 | chimpanzee with the switch: wrong side <= 0.01; sequences on different assemblies >= 0.97; truth found as `PASS` >= 0.70 | all | hold (found narrowly) |
| F3 | the warning: printed for the chimpanzee without the switch, not with it, and for no clean library | all | holds |
| F4 | clean libraries with the switch: used reads lost <= 0.01; `PASS` heterozygous not lower by more than 0.003; found as `PASS` not lower by more than 0.01 | all, both libraries | holds |
| F5 | unset and `HAP_MAX_SUBS=0`: the five default products of HG002 chr21 against the script of HEAD | byte-identical | holds |

## Decision

F1 and F2 hold: the failure of rows 2331 / 2332 on this library was its foreign reads, and with the switch the VCF of
such a library is as good as that of a clean one. F4 decides whether the switch is harmless enough to offer as a
default for accurate reads (the user's call either way). Nothing is retuned inside this row. Wall limit 1 h 30 on one
node; estimate under 1 node-hour.

## Result (2026-12-10)

Run directory `r2335_phased_foreign` (`warn/` = the same script without the switch).

| | chimpanzee AG18354 | Sumatran orangutan AG06213 | HG002, all autosomes | |
|---|---|---|---|---|
| `PASS` heterozygous, without -> with the switch | 0.928 -> 18,991 of 19,648 = **0.967** | 0.992 -> 42,654 of 42,825 = 0.996 | 0.985 -> 39,304 of 39,781 = 0.988 | F1 FAILS; F4 holds |
| truth found as `PASS` | 0.700 -> 0.721 | 0.829 -> 0.835 | 0.731 -> 0.735 | F2, F4 hold |
| wrong side | 4 of 18,974 | 0 of 42,648 | 2 of 39,266 | F2 holds |
| sequences on different assemblies | 0.995 | 0.999 | 0.995 | F2 holds |
| used reads lost | 0.020 | 0.006 | 0.004 | F4 holds |
| `dense` sites | 9,681 -> 356 | 2,623 -> 647 | -> 343 | |
| warning without / with the switch | yes (0.32) / no | no / no | no / no | F3 holds |

F5: unset and `HAP_MAX_SUBS=0` give the five default products of chr21 byte-identical to the script of HEAD.

- The claim "the failure is the library" is supported in direction (false `PASS` sites 1,481 -> 657) but not to the
  bar: 0.967 is not the level of the clean libraries. What the remaining 657 are was not examined (foreign reads under
  the cut in conserved exons is a guess). Not retuned.
- **Post hoc (job 4599633, `rest/`; the user's ask of 2026-12-10).** The 657 remaining false `PASS` sites sit in 125
  genes, 408 of them in genes with 10 or more. Their reads are no longer orangutan: reads with the changed base differ
  from the chimpanzee assemblies by 0.95 per 100 bp, from the Bornean orangutan by 1.46, from human by 1.35 (reads
  with the reference base at the same sites: 0.65-0.90 on chimpanzee). They fit no genome tried: a few genes where a
  second sequence of about 1 % difference is read, which is what `dense` flags elsewhere. Not examined further.
- The other chimpanzee library `PTR_mm.bam` (no assemblies of that individual, so no truth): `dense` holds 176 of
  6,966 block sites = 0.025, no warning: clean by this sign. `PTR_8720-2` is unaligned reads, not run.
- On the clean libraries the switch removes `dense` blocks that were mostly real (the 647 left on the orangutan are
  0.925 true) and raises `PASS` precision a little: reads of second copies go too.
