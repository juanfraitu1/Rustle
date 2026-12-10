# Row 2241: new seeding default, primaries with mapping quality >= 20 and every exact tie (2026-12-09)

User, 2026-12-09: "using the primaries with high mapq, then alongside we can take the completely tied multimappers
that should contain low confidence primaries since my understanding is that for that group, all of them are real".
Asked directly with row 2143's result in front of them (cut 40 lost young copies on planted families; primaries
under 20 are right 0.88 of the time), the user chose: **make it the default now, cut 20**.

## The rule (`--seed-ties strict`, the default from this date)
An alignment goes into the main assembly when
- it is a primary (or supplementary) with mapping quality >= 20 (`RUSTLE_SEED_MIN_MAPQ`), or
- its read ties exactly on `ms` between two or more places and this alignment has that best `ms` (primary and
  secondaries alike: every tied place).
Nothing else: no near-tie band, and a primary under 20 without an exact tie is left out.
Tool: `bench/o2_families/seedrule_bam.py --mode strict --mapq 19` (row 2143's tool). The default before
(`--seed-ties all`, row 2204 arm W): every primary + secondaries passing the own-evidence gate on `ms` + exact ties.

## This row is a record of the effect, not a gate (the decision is made)
Same snapshot of driver and binary as row 2204, so only the pool differs. Arm S (new) against arm W (before):
- real reads, gorilla OR6737, gorilla KB3781, WTC11 r1: transcripts, exact intron chains against RefSeq, precision;
- planted families (seeds 1951-1953, sets E and S of row 1942): copies found, silent copies with a transcript,
  isoform recall and precision.

## What I expect
Real reads: exact chains within 0.2 % of W, precision equal or slightly higher. Planted: fewer false copies than W
and isoform precision up (W 0.658), copies found and isoform recall slightly down (reads with mapping quality 1-19
carry some young copies; the near-tie band supported thin copies).

## Limits
One threshold. The family stages' `good` pool is not touched.

## Amendment 1 (2026-12-09, before any result was read): ties within 3 ms
User, while the first arm ran: "based on ms and take the alignments within 3 units of the ms, since in a previous
analysis they are still contested multimappers, but past 3 there seems to be more probability of minimap2 having
selected the right primary or have allowed us to get a PSV".
The default rule becomes: primaries with mapping quality >= 20 + every alignment of a read whose second place is
within 3 of its best `ms`, when the alignment itself is within 3 of that best (`RUSTLE_SEED_TIE_GAP`, 3; 0 = exact
ties only). Background: rows 2204 / 2211, a lead of 1-5 ms is about one differing site and both places still fit the
individual in 0.89-0.99; seeding ties within 3 ungated changed nothing against the default of that date.
Arm **S3** (gap 3) is run beside arm **S** (exact ties) on the same samples; S3 is the default, S the description.

## Outcome (run 2026-12-09, jobs 4579098-4579101 and 4579140-4579143)
Final GTF against RefSeq; W = the default before, S = quality >= 20 + exact ties, S3 = quality >= 20 + ties within
3 ms (the new default).

| sample | rule | transcripts | exact intron chains | precision |
|---|---|---|---|---|
| gorilla OR6737 | W / S / S3 | 58,176 / 57,773 / 57,806 | 24,367 / 24,283 / 24,291 | 0.4188 / 0.4203 / 0.4202 |
| gorilla KB3781 | W / S / S3 | 53,346 / 53,122 / 53,141 | 23,425 / 23,381 / 23,385 | 0.4391 / 0.4401 / 0.4401 |
| WTC11 r1 | W / S / S3 | 41,960 / 41,811 / 41,823 | 25,074 / 25,043 / 25,047 | 0.5976 / 0.5990 / 0.5989 |

Real reads: S3 keeps 0.997 / 0.998 / 0.999 of W's exact chains (-76 / -40 / -27) and gains 0.001 precision. As
expected. S3 over S: +8 / +4 / +4 chains at the same precision.

Planted families (six sets, summed; mean for the rates):

| rule | copies found of 609 | false copies | copy precision | isoform recall | isoform precision |
|---|---|---|---|---|---|
| W | 587 | 88 | 0.847 | 0.816 | 0.658 |
| S | 580 | 85 | 0.849 | 0.774 | 0.584 |
| S3 | 580 | 87 | 0.846 | 0.776 | 0.584 |

Planted: seven copies fewer, isoform recall -0.040, **isoform precision -0.074** (I expected it to rise: wrong),
false copies about equal. The loss is in isoforms at family copies, the same direction as row 2143 (cut 40: isoform
recall 0.70-0.74), smaller with the cut at 20. Cause not examined; the near-tie band between 4 ms and the gate, which
supported thin copies, and the primaries under 20 are both gone.
The default stands as the user set it; `--seed-ties all` is the rule before.
