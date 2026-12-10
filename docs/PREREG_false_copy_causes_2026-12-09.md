# Row 2242: causes of the false copies and false isoforms on the planted families, and one fix (2026-12-09)

Goal (user, 2026-12-09): trace the false positives of the assembly on the six planted sets (seeds 1951-1953, scenarios E
and S) to their causes, under today's seeding default (mapping quality >= 20 + ties within 3 ms; arm S3 of row 2241) and
the one before (`--seed-ties all`; arm W of row 2204); test one fix for the largest correctable cause. No default changes.

## Part 1: examination (no bars)

Tool: workspace `r2242_false_copies/trace.py`. Per transcript: the scorer's class (`score.py`), what its intron chain is
against the planted models of the copy, and the pool records that carry exactly this chain: true origin of each read (its
name) and kind of alignment. Uses the truth; a diagnosis, not a method.

## Part 2: the fix (written before any run outside seed 1951)

Step 0 (development, seed 1951 only, both scenarios; these two sets are NOT a test):
- Almost every false copy is built from reads that tie exactly with the place of an expressed copy, and the expressed
  copy's transcript with the same chain has no read that prefers it either: for that isoform the places are identical.
- The seeding rule drops primaries with mapping quality < 20 that lead their second place by more than 3 ms. They are
  the only reads that tell such places apart.

Fix: `bench/o2_families/echo_filter.py` (after the assembly; reads the full BAM, not the pool). A transcript is an ECHO
and is left out when (a) no primary that leads its second place by more than 3 ms has an intron of the transcript's gene,
and (b) at least half of the transcript's tied reads are tied reads of one transcript at another place whose gene at
least 2 such primaries prefer. Settings fixed here: gap 3, min 2, share 0.5. One-exon transcripts are never dropped.

Seed 1951 (development): E copies found 128 -> 124, isoform precision 0.681 -> 0.704, transcripts elsewhere 47 -> 20;
S false copies 32 -> 25, copies found 66 -> 65, isoform precision 0.464 -> 0.528.

Bars (the goal's), on the six planted sets pooled against arm S3, and on gorilla OR6737, gorilla KB3781, WTC11 r1
(final GTF of arm S3 of row 2241, scored with `chainscore.py` against RefSeq):
- F1 fewer false copies.
- F2 copies found not lower.
- F3 isoform precision not lower.
- F4 exact intron chains on each real sample >= 0.999 of the default's.

Predictions: F1 holds (87 -> about 70). F2 FAILS (a true copy whose reads never cover a differing base looks like an
echo; about 1-4 copies per set). F3 holds. F4 holds, narrowly (few real multi-exon transcripts have no preferring read).
Seeds 1952 and 1953 are the unseen part and are also reported alone.

Limits: planted loci have tens of reads; sample = reference; the real samples have no per-copy truth, so F4 measures
only the cost.

## Amendment 1 (2026-12-09, written while the echo filter runs, before its results and before any run of the arm below)

The comparison of the two arms transcript by transcript (`delta.py`, six sets) shows the cause of the isoform drop, and it
is not the echo: all 47 planted isoforms that arm W finds and arm S3 lacks have no or under 5 records with their chain in
the S3 pool. Their full-length reads are primaries with mapping quality < 20 that lead the second place by 4 ms or more:
neither clause of the seeding rule keeps them. The reads of the same copy that do not reach the differing base are tied
and stay, so the copy is assembled as a part of its model (141 + 42 of the 306 transcripts only S3 has).

Second fix, arm S0: the same seeding tool with no mapping-quality cut (`RUSTLE_SEED_MIN_MAPQ=0`, an existing switch):
every primary + every alignment within 3 ms of the read's best. Same bars F1-F4 against arm S3; arm S0 + echo filter
is reported beside it.

Predictions: F1 FAILS for S0 alone (false copies unchanged within 3: the silent copies' reads are ties either way);
F2 holds (580 -> about 586); F3 holds (0.584 -> 0.64 or more); F4 holds (more chains than S3 on every real sample).

## Outcome (2026-12-09)

Six planted sets pooled (W = default before, S3 = today's default, S0 = no mapping-quality cut, echo = S3 + echo filter):

| arm | copies found (of 609) | false copies | isoform recall | isoform precision | joined | elsewhere |
|---|---|---|---|---|---|---|
| W | 587 | 88 | 0.820 | 0.677 | 16 | 173 |
| S3 | 580 | 87 | 0.776 | 0.600 | 18 | 266 |
| S0 | 587 | 87 | 0.820 | 0.645 | 18 | 267 |
| S3 + echo | 571 | 79 | 0.752 | 0.623 | 14 | 112 |

(Pooled over transcripts; row 2241 quoted 0.658 / 0.584 and 0.816 from the same GTFs.)
Exact chains of the final GTF against RefSeq, W / S3 / S0 / S3 + echo: OR6737 24,367 / 24,291 / 24,348 / 24,284;
KB3781 23,425 / 23,385 / 23,415 / 23,383; WTC11 r1 25,074 / 25,047 / 25,063 / 25,040. Precision S3 / S0: 0.4202 / 0.4199,
0.4401 / 0.4398, 0.5989 / 0.5980.

### Cause tables (part 1)

False copies, per copy, by the commonest origin and kind of the reads that carry its transcripts:

| cause | W (88) | S3 (87) |
|---|---|---|
| tied reads of an identical copy | 16 | 36 |
| tied reads of a sister copy, <= 5 differing bases | 7 | 16 (+2 within 3 ms) |
| tied reads of a sister copy, 6-20 | 7 | 12 |
| tied reads of a sister copy, > 20 | 12 | 11 |
| near-tie secondaries 4+ ms behind (sister copy) | 38 | 0 |
| primaries with mapping quality 0 | 8 | 10 |

No filter stands in the way: 150 of the 210 false-copy transcripts of S3 carry 10 or more reads, and a tied read counts in
full at every place. On seed 1951 S, 67 of 73 false-copy transcripts tie with a place where no read prefers that chain
either: for that isoform the two places are the same sequence, however many bases the copies differ by elsewhere.
Examples: GOLGA8 CHM13_G0018298 (20 reads, tied at three places), NPIP LOFF_G0001077 (31 reads), CT47A CHM13_G0059324
(identical copies). TRADE-OFF of seeding every tied place, not a defect.

False isoforms at true copies (W 248, S3 353), by what the chain is:

| chain | W | S3 |
|---|---|---|
| contiguous part of a model of the copy | 127 | 250 |
| has an intron no model of the copy has | 106 | 92 |
| the copy's introns in a new combination | 15 | 11 |

Parts under S3 by reads: own reads 109, tied reads of a sister copy 126, of an identical copy 15. Introns of no model:
60 of 92 from tied reads of a sister copy with > 20 differing bases (its splicing carried to this copy; trade-off).

Why S3 lost isoforms and precision (`delta.py`): 47 planted isoforms W finds and S3 lacks; 34 have no record with their
chain in the S3 pool, 13 under five. Their reads are primaries with mapping quality < 20 that lead the second place by
4 ms or more, kept by neither clause of the rule (e.g. GOLGA6L CHM13_T0067743: 46 reads dropped; NPIP CHM13_T0079091: 31;
RBMY CHM13_T1000719: 25). The tied shorter reads stay, so 183 of the 306 transcripts only S3 has are parts of a model.
DEFECT of the rule, correctable.

### Bars

Echo filter (against S3): F1 HOLDS (87 -> 79; on the unseen seeds 1952 / 1953 only 55 -> 54). F2 FAILS (580 -> 571;
unseen 386 -> 382). F3 holds (0.600 -> 0.623). F4 holds (0.9997, 0.9999, 0.9997). As predicted. Not a candidate: it
cannot tell a silent copy from an expressed one whose reads never reach a differing base.

Arm S0 (against S3): F1 FAILS (87 -> 87). F2 holds (580 -> 587). F3 holds (0.600 -> 0.645; every set). F4 holds
(1.0023, 1.0013, 1.0006). As predicted. It restores every isoform S3 lost (recall = W's) and half of the precision; on
real reads it gives back 57 / 30 / 16 chains at 0.0003-0.0009 lower precision. No default changed; the choice between
cut 20 and no cut is the user's.

Unchecked: the residual precision gap S0 v W (0.645 v 0.677); the 92 / 106 chains with a foreign intron beyond their
origin; seeds 1951-1953 were looked at in part 1, the planted bars for S0 are therefore not on fresh seeds.
