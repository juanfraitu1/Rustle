# PREREG row 2075: a contradiction that needs reads voting against (2026-12-02)

Registered before any result of this rule. Follows row 2074 (`docs/PREREG_psv_labels_2026-12-02.md`), where `supported`
held (0.991 on planted) and `contradicted` failed (a third of real places called contradicted). User: "sounds good, please
proceed". Script `bench/o2_truth/psv_labels.py` with `PSV_RULE=2` (self-test passes), workspace `~/ws/r2075_psv_contradiction`.

## The rule (frozen here; thresholds not tuned on any data)
Votes as row 2074. Per pair of tied loci, count the READS that vote for each side (at any position).
- `contradicted` (new): for some covered partner, >= 5 reads vote for the partner (MINAGAINST = 5) and NO read votes for
  this locus. One stray vote for the locus is enough to leave it `weak` (an error or a thin real copy: not decidable).
- `supported`, `identical`, `weak`: as row 2074.
The idea came from row 2074's result on its data, so that data is development only here.

## Data (unseen by this label)
- Planted: the 8 sets of row 1994 (seeds 2002 / 2003; 3 and 60 reads per copy; scenarios E, S; `union` runs = today's
  locus rule), truth by unit as row 2074. Pooled, and the 3-read and 60-read sets apart (reported).
- Real: gorilla KB3781 (`r1994_locus_union/kb_union`, today's defaults), truth = row 1785's judged reads
  (`r1785_truth_repair/kb/reads.tsv`, decidable), locus truth as row 2074.
- Development, reported and NOT judged: row 2074's 12 planted sets and HG002 under the new rule.

## Bars (target loci = no read placed there alone; >= 20 in a denominator, else "too few")
- C1: `contradicted` are silent >= 0.80
- C2: expressed target loci called `contradicted` <= 0.05
- C3 (reach): of silent target loci, `contradicted` >= 0.25
- C4 (replication of row 2074's P1 on unseen data): `supported` are expressed >= 0.90
Planted pooled and KB3781 each read on their own.

## Prediction
Planted: C1 holds, C2 holds, C4 holds; C3 FAILS on the pooled sets (at 3 reads per copy fewer than 5 reads cross a
position), and would hold on the 60-read sets alone. KB3781: C4 too few or holds, C1 fails narrowly (the gorilla's own
alleles), C2 holds, C3 fails.

## Reading
C1, C2 and C4 hold on both -> the two-sided label (supported / contradicted) is offered as an opt-in column of `o2`
(default = the user's call), with C3 stated as its reach. C1 or C2 fails on either -> the label stays one-sided
(`supported` only); the contradiction line is closed.

## Current state (2026-12-02, job 4537149, 4 min; no separate panel: row 2074's full run of the same code took 3 min)
S0 holds on the 8 planted sets and on KB3781 (938 of 938 loci).

| bar | planted, 8 unseen sets pooled | KB3781 |
|---|---|---|
| C1 contradicted are silent >= 0.80 | 38 of 80 = 0.475 FAILS | 0 of 0, too few |
| C2 expressed called contradicted <= 0.05 | 42 of 359 = 0.117 FAILS | 0 of 1, too few |
| C3 silent reached >= 0.25 | 38 of 116 = 0.328 holds | 0 of 13, too few |
| C4 supported are expressed >= 0.90 | 130 of 138 = 0.942 HOLDS | 1 of 5, too few |

Reading (registered): C1 and C2 fail -> the label stays one-sided (`supported` only); the contradiction line is closed.
KB3781 has only 14 target loci with truth: the real-data side of this row says nothing.
Prediction: wrong on planted for C1, C2 (expected to hold) and C3 (expected to fail).

Reported split (pre-specified as reported, not judged):
| | 3 reads per copy | 60 reads per copy |
|---|---|---|
| contradicted are silent | 14 of 54 = 0.259 | 24 of 26 = 0.923 |
| expressed called contradicted | 40 of 181 = 0.221 | 2 of 178 = 0.011 |
| supported are expressed | 54 of 54 | 76 of 84 = 0.905 |
The contradiction is right at depth and wrong at thin copies; no depth condition was registered, so this is an observation.

Development (row 2074's data under this rule, not judged): planted contradicted silent 33 of 161, expressed called
contradicted 128 of 599; HG002 contradicted 9 of 9 silent and 0 of 40 expressed (too few for C1).
Files: `~/ws/r2075_psv_contradiction/result.planted.txt`, `result.planted.bydepth.txt`, `result.kb.txt`, `dev.*.txt`.
