# Row 2276: SIRV isoforms still missing at the defaults of 2026-12-09, traced to reads (2026-12-10)

User goal 2026-12-09: rules that bring back lost SIRV isoforms, work backwards from the reads to how the unformed
ones would form, one read as the minimum. Since row 2248 (trace on mouse ES, 12 missing) four defaults changed
(fraction rescue 0.2, read-end rescue with the priming filter, one read at score >= 0.25, seeding window 10 ms).
This row repeats the trace of row 2248 (`r2248_sirv_backwards/trace.py`, unchanged) at those defaults on all five
mouse libraries that carry SIRV (ES, cortex, heart, adrenal, testis), so that the residue is known per cause.

Step 0, descriptive. No rule is adopted by this row; a rule found here gets its own row and an unseen test.

Predictions (written before the run):
- P1 each library still misses 14 to 25 of the 69 spliced SIRV isoforms.
- P2 at least half of the missing ones in each library have fewer than 5 primary reads with exactly their chain
  (too few reads for any rule that is safe on real genes).
- P3 of those with 5 or more own reads, most are sub-chain or retained-intron drops whose reads do not end together
  (below the 0.8 / 0.9 of the read-end rules); at most 3 per library are "never a candidate".
- P4 no isoform with 5 or more own reads is missing in all five libraries for a cause other than the four of row 2248
  (junction gate, junction ratio, model start, sub-chain / retained intron).

Side check (no bar): on PPA_PR00251 the default-seeding arm of the comparison page keeps 608 one-read models, the
primary-only arm 862. Where do the 254 go: no longer one-read (a tie added a read), score under 0.25, or not formed.

## Addendum before the side check ran: one-read score under the 10 ms window (2026-12-10)

Found on PPA_PR00251 (comparison page round 4): 269 one-read chains pass the 0.25 cut in the primary-only arm and not
in the default-seeding arm (96 of them in RefSeq); 268 are the same chains with a lower score. The score
(`bench/famcmp/oneread_tier.py apply`) standardises each feature over the sample's one-read chains, and the 10 ms
window adds about 7,000 one-read chains, so the same chain's score moves (median -0.05 among scores >= 0.2).

Candidate V1 (fixed now): mean, sd and deciles are taken over the one-read chains that have at least one primary read
with exactly that chain (feature `full` >= 1); every one-read chain is still scored. V0 = today's score.
Development: PPA_PR00251, PAB_AG06213 (the two samples where the page showed the loss). Test: the other ten samples of
the page, default-seeding arm, one-read chains with score >= 0.25 that pass rule S3b:
- S1 V1 keeps more RefSeq chains than V0 on at least 8 of 10.
- S2 share in RefSeq of the kept chains not lower than V0's by more than 0.03 on each sample.
Prediction: S1 and S2 hold; V1 comes back to within 10% of the primary-only arm's count. If `full` is 0 for few of the
added chains the candidate does nothing and this is reported as such. A default change is the user's call.

## Addendum before the test ran: retained-intron read-end rule at 8 reads (2026-12-10)

From the trace (below): SIRV611 (cortex 8, adrenal 11, heart 19 own reads), SIRV610 (testis 14), SIRV102 (testis 17)
and SIRV204 (ES 18) are dropped as retained introns with fewer than the 20 reads rule B of row 2255 asks for.
Candidate B8 (fixed now, the 8 is read off SIRV611 in cortex): rule B with >= 8 exact primary reads instead of >= 20,
tightness 0.9 unchanged. Tool unchanged; the test patches the constant in a copy (`r2276_sirv_residual/end8.py`).
The five mouse libraries are development for the SIRV side. Real-gene side on the five mouse libraries and four
primate samples never looked at for this (OR6737, PTR_mm, PPY_mm, PAB_AG06213_fib_mm; primary-only arm of the page):
- U1 final-GTF precision not lower by more than 0.001 on each of the nine.
- U2 no wrong SIRV chain added in any library.
- U3 at least one SIRV isoform gained in at least three libraries.
Prediction: U1 and U2 hold (rule B kept 13 chains on ES at 20 reads; I expect under 100 more per sample); U3 holds.

## Addendum before the test ran: two widenings of rule A (2026-12-10)

From the trace: SIRV506 (11 to 330 own reads, missing in all five libraries) is dropped as a sub-chain; its last exon
runs through two introns of the container and ends 83 bp inside a third. Rule A only looks at the container intron
next to the chain's last shared junction, so it never sees that end. SIRV303 (23 to 716 reads, four libraries) and
SIRV405 (testis, 50 reads) are in the base GTF and removed by the layered rules, which the read-end step never reads.
Candidates (fixed now; `r2276_sirv_residual/end_x.py`, a copy of the tool with two switches):
- A2: the end may lie >= 20 bp inside ANY intron of the container on that side, not only the nearest.
- A3: rule A (as today) is also applied to chains of the base GTF that the final GTF lacks and no polish rule names.
Same nine samples and bars as the 8-read test, per candidate: U1 precision loss <= 0.001 on each, U2 no wrong SIRV,
U3 the named isoform (A2: SIRV506, A3: SIRV303) gained in at least three libraries.
Prediction: A2 holds U2 and U3, U1 is at risk on the fibroblast sample; A3 fails U1 on at least one sample.

## Outcome (2026-12-10)

### Trace at the defaults of 2026-12-09 (jobs 4592631; `r2276_sirv_residual/trace.*.txt`)

Spliced SIRV isoforms still missing: ES 6, cortex 13, testis 16, heart 12, adrenal 9. Correct / emitted SIRV chains:
ES 54 / 55, cortex 47 / 47, testis 44 / 44, heart 48 / 48, adrenal 51 / 52.

- P1 (14 to 25 missing per library) FAILS: only testis is in the range, the others miss fewer.
- P2 (at least half under 5 own reads) FAILS on ES (1 of 6), heart (5 of 12), adrenal (4 of 9); holds on cortex, testis.
- P3 FAILS: "never a candidate" with 5 or more reads is 2 to 3 per library as predicted, but the rest is not mostly
  ragged sub-chain / retained-intron drops (see the named cases).
- P4 holds: missing in all five are SIRV107 (junction gate, 9 to 53 reads), SIRV503 (0 to 1 read), SIRV506 (sub-chain).

Recurring isoforms with reads, traced to what the reads show:

| isoform | own reads | where it is lost | what would form it |
|---|---|---|---|
| SIRV506 | 11 to 330, all five | sub-chain rule; last exon runs through two container introns and ends 83 bp inside a third | rule A looking at any container intron (A2 below) |
| SIRV611 / 610 / 102 / 204 | 8 to 19 | retained-intron rule, under the 20 reads of rule B | rule B at 8 reads (B8 below) |
| SIRV604 | 28 to 39, three libraries | its junction 10818-11035 is 3 bp from a sibling's (11032) and merged into it; forms in the floor-1 assembly with 15 to 22 reads | no safe rule: see below |
| SIRV303 | 23 to 716, four libraries | in the base GTF, removed by the layered rules | not gained by A3 |
| SIRV405 | 50, testis | same | A3 |
| SIRV511 | 16 to 392, four libraries | junction ratio (row 2248) | closed (ratio 30 failed) |
| SIRV107 | 9 to 53, all five | non-canonical junctions, junction gate | closed (row 2248) |

Shifted junction (step 0, `shift.py`, heart and adrenal): floor-1 chains with >= 10 reads that differ from a kept chain
by one junction moved 3 bp: 18 / 13 real chains, 0 / 2 in the annotation, and 2 wrong SIRV chains on adrenal. No rule.
Every floor-1 chain with >= 2 reads the final GTF lacks: 1,548 / 2,038 chains, 0.10 in the annotation. No rule.

### B8, A2, A3 (jobs 4592724, 4592727; nine samples)

Final-GTF precision change / chains added; SIRV isoforms gained:

| sample | B8 | A2 | A3 |
|---|---|---|---|
| mouse ES | -0.0002 / 23; SIRV204 | 0.0000 / 14; SIRV506 | 0.0000 / 11; none |
| mouse cortex | 0.0000 / 6; SIRV611 | 0.0000 / 5; SIRV506 | 0.0000 / 9; none |
| mouse testis | 0.0000 / 3; SIRV610, SIRV102 | 0 chains; none | 0.0000 / 8; SIRV405 |
| mouse heart | -0.0001 / 2; SIRV611 | -0.0001 / 2; SIRV506 | -0.0001 / 7; none |
| mouse adrenal | -0.0001 / 7; SIRV611 | -0.0001 / 7; SIRV506 | +0.0001 / 2; none |
| OR6737 | -0.0001 / 18 | 0.0000 / 6 | -0.0001 / 10 |
| PTR_mm | -0.0001 / 5 | 0.0000 / 1 | -0.0001 / 10 |
| PPY_mm | 0.0000 / 16 | 0.0000 / 3 | -0.0001 / 41 |
| PAB_AG06213_fib_mm | -0.0001 / 14 | 0.0000 / 5 | -0.0001 / 13 |

- B8: U1, U2, U3 ALL HOLD (six SIRV gains over five libraries, none wrong, loss <= 0.0002).
- A2: U1, U2, U3 ALL HOLD (SIRV506 in four libraries, none wrong, loss <= 0.0001). Prediction of a risk on the fibroblast
  sample was wrong: 5 chains.
- A3: U3 FAILS (SIRV303 gained nowhere; SIRV405 in testis only). Not a candidate.
Real-gene side: the added chains are almost never annotated (0 to 3 per sample), so the rules gain SIRV isoforms, not
annotated real transcripts. B8 and A2 are candidates for the read-end default; the tool is unchanged until the user rules.

### One-read score under the 10 ms window (job 4592638)

Ten test samples, V0 -> V1 kept one-read chains / in RefSeq: S1 holds (more RefSeq chains on 8 of 10; A119b loses,
HG002 equal). S2 FAILS on four (HG002 1.00 -> 0.50 of 8, PPY_AG05252 -0.034, PTR_AG18354 -0.075, PTR_mm -0.043). V1 keeps
far more chains than the primary-only arm (PAB_mm 992 v 684), so it is a looser cut and not a restoration; prediction
wrong. Not adopted. The cause stands: the score is standardised within the sample, so the 0.25 cut moves with the pool.

DEFAULT 2026-12-10 (user): B8 and A2 are both part of the read-end rescue (`tools/end_rescue.py`: rule B at >= 8 reads, rule A on any container intron). Seeding window stays 10 ms (user).

Driver check of the new default (job 4593605): mouse heart 13,072 / 21,639 (0.6041; before 21,637, 0.6042), SIRV 50 / 50 (before 48 / 48); mouse ES 17,493 / 45,615 (0.3835; before 0.3837), SIRV 56 / 57 (before 54 / 55, the wrong chain is the old one). Driver tests 31 + 10 + 41 pass.

Note on SIRV303 (1964-2005, 4569-4779, 6058-7822): its end 7822 lies inside exon 6058-7988 of the containing isoform
SIRV301, so nothing but the tightness of its read ends sets it apart from a 3' truncation. Tight ends alone on
sub-chains were tried in the development of row 2255 (>= 20 reads, >= 0.9 tight: 0 of 49 annotated on chimpanzee,
12 of 81 on WTC11 r3) and not taken. SIRV303 stays unformed for that reason; SIRV503 has 0 to 1 read in every library.

12-sample page rerun with the new read-end default (round 5): 1 to 166 more chains per sample, 0 to 5 of them RefSeq matches, precision change 0.0000 to -0.0005 (largest on HG002: 166 chains, 4 matches; the nine-sample test had shown at most -0.0002).

## Addendum before the look: 3 bp shifted junction with a read-share floor (2026-12-10, step 0)

SIRV604 has 15 to 22 reads in the floor-1 assembly beside a sibling that differs by a 3 bp acceptor shift. Step 0 above
counted such chains without asking how strong they are against the sibling. Look (five mouse libraries, `shift.py`
rows listed by reads of the shifted chain / reads of the kept sibling): if a share floor (shifted >= 0.1, 0.2, 0.5 of
the sibling) leaves SIRV604 and no wrong SIRV chain, and fewer than 10 real chains per library, it becomes a candidate
with its own test; otherwise the shifted-junction lever is closed. Prediction: closed (the wrong SIRV chains on adrenal
are strong against their sibling too).

Outcome of the look (`shift2.*.txt`): the six wrong SIRV chains all sit at 0.013 to 0.035 of their sibling's reads,
so a share floor of 0.1 removes them (prediction wrong) and keeps SIRV604 on heart (15 / 66) and cortex (9 / 60).
Real chains with >= 5 reads at share >= 0.1: ES 45 (4 annotated), adrenal 12 (3), cortex 10 (1), heart 7 (1),
testis 3 (0). The bar of fewer than 10 real chains per library fails on ES, adrenal and cortex, so by the criterion
written above the lever is closed. Stated plainly: it would cost about 0.0003 precision for one SIRV isoform in two
libraries; reopening it is the user's call.

USER 2026-12-10: the shifted-junction lever (SIRV604) is CLOSED. Keep going on SIRV303.

## Addendum before the look: an end inside an exon of the longer isoform (SIRV303; step 0, 2026-12-10)

Class: a chain dropped as a sub-chain (polish rule `ism`) or by the layered rules (in the base GTF, not in the final
one), complete at its 5' side against the strongest kept chain that contains it, whose 3' end lies inside an EXON of
that chain (not in an intron: those are rule A). Features per chain (`feat303.py`): exact primary reads, share of them
ending within 10 bp of the commonest 3' end, reads relative to the container's, >= 12 A in the 20 genome nt after the
end, distance from the end to the container's exon end. Development: mouse ES, cortex, heart, adrenal (the four
libraries that miss SIRV303) with their real genes. Question: is there a cell (reads, tightness, share, not A-rich)
that holds SIRV303 in all four, no wrong SIRV chain, and real chains at >= 0.3 annotated? If yes it becomes a
candidate with a test on unseen primates; if no, closed.
Prediction: no such cell; tight non-A-rich ends inside exons on real genes are mostly unannotated (under 0.2).

Outcome of the look (`f303.*.tsv`, job 4594813): SIRV303 in the four libraries: 23 to 716 reads, 0.84 to 1.00 of them
ending together, 0.38 to 0.83 of the container's reads, 6 A in the next 20 nt, end 166 bp before the container's exon
end. The six wrong SIRV chains of the class: at most 0.043 of the container's reads. Real chains of the class: 879,
0.08 annotated; not A-rich 407, 0.11; in the cell below 8 (ES 3, adrenal 3, cortex 1, heart 1), 3 annotated (0.38).
Prediction (no such cell) wrong.

## Addendum before the test ran: rule C, an end inside an exon of the longer isoform (2026-12-10)

Rule C (fixed now, read off SIRV303 and the four development libraries): a chain dropped as a sub-chain or by the
layered rules, complete at its 5' side against the strongest kept chain that contains it, is kept when its 3' end lies
>= 50 bp before the end of that chain's exon, it has >= 5 exact primary reads, >= 0.8 of them end within 10 bp of the
commonest 3' end, its reads are >= 0.3 of the container's, and fewer than 12 of the next 20 genome nt are A.
Test on samples not looked at for it: mouse testis (SIRV), OR6737, PTR_mm, PPY_mm, PAB_AG06213_fib_mm (primary-only
arm of the page, round 5). Counted from the feature table (the rule is not built yet):
- C1 chains kept x (1 - share annotated) costs <= 0.001 final-GTF precision on each sample.
- C2 no wrong SIRV chain on testis.
- C3 at most 30 chains per sample (a rule for a rare class should stay rare).
Prediction: C1 and C2 hold; C3 holds on the testis samples and is at risk on the fibroblast sample.

Outcome (job 4594830, `c303.*.tsv`): chains in the cell / annotated: mouse testis 10 / 1, OR6737 12 / 1, PTR_mm 9 / 0,
PPY_mm 35 / 1, PAB_AG06213 28 / 1; no SIRV chain in the cell on testis.
- C1 holds (largest cost PPY_mm: 35 chains on 84,631, under 0.0002 precision).
- C2 holds.
- C3 FAILS on PPY_mm (35, bar 30). Prediction: wrong sample (expected the fibroblast one, 28).
The annotated share of the development libraries (3 of 8) does not carry: 4 of 94 on the test samples. Rule C would
gain SIRV303 in four libraries at 9 to 35 unannotated chains per sample, the same shape as B8 and A2. By its bars it
is not adoptable (C3); whether that bar matters is the user's call. Not built.

USER 2026-12-10: rule C is NOT adopted; SIRV303 stays unformed.

## Addendum before the test ran: one-read score without within-sample quantities (2026-12-10)

After the window went back to 3 ms (user 2026-12-10) the default-seeding arm of the page still keeps fewer one-read
models than the primary-only arm on 11 of 12 samples (PPA_PR00251 735 v 862), because mean, sd and deciles of the
one-read score come from the sample's own one-read chains. Candidate F (fixed now, `r2276_sirv_residual/frozen.py`):
the weights of model r1899 unchanged; mean, sd, deciles (and those of the shortest intron) taken once from the pooled
one-read chains of six samples' primary-only arm (A119b, OR6737, PTR_mm, PPA_mm, PPY_mm, PAB_mm; at most 20,000 chains
each) and stored, so a chain's score depends on its own features only. No refit.
Test on the other six page samples (HG002, GGO_KB3781, PTR_AG18354, PPA_PR00251, PPY_AG05252, PAB_AG06213), one-read
chains that pass rule S3b with score >= 0.25, round-6 runs (3 ms):
- F1 default-seeding arm keeps >= 0.95 of the primary-only arm's count on each sample (today 0.80 to 0.93).
- F2 primary-only arm: RefSeq chains kept >= 0.9 of today's score's, on each sample.
- F3 primary-only arm: share in RefSeq not lower than today's by more than 0.03, on each sample.
Prediction: F1 holds; F2 or F3 fails on at least two samples (the weights were fitted on within-sample standardised
features, and HG002's Kinnex reads sit on another scale).

Outcome (job 4595423, `r2276_sirv_residual/frz/`; kept / in RefSeq (share), primary-only arm, today -> F):

| test sample | today | F | default seeding / primary only, today -> F |
|---|---|---|---|
| HG002 | 6 / 4 (0.667) | 319 / 109 (0.342) | 0.67 -> 1.00 |
| GGO_KB3781 | 163 / 68 (0.417) | 192 / 75 (0.391) | 0.94 -> 1.00 |
| PTR_AG18354 | 181 / 92 (0.508) | 270 / 132 (0.489) | 0.87 -> 1.00 |
| PPA_PR00251 | 851 / 364 (0.428) | 772 / 313 (0.405) | 0.86 -> 1.00 |
| PPY_AG05252 | 139 / 76 (0.547) | 451 / 209 (0.463) | 0.82 -> 1.00 |
| PAB_AG06213 | 212 / 95 (0.448) | 266 / 111 (0.417) | 0.88 -> 1.00 |

- F1 HOLDS on all six (and on the six development samples, 0.99 to 1.01): the score no longer moves with the pool.
- F2 FAILS on PPA_PR00251 (313 of 364 = 0.86); holds on five, with more RefSeq chains on five.
- F3 FAILS on HG002 (six chains today), PPY_AG05252 (-0.084), PAB_AG06213 (-0.031).
Prediction right. Not adoptable by its bars. What it shows beside the bars: the stored statistics make the score
pool-independent, and the 0.25 cut then keeps a different number per sample (HG002 319 against 6) at 0.34 to 0.49 in
RefSeq, which is at or above the final GTF's precision on five of the six. Not tested on mouse or SIRV (statistics
pooled from primate samples only), where the 0.15 cut failed before. A candidate only with a refit and a mouse test;
the user's call.
