# PREREG r2327: guided mode, read support on the guide's own paths (2026-12-10)

User goal (2026-12-10): "use the info we just learned and improve Rustle's guided mode ... fitting a graph to all of the
annotated models and keep those with read support, especially primaries, as well as ms tied and ms ~ 3 of the best".
Written before any code of the arms ran and before any count of them existed. Workspace `r2327_guided_graph`.

## What was learned today (check of the public comparison page, `artifact_merge_2026-12-09/guided_check/`)
- Today's guided mode (rule G1d, row 1622, on `final.gtf` since row 1934) emits a guide transcript only when ONE PRIMARY read
  carries its whole intron chain. StringTie -G emits 1.2 to 1.9 times as many guide transcripts (HG002 47,577 v 36,061).
- A de novo chain that is a contiguous run of a guide chain is dropped as a fragment, and the guide chain it runs along is
  not emitted unless it has its own full-chain read: those reads leave the guided product altogether.
- Sub-chains of a guide transcript are never reported outside the guide (4 to 7% of hidden RefSeq transcripts).
- Row 1622 Amendment 6 (stopped): requiring reads to tile every adjacent intron pair reaches 8% of StringTie -G's extra
  guide chains. That rule is not re-run here; the arms below ask for less than a tiled path and say what they ask for.

## The measure cannot be the annotation the guide came from
On real reads a guide transcript counts as correct by construction, so "emit more of the guide" always scores better
against RefSeq. Two measures that are not circular:
1. **Simulated reads with an answer key** (row 1779, IsoSeqSim through the LRGASP pipeline; reads carry ragged ends):
   fly (13,397 expressed of 41,610 annotated transcripts) and mouse (47,461 of 142,518). Guide = the FULL annotation with
   5/16 of its transcripts hidden (`guide_proto.py split`, `GUIDE_HIDE=tx`), so two thirds of the guide is not expressed and
   some expressed transcripts are outside the guide. Truth = the expressed transcripts (`truth.gtf`), exact multi-exon
   intron chains. Correct = emitted chain in the truth; precision = correct / emitted. Fly = development, mouse = test.
2. **Real reads held back** (gorilla OR6737): the guided mode runs on a 25% sample of the reads (`samtools view -s`, whole
   reads). A guide chain added without a full-chain primary read in the sample is CONFIRMED when the other 75% of the
   reads hold a full-chain primary alignment of it (full-sample count of `r1622/t.support.tsv` minus the sample's). Long
   transcripts are rarely read end to end, so confirmation is a lower bound; StringTie -G on the same sample is the
   reference for what that bound looks like.
Decoys (row 1622: every 20th guide transcript with one acceptor moved 4-10 bp) are scored in a separate pass with the
decoy guide, because decoys in the graph change which reads are unique.

## The guide graph and the arms
Graph: per contig, the guide's multi-exon transcripts as paths over their introns. A spliced alignment FITS a path when its
intron chain is a contiguous run of the path and neither read end runs into the path's neighbouring intron (function
`fits` of `guide_proto.py tile`). Its compatible set = all paths it fits. Base = today's guided product.
- **A1 pool:** full-chain support also from secondary alignments whose ms equals the read's primary ms (tie) or lies
  within 3 of it. Split reported: added by ties, added by within 3.
- **A2 unique(K), K = 1, 2, 3:** a guide path without a full-chain read is added when >= K primary alignments fit it and
  no other path of the graph.
- **A3 unique + cover(K):** A2(K), and every intron of the path lies in at least one primary alignment that fits it.
- **A4 parsimony(K):** after A2(K), primary alignments that fit no kept path are explained greedily: the path fitting the
  most of them is added while that number is >= K (ties: the path with fewer introns, then the lower id).
- **A5:** the frozen arm with the read pool of A1 in place of primaries (run only if A1 passes G2).
- **E fragment kept by its read ends:** a de novo chain that rule G1d drops as fragment or retained-intron version of a
  guide chain stays when the de novo assembly kept it by its read-end rule (`rescued "ends_ism"` / `"ends_ret"`).
  Judged on chains outside the guide only (bar E1).
Not built: abundance by EM over compatible reads, a tiled path (closed), any change to the floors outside the guide.

## Bars
Development (fly), per arm against base:
- G1 gain: correct chains >= base + 3%.
- G2 precision: precision of the ADDED chains >= the precision of StringTie -G's guide chains that have no full-chain
  primary read (same guide, same reads), and overall precision >= base - 0.010.
- G3 decoys emitted <= 1% of the decoys.
- E1 (arm E alone): chains it keeps are correct at >= base precision outside the guide, and >= 1 is correct.
Frozen arm = the arm passing G1-G3 with the most correct chains (tie: the simpler, in the order A2, A3, A4; smaller K
first). No arm passes = FAIL, nothing is ported.
Test, frozen arm, once: mouse simulation G1-G3 as above; gorilla held-back reads R1 confirmed share of the added chains
>= StringTie -G's confirmed share for its guide chains without a full-chain read in the sample, R2 added >= 3% of base's
guide chains. PASS = G1-G3 on mouse and R1-R2 on gorilla.

## What a PASS means
A candidate rule for the guided mode, ported to `src/guide.rs` behind a switch with unit tests, and reported with the
page's measure on the twelve samples as a description (that measure is circular for guide chains and decides nothing).
Whether it becomes what `--guide` does is the user's call. The guided mode stays opt-in; nothing de novo changes.

## Predictions (mine, before any count)
- A1 adds under 1% and FAILS G2: a tie between copies supports the copy that is not expressed as well as the one that is.
- A2(1) passes G1 on fly (+5 to +15% correct) with added-chain precision 0.80-0.90, above StringTie -G's.
- A3 adds less than half of A2 and is more precise; A4 adds the most and fails G2.
- Frozen arm: A2(1) or A2(2). Mouse passes; gorilla R1 holds, R2 holds narrowly.
- E keeps a few hundred chains at precision above base outside the guide (E1 holds).

## Seen data
Both simulations and OR6737 were scored in earlier rows (1779, 1622, 1934), never with these arms. No fresh sample.

## Amendment 1 (2026-12-10, with the prototype, before any job finished)
- **End tolerance 10 bp.** A read end may run up to 10 bases into the path's neighbouring intron and still fit (the window
  of the junction snap). Without it a read whose last few bases were aligned into the intron instead of being spliced fits
  only the isoform with the longer exon and would count as unique support for it; the tolerance makes "unique" stricter.
- **The read's best ms** is taken as the highest ms among its primary and its secondaries that fit a guide path; a primary's
  ms is stored only when its mapping quality is below 20 (a primary with a rival within 3 ms cannot have a high one).
  Secondaries whose read has no such primary are not counted; their number is printed by `collect`.
- **Jobs:** `r2327_guided_graph/job.sbatch` (sets `dme`, `mmu`, `ggo25`), base = `assemble --seed-pool primary --guide` with
  the driver snapshot and settings of the public page (`artifact_refresh_2026-12-09`). The score runs in the job for `dme`
  only; the two test sets are scored once, after the arm is frozen.

## RESULT (2026-12-10): FAIL. No arm passes on the development set, nothing is frozen, nothing is ported
Tables: `r2327_guided_graph/dme/score.txt` (registered), `mmu/score.posthoc.txt` and `ggo25/score.posthoc.txt` (scored
after the fail, as a description: no arm was frozen, so they decide nothing).

**Fly (development, registered).** Base = today's guided product: 8,341 chains, 8,062 in the answer key, precision 0.967.
| arm | added | added correct | added precision | gain in correct chains | overall precision | decoys |
|---|---|---|---|---|---|---|
| A1 pool (ties 7, within 3 ms 0) | 7 | 5 | 0.714 | +0.1% | 0.966 | 0 |
| A2 unique(1) | 83 | 36 | 0.434 | +0.4% | 0.961 | 0 |
| A2 unique(2) | 40 | 9 | 0.225 | +0.1% | 0.963 | 0 |
| A3 unique + cover(1-3) | 0 | 0 | | 0 | 0.967 | 0 |
| A4 parsimony(1) | 107 | 45 | 0.421 | +0.6% | 0.960 | 3 of 811 |
| A2 unique(1) + pool reads (A5) | 89 | 40 | 0.449 | +0.5% | 0.961 | 0 |
| E fragment kept by its read ends | 3 | 3 | 1.000 | +0.0% | 0.967 | |
G1 (+3%) fails for every arm; G2 and G3 hold for all of them (StringTie -G's guide chains without a full-chain read: 282,
38 correct, 0.135). **The bar G1 could not be reached on fly and I set it without knowing that:** of the 11,824 guide
chains without a full-chain primary read only 163 are expressed (1.4%), so the ceiling was +2.0%. On mouse the ceiling is
+4.3% (1,481 of 50,229, 2.9%). The registered ruling stands; the bar is named as the weak point, not moved.

**Mouse simulation (post hoc).** Base 35,308 chains, 34,782 correct, precision 0.985. A1 pool 21 added (13 correct).
A2 unique(1) 771 added, 672 correct (0.872), +1.9%, overall precision -0.0024, 0 decoys; unique(2) 326 / 268 (0.822);
A3 4 / 4; A4 parsimony(1) 817 / 695, 6 decoys; E 153 kept, 129 correct (0.843, below base outside the guide 0.945: E1
fails). StringTie -G's guide chains without a full-chain read: 1,759, 684 correct (0.389).

**Gorilla OR6737, 25% of the reads, the other 75% confirm (post hoc).** Base 17,027 guide chains. Of the 48,827 guide
chains without a full-chain read in the sample 7,866 get one in the held-back reads (0.161).
| | added | of base guide chains | confirmed share |
|---|---|---|---|
| StringTie -G, guide chains without a full-chain read | 5,203 | | 0.361 |
| A1 pool | 41 | +0.2% | 0.317 |
| A2 unique(1) | 2,545 | +14.9% | 0.277 |
| A2 unique(2) | 1,281 | +7.5% | 0.292 |
| A3 unique + cover(1) | 321 | +1.9% | 0.399 |
| A4 parsimony(1) | 3,711 | +21.8% | 0.263 (67 of 3,074 decoys, 2.2%: G3 fails) |
R1 would fail for A2 and A4 (below StringTie -G), R2 for A1 and A3. Arm E is not measured here: the confirming table lists
guide chains only. Post hoc grid (`grid.py`, unique reads x share of introns inside fitting reads x path length): the
confirmed share stays between 0.23 and 0.42 in every cell, any guide chain with one fitting read is at 0.246; on mouse
the added precision rises from 0.872 to 0.958 only where the rule adds 0.7% or less. No lead worth a second registration.

**What this says about the guided mode (the question behind the goal).**
1. On a truth that is not the annotation, today's rule is not too strict. Rustle guided and StringTie -G find the same
   number of expressed transcripts (fly 8,062 v 8,045; mouse 34,782 v 34,843) and Rustle is more precise (0.967 v 0.937;
   0.985 v 0.951). The guide transcripts StringTie -G emits beyond the full-chain rule are expressed in 0.135 (fly) and
   0.389 (mouse) of cases. The lead of StringTie -G in the guided view of the public page comes from counting every
   guide transcript as correct.
2. The read pool of the user's idea is not where the guide chains are: ties and alignments within 3 ms add 7, 21 and 41
   chains. A guide chain lacks a full-chain read because its reads are partial, not because they sit at a tied copy.
3. Partial reads that fit one path only do add guide chains on real reads (+15% on gorilla at a quarter of the depth),
   precisely on mouse (0.872), poorly on fly (0.434), and on gorilla they are confirmed less often than StringTie -G's
   (0.277 v 0.361). The held-back measure favours abundant transcripts and is a lower bound, so this is not a verdict
   on the rule; it is no evidence for it either.
Limits: simulated reads reach transcript ends more often than real ones (the ceiling on real reads at full depth is not
known); one real sample, one subsample seed; the mouse and gorilla tables were read after the fail.

**Predictions.** Right: A1 adds under 1%; A3 adds less than half of A2 and is more precise; A4 adds the most. Wrong: A1
and A4 failing G2 (both hold it; A4 fails on decoys on gorilla); A2(1) at +5 to +15% on fly (+0.4%, precision 0.434, not
0.80-0.90); a frozen arm; mouse and gorilla passing; E keeping a few hundred chains above base precision.

**Closed, not to be re-offered:** full-chain support from tied / near-tied secondaries for guide chains (A1); unique
partial-read support, with or without intron cover (A2, A3); parsimony over partial reads (A4); fragments kept by the
read-end rule in guided output (E). Open only on the user's word: A2 unique(1) as an opt-in "permissive" guided output.

## Amendment 2 (2026-12-10, after the RESULT above, before any count of the new arm): the assembly's own chains join the graph
**Lead (post hoc, from the error pattern, not yet counted).** A read fits a guide path that is not expressed, and no other
guide path, only when its true source is outside the guide: a truncated read of an annotated transcript always fits that
transcript as well. The de novo assembly has usually built that source. So the wrong additions of arm A2 should be reads of
assembled transcripts outside the guide.
**Arm A6 unique(K) on guide + assembly, K = 1, 2.** Paths of the graph = guide paths plus every chain of the de novo
assembly (`final.gtf`) that is not a guide chain and that the guide does not explain (not a contiguous run or ordered
subset of a guide chain; assembled fragments of a guide path stay out, their reads are the support looked for). A guide
path without a full-chain primary read is added when >= K primary alignments fit it and no other path. `collect` takes
the assembly as a fifth argument; in a table built that way the rows named A2 are arm A6.
**Development, fly:** go on only if A6(1) or A6(2) has added precision >= 0.60 and keeps >= 24 of A2(1)'s 36 correct
additions; the K with more correct additions is frozen (tie: K = 1). Otherwise FAIL, stop.
**Test, mouse simulation (A2 on it is already seen: 771 added, 672 correct, 0.872; ceiling 1,481), once:**
T1 added precision >= 0.92; T2 >= 522 correct additions (+1.5%); T3 decoys <= 1%; T4 overall precision >= base - 0.002.
**Gorilla, 25% of the reads:** T5 decoys <= 1%; T6 added >= 3% of base's guide chains. The confirmed share is reported and
is not a bar (it favours abundant transcripts, see RESULT). PASS = T1-T6.
A PASS is a candidate, ported to `utilities guide` as an opt-in switch; what `--guide` does by default stays the user's call.
**Predictions:** fly added precision about 0.65 with 30 of 36 kept; mouse 0.93 with about 620 correct; gorilla additions
fall from +14.9% to about +10%, confirmed share rises a little (0.30).

## RESULT of Amendment 2 (2026-12-10): PASS, T1-T6 hold. Arm A6 unique(1) is a candidate, ported as opt-in `RUSTLE_GUIDE_PARTIAL=1`
Tables `r2327_guided_graph/{dme,mmu,ggo25}/score.a6.txt` (rows named A2 there are arm A6).
**Development, fly:** A6(1) 56 added, 34 correct, precision 0.607 (bar 0.60: held by one chain); 34 of A2(1)'s 36 correct
additions kept (bar 24); wrong additions 47 -> 22. A6(2): 23 added, 9 correct. K = 1 frozen.
**Test, mouse simulation, once:**
| bar | value | |
|---|---|---|
| T1 added precision >= 0.92 | 0.923 (700 added, 646 correct; A2 was 771 / 672, 0.872) | holds, narrowly |
| T2 >= 522 correct additions | 646 (+1.9% of base's 34,782; 44% of the 1,481 expressed guide chains base lacks) | holds |
| T3 decoys <= 1% | 0 of 3,207 | holds |
| T4 overall precision >= base - 0.002 | 0.985 -> 0.984 (-0.0012) | holds |
**Gorilla OR6737, 25% of the reads:** T5 decoys 0 of 3,074 (holds); T6 1,970 added = +11.6% of base's guide chains
(holds; A2 was 2,545). Confirmed by the held-back reads: 0.261 (A2 0.277, StringTie -G's 0.361; not a bar).
**What it is and is not.** The assembly's own chains in the graph remove about half of the wrong additions (fly 47 -> 22,
mouse 99 -> 54) at a small loss of right ones (36 -> 34, 672 -> 646): the lead of the error pattern holds. The gain on
an answer key is small (+0.4% fly, +1.9% mouse correct chains) because few guide transcripts without a full-chain read
are expressed there; on real reads it adds about one guide transcript in nine at a quarter of the depth, and the only
real-read check (held-back reads) does not rate these additions above StringTie -G's. Two bars held by a hair (fly 0.607
v 0.60, mouse 0.923 v 0.92). Mouse and gorilla had been read for arm A2 before this arm was registered. Reads from tied
and near-tied secondaries (the A5 variant of this arm) add 22 chains on mouse and 47 on gorilla at lower precision
(0.914): the port counts primary reads only.
**Predictions.** Right: fly precision about 0.65 (0.607) with 30 kept (34); mouse 0.93 (0.923) and about 620 correct
(646); gorilla about +10% (+11.6%). Wrong: the confirmed share on gorilla fell (0.261), it did not rise.
**Port.** `src/guide.rs: fits` + `END_TOL`, `utilities guide` reads `RUSTLE_GUIDE_PARTIAL` (unset or 0 = today's product);
added transcripts carry `guide "partial"` and the number of reads that fit them alone. Not a default: the user's call.
Not done: a full-depth real sample, a second real individual, the twelve page samples.
**Port checked (2026-12-10, `r2327_guided_graph/verify.sbatch`, binary built in its own target directory):** on fly, mouse
and gorilla the switch unset and `=0` give today's guided product byte for byte; `=1` gives that product plus the
`guide "partial"` transcripts and nothing else changed; their number and the number in the answer key equal the
prototype's (56 / 34, 700 / 646, 1,970). `cargo test --release`: all pass (1,228 in the library, 0 failed) with the
aligners on PATH. `~/rustle_target` was not rebuilt: the shared binaries do not carry the switch until the next build.

## Amendment 3 (2026-12-10, before any of its counts): the switch at full depth on the twelve page samples
Why: the real-read evidence above is one sample at a quarter of its depth, judged by a measure that favours abundant
transcripts. Registered before the runs; `r2327_guided_graph/page12.sbatch`, new binary, assemblies and guides of the
public page (`artifact_refresh_2026-12-09/runs/STEM/pri/x.final.gtf`, RefSeq with 5/16 hidden).
Per sample: (1) switch unset = the page's `x.guided.gtf` (else the difference is reported and the base is the new unset
run); (2) transcripts added by the switch; (3) decoy guide: decoys added; (4) **at risk** = additions that are no longer
added when the guide is the whole of RefSeq, i.e. whose reads also fit a RefSeq transcript that was hidden. It measures how
much of the additions comes from an incomplete annotation, with the hidden 31% of RefSeq standing in for what a real
annotation lacks. Calibrated on the mouse simulation, where right and wrong are known.
**Bars:** P1 decoys added <= 1% of the decoys on every sample; P2 on the mouse simulation the at-risk additions are wrong
more often than the others (else the at-risk share says nothing and is reported as such). The rest is description for
the user's decision on the default: additions per sample, at-risk share, and the page's all-RefSeq precision and count
with the switch (circular for guide transcripts, decides nothing).
**Predictions:** additions +4 to +10% of the guide transcripts found at full depth; at-risk share 10-20%; decoys 0-3 per
sample; mouse: at-risk additions wrong in over half of cases, the others in under 5%.

## RESULT of Amendment 3 (2026-12-10): P1 and P2 hold
Rows `r2327_guided_graph/page12/STEM/row.txt`. On all twelve samples the switch unset gives the page's `x.guided.gtf` byte
for byte and the switch on gives that plus the `guide "partial"` lines.
| sample | RefSeq matches, guided today | added by the switch | at risk (share) | decoys added (of) | all-RefSeq precision today -> switch |
|---|---|---|---|---|---|
| A119b | 47,954 | 6,334 (+13.2%) | 1,337 (0.211) | 10 (5,717) | 0.530 -> 0.561 |
| HG002 | 43,812 | 4,041 (+9.2%) | 939 (0.232) | 4 (5,717) | 0.576 -> 0.598 |
| OR6737 | 30,402 | 2,724 (+9.0%) | 552 (0.203) | 1 (3,074) | 0.769 -> 0.784 |
| GGO_KB3781_fib | 30,120 | 1,887 (+6.3%) | 380 (0.201) | 3 (3,074) | 0.709 -> 0.721 |
| PAB | 19,666 | 4,574 (+23.3%) | 1,009 (0.221) | 1 (3,212) | 0.644 -> 0.691 |
| PAB_AG06213_fib | 28,543 | 2,275 (+8.0%) | 467 (0.205) | 0 (3,212) | 0.719 -> 0.735 |
| PPA | 21,403 | 2,102 (+9.8%) | 464 (0.221) | 1 (2,964) | 0.747 -> 0.764 |
| PPA_PR00251_fib | 24,365 | 3,743 (+15.4%) | 726 (0.194) | 4 (2,964) | 0.616 -> 0.649 |
| PPY | 24,148 | 4,103 (+17.0%) | 868 (0.212) | 0 (2,921) | 0.597 -> 0.634 |
| PPY_AG05252_fib | 27,215 | 2,897 (+10.6%) | 564 (0.195) | 0 (2,921) | 0.707 -> 0.728 |
| PTR | 26,753 | 3,423 (+12.8%) | 910 (0.266) | 3 (4,259) | 0.853 -> 0.867 |
| PTR_AG18354_lcl | 37,544 | 2,955 (+7.9%) | 613 (0.207) | 5 (4,259) | 0.747 -> 0.761 |
- **P1 holds:** decoys added 0 to 10 per sample, at most 0.17% of the decoys.
- **P2 holds:** mouse simulation, 700 additions: the 71 at risk are right in 21 cases (0.30); the 629 others in 625 (0.994).
  The wrong additions are those whose reads also fit an annotated transcript missing from the guide.
- On real reads at full depth the switch adds 6 to 23% to the guide transcripts found; 0.19 to 0.27 of the additions are
  at risk with 31% of RefSeq hidden, the rest keep their support when the hidden transcripts are put back. If the mouse
  rates carry over (an assumption, not measured), about 0.85 of the additions are right with this hidden guide and more
  with a whole annotation; isoforms no annotation holds are a risk this check does not see.
- The all-RefSeq column is the page's measure; it counts each added guide transcript as right and decides nothing.
**Predictions.** Right: mouse at-risk wrong in over half (0.70), others under 5% (0.6%). Wrong: additions +4 to +10%
(+6 to +23%), at-risk share 10-20% (0.19-0.27), decoys 0-3 per sample (0-10).
**Standing:** opt-in `RUSTLE_GUIDE_PARTIAL=1`; default of `--guide` unchanged, the user's call. Public page unchanged.
