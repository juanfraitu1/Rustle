# PREREG r2328: guided mode, the junction gate of StringTie -G (2026-12-10)

User goal (2026-12-10, after row 2327): "improve the guided mode so it is better at finding pre-filled paths from the
annotation if they are supported by reads ... stringtie was great [on the public comparison page, guided view], I would
like to get as good as that or better if possible". Workspace `r2328_guided_near`, prototype `bench/famcmp/guide_near.py`.
Written after step 0 and after the development sets were read, before any arm was scored on a test set.

## How StringTie -G keeps a guide (read from the source, `assembler_src_2026-11-25/stringtie/rlink.cpp`, long-read mode)
1. Gate: every intron of the guide is a junction of at least one read (`GBST_ALL_INTR_COV`, set at line 14683, asked at
   12603). A guide that fails it is never mapped onto the graph.
2. The guide's path enters the list of kept transcripts with abundance 0, whatever its reads (`process_transfrags`, 5983-6070).
3. It is printed when it ends with coverage above 0: from the flow of read fragments contained in its path
   (`long_max_flow`), or from leftover read fragments handed to the kept guide they share the most bases with
   (`best_trf_match`, guides first, up to 50 bases of the read outside the guide, guide exons the read skips are not counted
   against it; 11056-11100).
Rustle's rule G1d asks for one primary read with the whole chain; the opt-in of row 2327 adds chains that one read fits
alone. Neither asks whether the junctions of the guide are seen.

## Step 0 (description, run before this text)
`guide_near.py collect / table` on the cached sets of row 2327 (`r2328_guided_near/step0/`), reads at guide chains today's
guided product lacks, gorilla OR6737 at 25% of the reads (the other 75% confirm):
- Of StringTie -G's 5,201 such chains, 3,082 have a read that fits them as a contiguous run, 959 are a part of what a
  longer read shows, 567 are one event away from a read, 250 match a read up to 10 bases at the junctions.
- Junction wobble is small: 700 guide chains have a read with the whole chain up to 10 bases (confirmed 0.35-0.44). Not an arm.
- 4,927 of the 5,201 (0.95) have every intron seen in a primary read: the gate above is what its additions share.

## Arms (guide chains without a full-chain primary read; base = today's guided product)
`fit` = the `fits` of row 2327 (contiguous run, read ends within 10 bases of the path's neighbouring introns). Junction
counts: primary alignments with exactly that intron.
- **U** (row 2327, `RUSTLE_GUIDE_PARTIAL=1`): >= 1 read fits it and no other path.
- **J**: every intron is in >= 1 primary read AND >= 1 primary read fits it.
- **J+U = the frozen arm**: U or J.
- Described, not judged: **J2+U** (every intron in >= 2 reads), **J0+U** (every intron seen, no fitting read asked for;
  the closest to StringTie -G's gate alone).

## Development sets (read before freezing; they decide nothing more)
Gorilla OR6737 25% (confirmed by held-back reads) and the fly simulation (answer key), tables of row 2327 + `junc/`:
| set | StringTie -G | U | J | J+U | J2+U | J0+U |
|---|---|---|---|---|---|---|
| gorilla: added / confirmed / share | 5,201 / 1,878 / 0.361 | 1,970 / 514 / 0.261 | 5,638 / 2,069 / 0.367 | 6,679 / 2,246 / 0.336 | 4,676 / 1,651 / 0.353 | 11,322 / 3,560 / 0.314 |
| fly: added / correct / share | 281 / 38 / 0.135 | 56 / 34 / 0.607 | 76 / 11 / 0.145 | 121 / 38 / 0.314 | 102 / 37 / 0.363 | 991 / 44 / 0.044 |
The two truths disagree on the tiers: on real reads the junction gate selects better than uniqueness (0.367 v 0.261), on
simulated reads uniqueness does (0.607 v 0.145). The held-back measure favours abundant transcripts (row 2327); the
simulation gives expression to transcripts at random within a gene. J+U takes both tiers. The tolerance of bar P (0.03)
was chosen with these tables in view (J+U on gorilla is 0.025 below StringTie -G).

## Test sets and bars (frozen arm J+U, each set scored once)
- **Mouse simulation** (answer key; row 2327 read it for U and for the step-0 classes, never with the junction gate).
- **Chimpanzee testis PTR_mm, 25% of the reads** and **human testis A119b, 25% of the reads** (seed 2328; base, StringTie -G
  and the tables built by `fresh.sbatch` before this text, no arm scored): confirmed = a full-chain primary read in the
  other 75% (`apetools/PTR_mm/support.tsv`, `r1622/ht.support.tsv` minus the sample's count). Fresh for every guided arm.
Per set, on the guide chains the arm adds, against the guide chains StringTie -G emits beyond base (same guide, same reads):
- **C found:** correct additions (answer key / confirmed) >= StringTie -G's.
- **P precise:** share correct of the additions >= StringTie -G's share - 0.03.
- **D decoys:** decoy guide chains added (decoy guide of row 1622: one acceptor moved 4-10 bp) <= 1% of the decoys.
- Mouse only, **O overall:** precision over all chains (base + additions, answer key) >= StringTie -G's overall precision,
  and correct chains >= StringTie -G's.
PASS = C, P, D on the three sets and O on mouse. Anything else = FAIL: the arm is not ported.

## What a PASS means
A candidate: ported to `utilities guide` as an opt-in switch (`RUSTLE_GUIDE_JUNCTIONS=1`, unit test, product without the
switch byte for byte as today), checked equal to the prototype, then run at full depth on the twelve samples of the public
page with the page's measure as a description (that measure counts every guide transcript as right; it shows whether the
count reaches StringTie -G's, it does not judge the rule). What `--guide` does by default and what the page shows stay the
user's call.

## Predictions (mine, before any test count)
- Mouse: J+U adds 900-1,200 chains, 700-760 correct (C holds over StringTie -G's 684, narrowly), share 0.60-0.75 (P holds),
  0 decoys, O holds (precision about 0.975 v 0.951).
- Chimpanzee and human quarter samples: J+U adds 1.1-1.4 x StringTie -G's number, C holds on both, share 0.01-0.04 below
  StringTie -G's: P holds on one and is at risk on the other. Decoys under 0.3%.
- Full depth, page measure: the count of RefSeq matches reaches StringTie -G's on at most 3 of 12 samples with J+U
  (StringTie -G also keeps guides no read fits); J0+U would reach it on most.

## Not built
Wobble at junctions (small class, and a decoy is a guide with one junction moved); handing reads to the guide they overlap
most without fitting it (step 3 of StringTie -G: 41% of its additions on gorilla, confirmed 0.32); abundance by flow or EM.
Closed arms of rows 1622 / 1934 / 1939 / 2327 are not re-run (tiling, guide-intron chains at one or two reads, A1-A4, E).

## RESULT so far (2026-12-10): the frozen arm J+U FAILS bar P on the first test set (chimpanzee), the registration is a FAIL
`r2328_guided_near/ptr25/score.txt`, chimpanzee testis at 25% of the reads, confirmed by the other 75%. StringTie -G adds
5,102 guide chains without a full-chain read, 1,717 confirmed (0.337). Decoys in the guide 4,259.
| arm | added | confirmed | share | C | P (>= 0.307) | decoys |
|---|---|---|---|---|---|---|
| U | 2,103 | 481 | 0.229 | fails | fails | 1 |
| J | 6,126 | 2,010 | 0.328 | holds | holds | 1 |
| **J+U (frozen)** | 7,299 | 2,198 | 0.301 | holds | **fails by 0.006** | 1 |
| J2+U | 4,626 | 1,513 | 0.327 | fails | holds | 1 |
| J0+U | 11,978 | 3,424 | 0.286 | holds | fails | 1 |
PASS needed every bar on every set, so J+U as registered is a FAIL and is not ported. The mouse simulation and the human
quarter sample were not scored when this was written. Prediction right: "P holds on one and is at risk on the other" (it
failed on the first). The tier U is what costs the share on real reads (0.229), as on the development gorilla (0.261).

## Amendment 1 (2026-12-10, after the chimpanzee table, before the mouse simulation and the human sample were scored)
**Lead (seen on chimpanzee and on the development gorilla, so both are spent for it):** the junction gate alone, arm J,
adds more guide chains than StringTie -G and they are confirmed as often (gorilla 5,638 at 0.367 v 5,201 at 0.361;
chimpanzee 6,126 at 0.328 v 5,102 at 0.337). The unique tier U is confirmed less often on real reads and is the precise
tier only on simulated reads; the two are different switches and need not be judged as one.
**Arm frozen by this amendment: J alone** (`RUSTLE_GUIDE_JUNCTIONS=1`; U stays the separate opt-in of row 2327).
**Test, each once:**
- Human A119b quarter sample (fresh): C, P, D as registered above (correct additions >= StringTie -G's, share >= its
  share - 0.03, decoys <= 1%).
- Mouse simulation: O as registered (base + J: precision over all chains >= StringTie -G's overall precision, and correct
  chains >= StringTie -G's) and D. C and P on the additions are reported and are NOT bars here: on simulated reads J
  alone is not expected to reach StringTie -G's correct additions (fly: 11 v 38), the totals are the comparison that an
  answer key allows. This is weaker than the first registration and is said so.
PASS = C, P, D on human and O, D on mouse. A PASS makes J an opt-in candidate (port, equality with the prototype, the
twelve page samples at full depth as a description). FAIL = not ported, the rows above stand as description.
J+U and the other arms are printed by the same scoring pass and reported as the first registration's outcome.
**Predictions:** human: J adds 1.0-1.3 x StringTie -G's number, share within 0.02 of it, C, P, D hold. Mouse: J adds
600-1,000 chains, 100-250 correct (share 0.15-0.30, below StringTie -G's 0.389; C fails as a description), O holds
(about 34,950 correct at 0.965 v 34,843 at 0.951), 0-2 decoys.

## RESULT of Amendment 1 (2026-12-10): PASS. Arm J is a candidate, ported as opt-in `RUSTLE_GUIDE_JUNCTIONS=1`
Tables `r2328_guided_near/{hsa25,mmu,ptr25,ggo25,dme}/score.txt` (one scoring pass prints every arm).
**Human A119b, 25% of the reads, the other 75% confirm (fresh).** StringTie -G adds 14,740 guide chains without a
full-chain read, 4,061 confirmed (0.276). Decoys in the guide 5,717.
| arm | added | confirmed | share | C (>= 4,061) | P (>= 0.246) | decoys |
|---|---|---|---|---|---|---|
| U | 4,589 | 1,075 | 0.234 | fails | fails | 7 |
| **J (frozen by Amendment 1)** | 18,332 | 4,769 | 0.260 | **holds** | **holds** | 6 (0.10%): **D holds** |
| J+U | 19,888 | 4,911 | 0.247 | holds | holds (by 0.001) | 10 |
| J2+U | 14,890 | 3,926 | 0.264 | fails | holds | 9 |
| J0+U | 29,123 | 6,740 | 0.231 | holds | fails | 13 |
**Mouse simulation (answer key).** Base 35,308 chains, 34,782 correct, precision 0.985. StringTie -G 36,644 chains,
34,843 correct, 0.951; its additions 1,759, 684 correct (0.389). Decoys 3,207.
| arm | added | correct | share | all chains | all correct | precision | decoys |
|---|---|---|---|---|---|---|---|
| U | 700 | 646 | 0.923 | 36,008 | 35,428 | 0.984 | 0 |
| **J** | 535 | 445 | 0.832 | 35,843 | **35,227** | **0.983** | 0 |
| J+U | 810 | 683 | 0.843 | 36,118 | 35,465 | 0.982 | 0 |
| J2+U | 794 | 676 | 0.851 | 36,102 | 35,458 | 0.982 | 0 |
| J0+U | 10,666 | 754 | 0.071 | 45,974 | 35,536 | 0.773 | 3 |
**O holds** for J (35,227 correct >= 34,843; 0.983 >= 0.951), **D holds** (0). Reported, not bars: C on the additions
fails for J (445 v 684), P holds (0.832 v 0.389).
**First registration, for the record (J+U, every bar on every set):** chimpanzee P fails by 0.006; mouse C fails by one
chain (683 v 684), P and O hold; human C, P, D hold. FAIL stands. J0+U (no fitting read asked for) is wrong 13 times in
14 on the simulation: the fitting read is what makes the gate usable.
**Predictions.** Human right (1.24 x StringTie -G's number, share 0.016 below, C, P, D hold). Mouse: O and decoys right;
WRONG on the size and quality of J's additions (predicted 600-1,000 added with 100-250 correct; found 535 with 445
correct). The favourable reading was checked: 425 of J's 535 additions are also U's (reads that fit them alone); the 110
that only J adds are right in 37 cases (0.34). On fly the same split is 11 shared, 65 only J with 4 right.
**What it says.** On real reads, at three samples (gorilla development; chimpanzee and human test) the gate adds 8 to 24%
more guide chains than StringTie -G adds and held-back reads confirm them as often (0.367 v 0.361; 0.328 v 0.337; 0.260
v 0.276). On an answer key Rustle with the gate finds more expressed transcripts than StringTie -G at higher precision.
Limits: the confirmed share is a lower bound and under 0.4 for both tools; on simulated reads the chains that only J
adds are right one time in three (mouse) or less (fly); the tolerance of bar P was set on the development gorilla.

## Port (2026-12-10)
`src/guide.rs: gated` (unit test) + `utilities guide` reads `RUSTLE_GUIDE_JUNCTIONS` (unset or 0 = today's product);
added transcripts carry `guide "junctions"` and the number of reads that fit them. With `RUSTLE_GUIDE_PARTIAL=1` as well a
chain that one read fits alone keeps the tag `guide "partial"`. Driver header and `docs/ENV_SWITCHES.md` name the switch.
Checked (`log/build.*.out`, `log/verify_hsa.*.out`): on fly, mouse, gorilla, chimpanzee and human the switch unset and
`=0` give today's guided product byte for byte; `=1` gives that product plus the `guide "junctions"` lines; their number
equals the prototype's on all five (76, 535, 5,638, 6,126, 18,332; with both switches 121, 810, 6,679, 7,299, 19,888).
`cargo test --release --no-fail-fast` on the repository tree: 40 suites, 1,607 passed, 0 failed (`log/cargo_test.log`).
`~/rustle_target` is NOT rebuilt: the binary with the switch is `r2328_guided_near/target_repo/release/utilities`.

## The twelve samples of the public page at full depth (description; `r2328_guided_near/page12/`, `page12/table.md`)
Assemblies and guides of the page; the switch unset reproduces the page's guided product on 12 of 12. Columns: RefSeq
matches / matches over all chains, the guided view's two axes. That measure counts every guide transcript as right.
| sample | Rustle guided today | StringTie -G | with the gate (J) | gate + partial (J+U) | decoys added (J+U) |
|---|---|---|---|---|---|
| A119b | 47,954 / 0.530 | 65,002 / 0.638 | +24,273 -> 72,227 / 0.629 | +25,946 -> 73,900 / 0.635 | 18 of 5,717 |
| HG002 | 43,812 / 0.576 | 52,319 / 0.722 | +15,827 -> 59,639 / 0.649 | +16,947 -> 60,759 / 0.654 | 15 of 5,717 |
| OR6737 | 30,402 / 0.769 | 36,704 / 0.773 | +8,200 -> 38,602 / 0.808 | +9,346 -> 39,748 / 0.813 | 4 of 3,074 |
| GGO_KB3781_fib | 30,120 / 0.709 | 34,106 / 0.766 | +6,637 -> 36,757 / 0.748 | +7,372 -> 37,492 / 0.752 | 8 of 3,074 |
| PTR | 26,753 / 0.853 | 35,009 / 0.805 | +11,383 -> 38,136 / 0.892 | +12,814 -> 39,567 / 0.895 | 5 of 4,259 |
| PTR_AG18354_lcl | 37,544 / 0.747 | 43,371 / 0.788 | +10,756 -> 48,300 / 0.791 | +11,828 -> 49,372 / 0.795 | 11 of 4,259 |
| PPA | 21,403 / 0.747 | 26,813 / 0.707 | +5,889 -> 27,292 / 0.790 | +6,876 -> 28,279 / 0.796 | 2 of 2,964 |
| PPA_PR00251_fib | 24,365 / 0.616 | 31,038 / 0.609 | +9,677 -> 34,042 / 0.691 | +10,851 -> 35,216 / 0.698 | 6 of 2,964 |
| PPY | 24,148 / 0.597 | 32,707 / 0.609 | +10,650 -> 34,798 / 0.681 | +12,177 -> 36,325 / 0.691 | 1 of 2,921 |
| PPY_AG05252_fib | 27,215 / 0.707 | 32,244 / 0.731 | +8,050 -> 35,265 / 0.758 | +9,052 -> 36,267 / 0.763 | 1 of 2,921 |
| PAB | 19,666 / 0.644 | 27,258 / 0.651 | +9,007 -> 28,673 / 0.725 | +11,165 -> 30,831 / 0.739 | 1 of 3,212 |
| PAB_AG06213_fib | 28,543 / 0.719 | 32,902 / 0.771 | +7,218 -> 35,761 / 0.763 | +8,097 -> 36,640 / 0.767 | 2 of 3,212 |
- RefSeq matches: with the gate Rustle is above StringTie -G on 12 of 12 (today: below on 12 of 12).
- Matches over all chains: at or above StringTie -G on 8 of 12; below on A119b (0.629 v 0.638), HG002 (0.649 v 0.722),
  GGO_KB3781 (0.748 v 0.766), PAB_AG06213 (0.763 v 0.771). There the difference is in the chains outside the guide
  (Rustle keeps more of them), not in the guide transcripts found.
- Decoys: at most 18 per sample (0.31% of the decoys).
- Prediction WRONG: "reaches StringTie -G's count on at most 3 of 12 with J+U" (12 of 12, with J alone). At full depth
  the gate adds 22 to 51% to the RefSeq matches; the quarter samples had suggested about a third.
- The "at risk" measure of row 2327 (additions lost when the hidden RefSeq transcripts are put back) does not apply to
  J: the gate does not look at other paths.
**Standing (before the ruling):** opt-in `RUSTLE_GUIDE_JUNCTIONS=1`. What `--guide` does by default and what the public
page shows are the user's call. Nothing de novo changes.

## User ruling, 2026-12-10 (evening)

Asked with the numbers above, the user chose:

1. **The junction gate is the DEFAULT of `--guide`** (`RUSTLE_GUIDE_JUNCTIONS` unset = 1; `=0` = the product before;
   any other value stops the run). `RUSTLE_GUIDE_PARTIAL` (row 2327) stays opt-in.
2. The public comparison page's guided view is rebuilt with the new default.
3. Commit and push.

Check of the flipped default (`r2328_guided_near/default.sbatch`, job 4599213): whole test suite 1,607 passed, 0 failed
(`tests/utilities_guide.rs` now holds a gated chain, a chain with one unseen intron, and `=0` / `=1`); on fly, gorilla
quarter and chimp quarter the product with the switch unset is the junctions product of the port check byte for byte and
`=0` is the product before byte for byte; `=2` stops with a message. The de novo assembly is unchanged. Commit aff36f2c.

## The partial-read rule stays opt-in (user's final word, 2026-12-10, about 21:35)

The two sessions held different answers for half an hour: 20:40 here "gate only"; 21:15 here "gate + partial on" (asked
because the row 2327 session reported a ruling "partial default on"); 21:25 in the row 2327 session "gate only". Asked
once more here with all three named and the numbers of both arms (human quarter sample: gate 18,332 added / 0.260
confirmed, gate + partial 19,888 / 0.247, StringTie -G 14,740 / 0.276), the user chose **gate only**:
`RUSTLE_GUIDE_JUNCTIONS` is the default, `RUSTLE_GUIDE_PARTIAL` stays opt-in. The code of commit aff36f2c stands. The
public page's guided view (round 9) is built from the gate-only products (`page12/STEM/j.gtf`).

Page republished 22:03 (`artifact_merge_2026-12-09/score9.sbatch`, `build9.sbatch`; round 8 kept as `page.v8`, `score.v8`,
`runs/STEM/pri/x.guided.v8.gtf`): given the same partial annotation, Rustle finds the most RefSeq transcripts on all 12
samples and is the most precise on 8 (StringTie -G on 4: A119b, HG002, GGO_KB3781, PAB_AG06213). Views 1 and 3 render
as before (96 renderings compared). That measure counts every guide transcript as right; the test of this row is the
held-back reads and the simulations above.
