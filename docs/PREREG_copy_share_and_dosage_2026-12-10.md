# PREREG rows 2314 / 2315: does expression move between the copies of a family, and does a family's total follow its copy number?

Written 2026-12-10 before any run. User, 2026-12-10: "lets test the shift in copy share, and register the way you
suggest testing" (after the question whether families found without an annotation can carry a family-level analysis).
The bars below are my proposal; the user may move them, and then the outcome is read again against theirs.

## Current state
2026-12-10: row 2315 RUN, NOT JUDGED at its gate. Row 2314 RUN, NOT SHOWN (S1 fails on one split, S2 / S3 not judged:
38 families). Rows 2319 / 2320: see the end of this document.

## Result
**Row 2315 (job 4595499, 471 s, `r2315_family_dosage/result.txt`).** 77 families, 2,000 control genes. G0: Spearman of
the control genes between species 0.486-0.934 (HSA-PTR 0.869, HSA-PPA 0.844, PTR-PPA 0.934, PPY-PAB 0.883; gorilla
against the others 0.486-0.732; African apes against orangutans 0.663-0.820). Median correlation to the others reaches
0.80 for chimpanzee alone, so five species are dropped: **NOT JUDGED**, T1 and T2 were not computed. My prediction
(the four African apes kept) was wrong: gorilla OR6737 is the library farthest from all others.
Say: on these six libraries the expression of single-copy genes already differs too much between species for a
family total to be compared; the question is untested, not answered. A gate by pairs (human, chimpanzee, bonobo hold
0.84-0.93 among themselves) would be a new row.

**Row 2314, S1 (job 4595497, 57 s).** 79 families tested in each split. Calls: r1 + r2 v r3 6 = 0.076 (**fails**, bar
0.02), r1 + r3 v r2 0, r2 + r3 v r1 0 (hold). All 6 calls are in the 19 families with a one-exon locus; the 60
families of spliced loci only give 0 calls in every split. By the empirical FDR 0 calls in every split. As predicted.
So S1 FAILS as registered, and with it "a shift is shown" cannot hold whatever S2 and S3 give; they are still read.

**Row 2314, S2 / S3 (job 4595498, 133 s).** 38 families tested on the four ENCODE libraries, under the floor of 100:
**NOT JUDGED.** Read: swapped labels 0 calls, tissue 3 calls = 0.079, donor 0 calls; no tested family holds a
one-exon locus on these gene models. My prediction said not judged was as likely as judged.
Row 2314 as a whole: **NOT SHOWN** (S1 fails on one split; S2, S3 not judged).

## Why two rows
Row 2254 (2026-12-09) asked the first question with a chi-square between two single libraries and could not answer it:
replicate libraries of one cell line gave up to 0.120 calls, so no difference between samples could be read. It ended
with "do not re-offer without replicate variance". Row 2314 is that test with replicate variance. Row 2315 is the
question that needs no per-copy count at all: a read tied between two copies is still a read of the family.

## Row 2314: copy share between groups of libraries, with replicates
**Counts.** As row 2254: `placed_w` of `tools/eq_classes.py --window 10` (reads that fit one locus alone within 10 ms),
every library on ONE set of gene models. Family = loci in one wide group in any library.
**Test.** satuRn 1.18.0 (`bench/dtu/saturn_run.R` and the filter of `bench/dtu/usage_test.py prep`, both of rows
2307-2310, copied into the row folder before the run): a locus is treated as a transcript of its family. Tested = loci
with >= 5 reads in >= 2 libraries, in families that keep >= 2 such loci and >= 10 reads in every library.
**Call** = a family with a locus at `regular_FDR` <= 0.05 and a share difference >= 0.20 between the group means (the
shift of row 2254). The regular FDR is the registered one because a few hundred tests are too few for satuRn's
empirical null; the empirical count is printed beside it.

Data and bars:
- **S1, replicates of one cell line.** WTC11 r1, r2, r3, whole genome, the tables of row 2254
  (`r2254_copy_usage/wtc{1,2,3}.eq.loci.tsv`, not rebuilt). Three splits of two against one. Calls / tested families
  <= 0.02 in each split (the bar row 2254 failed).
- **S2, swapped labels.** The four ENCODE libraries of rows 2307-2310 (two donors x lung / right atrium), gene models =
  `x.families.gtf` of that goal's pooled run. Contrast N = {a1, b2} v {a2, b1}. Calls / tested families <= 0.02.
- **S3, tissue.** Contrast T = {a1, b1} v {a2, b2}. Calls / tested families >= 0.05. Fewer than 100 tested families
  = S2 and S3 not judged.
- "A shift of copy share between tissues is shown" = S1, S2 and S3 all hold.
- Read, no bar: contrast D (donor); every count split into families with a one-exon locus and families of spliced
  loci only (row 2254's after-the-fact cause: a spliced gene beside an intronless copy).
- Not run: gorilla testis v fibroblast (one library each: no variance, the failure of row 2254).

**Prediction.** S1 fails on the split that sets r3 apart (0.03-0.08; r3's lower share at intronless copies) and holds
on the other two. S2 holds. S3 holds if judged (0.05-0.15), but the two shallow libraries (0.8 M reads) may leave fewer
than 100 families: not judged is as likely as judged.

**Limits known now.** N is a weak null (each swapped group mixes tissue and donor, so its variance is largest where the
tissue effect is). S1 has one residual degree of freedom. `placed_w` leaves out exactly the reads of the most recent
copies. A call is a call, not a confirmed difference.

## Row 2315: family total against copy number across six apes
**Samples.** The six testis libraries of row 2087 (HSA A119b, PTR, PPA, GGO OR6737, PPY, PAB), one per species, the
BAMs on each species' own genome. Orangutan tissue is unconfirmed (see the gate).
**Families and copies.** The copy tables of the default form (`blocks_units.py famrows`, corrected tables):
`r2157_makova_counts/fix_*/rows.tsv` (31 X / Y families) and `r2155_like_copy/fix_*/rows.tsv` (49 families); a family
in both is taken from row 2157. Copies of a species = rows of kind `member` (candidate rows are listed, not counted,
the user's default). The copy count comes from the genome and uses no RNA.
**Reads of a family** = distinct read names with a primary alignment on any member row. Per-copy counts are printed
and carry no bar (at a tie the primary is a draw).
**Controls** = protein-coding genes named once in each of the six RefSeq annotations (not `LOC*`), 2,000 by the order
of the md5 of the name, counted the same way. Counts are scaled by the median ratio over the controls.

Bars (`bench/pan_graph/family_dosage.py score`):
- **G0, gate.** Spearman correlation of the scaled control counts for every pair of species. A species whose median
  correlation to the others is < 0.80 is dropped. Fewer than four species left = not judged.
- Tested families: >= 4 kept species with a member copy, >= 20 reads in >= 4 of them, and copy number differing
  between those species by >= 1.5 x. Fewer than 15 = not judged.
- **T1, slope.** Log2 scaled total on log2 copies, both centred per family, pooled over the tested families; 95 %
  interval by 2,000 resamples of families (seed 2315). Upper end < 0.5 = "the total is conserved"; lower end > 0.5 =
  "the total scales with copies"; otherwise undetermined.
- **T2, spread.** Median over the tested families of the SD of log2 scaled total across species <= 1.5 x the same for
  each family's 20 controls nearest in mean expression.
- "A family's total is conserved while its copy number changes" = T1 reads conserved AND T2 holds.
- Read, no bar: T1 and T2 on the X / Y families and on the others apart; families with constant copy number.

**Prediction.** G0 keeps the four African apes and may drop one or both orangutans. T1 undetermined (slope 0.2-0.6,
wide interval). T2 fails (ratio 2-3): testis-specific families differ between species far more than single-copy
genes. So I expect the statement NOT to hold as registered.

**Limits known now.** One individual per species: a difference between species cannot be told from a difference
between individuals or tissue preparations, and no bar here can make it so. The member rule of the copy tables is
still open (rows 2153, 2155). Primaries only; reads whose primary lies outside the member rows are not counted. The
families were chosen for other rows (expansions, X / Y ampliconic), not drawn at random: "on these 77 families",
never genome-wide.

## Rules
- No default changed, nothing wired into the driver, nothing copied to the advisor share, nothing published. Commit
  only when the user asks.
- Scripts are copied into the row folders (md5 in the job log) before the first data run.
- Any change made after a result has been read is a new row.
- Cost estimate: row 2314 about 0.5 node-hour (four `eq_classes` passes), row 2315 about 0.5 (six BAMs, region
  fetches). Row 2314's ENCODE part waits for the pooled run of rows 2307-2310 (another session's job 4595489).

## Rows 2319 / 2320, registered 2026-12-10 after rows 2314 (S1) and 2315 were read
User, 2026-12-10, on the two follow-ups offered: "yes please register and implement both". Bars mine. What had been
seen when this was written: S1 of row 2314 (WTC11) and the control-gene correlations of row 2315. NOT seen: any ENCODE
copy-share result (job 4595498 had not started) and any family count of row 2315 (it stopped at the gate).

### Row 2319: copy share with replicates, one-exon loci left out
Everything as row 2314 except the table: loci with one exon in the gene models are removed before the filter
(`copy_share.py table --drop-one-exon GTF`), so a family is tested on its spliced loci alone.
- **Check on seen data, no bar:** WTC11, three splits. Row 2314 already gave 0 calls in the 60 families of spliced loci
  only; this is the same data with the spliced loci of the other 19 families added. More than 0.02 in a split = the
  row stops there and is read as failed.
- **P2, swapped labels (ENCODE N):** calls / tested families <= 0.02.
- **P3, tissue (ENCODE T):** calls / tested families >= 0.05.
- Fewer than 50 tested families on ENCODE = not judged (row 2314 said 100; lowered here before any ENCODE count was
  seen, because WTC11 at three deeper libraries gives 79).
- "A shift of copy share between tissues is shown for spliced copies" = the check, P2 and P3 hold.
- **Prediction:** the check holds (0 calls); P2 holds; P3 holds if judged; not judged is as likely as judged.
- Limit added: WTC11 is no longer a test here, so the only null with a bar is the swapped-label one, which is weak
  (row 2314's limits). A real-replicate null on unseen libraries does not exist in the workspace.

### Row 2320: family total against copy number, human / chimpanzee / bonobo
The counts of row 2315 (`r2315_family_dosage/{HSA,PTR,PPA}.counts.tsv`, not recounted), `score --min-species 3` on
these three. Gate, T1, T2, floors and readings as row 2315, with "four" read as "three": a family needs a member copy
and >= 20 reads in all three, and copy number differing by >= 1.5 x among them; fewer than 15 families = not judged.
- The gate is known to pass (0.844, 0.869, 0.934 were seen); it is no test here.
- **Prediction:** T1 undetermined; T2 fails (ratio above 1.5).
- Limits added: three species are two lineages (chimpanzee and bonobo are sisters), so the slope rests mostly on
  human against Pan; an SD over three values is coarse; the species were chosen after seeing the gate of row 2315.

### Result, row 2320 (2026-12-10, `r2320_family_dosage_trio/result.txt`, script md5 0bf410de1bc5, seconds)
35 families have copies and >= 20 reads in all three species; 18 vary in copy number, 17 do not.
- **T1** slope 0.414 [0.066, 0.985] over 18 families: **undetermined** (neither below 0.5 nor above it).
- **T2** median SD across species 0.688 for the families against 0.454 for their matched controls, ratio 1.52:
  **FAILS** (bar 1.5), narrowly.
- So "a family's total is conserved while its copy number changes" does NOT hold as registered. Both as predicted.
- Read, no bar: the 17 families with constant copy number have a median SD of 0.428 against 0.435 for their controls.
  After the fact: the interval of the slope does not include 0. Largest spreads: DAZ 1.614, VCX 1.487, ACTR3 1.184;
  smallest: RBMY 0.043 (10-29 copies), TSPY 0.213 (27-47 copies).
- Say: on 18 families in human, chimpanzee and bonobo testis, one individual each, a family's total rises with its
  copy number less than in proportion as a point estimate, and neither "conserved" nor "proportional" is shown;
  families whose copy number does not change vary between species as single-copy genes do. Not: dosage conservation
  genome-wide, and not a statement on RBMY / TSPY alone (two families picked after the fact).

### Result, row 2319 (2026-12-10, jobs 4595584 and 4595585, `r2319_copy_share_spliced/`, scripts md5 b1fe3dc5378e)
- **Check on seen WTC11: holds.** 63 families tested, 0 calls in each of the three splits.
- **P2, P3: NOT JUDGED.** 38 families tested on ENCODE (floor 50), the same 38 as row 2314, none of which held a
  one-exon locus. Read: swapped labels 0, tissue 3 = 0.079, donor 0.
- Row as a whole: **NOT JUDGED.** As predicted (check holds; not judged was named as likely).
- Say: with replicate variance and spliced copies only, replicates of one cell line give no copy-share call (0 of 63,
  three splits, seen data), and two tissues of two donors give 3 of 38 against 0 under swapped labels; too few
  families for a rate. Not: "copy share shifts between tissues". What the question needs is deeper libraries with
  replicates (the two shallow ENCODE libraries, 0.8 M reads, set the family count), not another test.
