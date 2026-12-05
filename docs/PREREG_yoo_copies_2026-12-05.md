# Pre-registration: copy tables against Yoo's per-copy gene sheets (row 2156, 2026-12-05)

Goal of 2026-12-04, criterion 3: "the table matches a published per-copy truth where one exists". Yoo's table VIII.38
(six genes) became design data on 2026-12-05. The same supplement workbook holds two more per-copy sheets that no
copy-table rule has seen: sheet 35 (5,743 rows: species, contig, start, end, gene, amino acid length; 1,809 gene
names; human and six apes) and sheet 40 (2,346 rows, "Lineage-specific genes"). On disk as
`yoo_2025_supp/table_35.tsv`, `table_40.tsv`.

**Caveat on what the sheets are.** The workbook's caption for sheet 35 reads "Novel ape transcripts relative to
human", which does not fit its content (it has human rows of known genes). I treat both sheets as "places where
Yoo's pipeline puts a copy of the named gene" and nothing more. They may list only a subset of copies (for example
only copies with an open frame), so rows of ours without a Yoo row are weak evidence against us.

## Method (`bench/pan_graph/yoo_copies.py`)
- Tables: the 49 built under `@clean@units@own@host@mutual` in `r2155_like_copy` (42 `tab_*`, 7 `again_*`), unchanged.
- A Yoo gene belongs to a family when at least half of its human rows match a counted human row of the family. Human
  is used for this only; genes without a human row are out of scope.
- Scored on the five apes (siamang has no table). Match: same contig, overlap of at least half of the shorter interval.
- Contig names from the NCBI assembly reports (GenBank to RefSeq).

## Claims
- **T1:** at least 0.90 of Yoo's ape rows of the assigned genes are matched by a counted row.
- **T2:** at most 0.20 of our counted rows, in the genomes where Yoo lists the gene, have no Yoo row.

Predicted: T1 holds if the sheets list gene copies as the annotation does; T2 fails, because I expect the sheets to
list a subset. How many families get a Yoo gene is unknown before the run; fewer than ten would make the test thin.

## Result (2026-12-05, `r2156_yoo_copies/result.txt`)
Both claims fail, and the test is thin: the sheets are not a per-copy truth for families.
- 21 of 49 families get a Yoo gene (37 genes), but only 8 families have any ape row: 38 ape rows in all, 27 of them SMG1P.
- **T1 fails:** 31 of 38 Yoo ape rows matched by a counted row (0.816). All 38 are matched by a row of some kind
  (the seven others lie on candidate, fragment or piece rows).
- **T2 fails:** 57 of 89 counted rows have no Yoo row (0.640). As predicted: the sheets list a subset (PRSS: one ape
  row against eight counted rows).
- The assignment by human rows also pulls in genes of other families that lie inside our rows (USP17L in FAM66,
  NPIPB5 in SMG1P, FAM86B in FAM85): a sign that those rows are long, not that the genes are members.
Run note: the first run stopped on two sheet rows with blank coordinates; the scorer now skips them (changed before
any result was seen).
Reading: no second published per-copy truth is on disk. Criterion 3 of the goal rests on table VIII.38 alone
(97 of 104, extras 22 of 135 under the form of row 2155), which is design data since 2026-12-05.

## Looks at the open points of row 2155 (same day, not registered)
- **H3C, FAM197Y (reach zero):** not a failure of the table. FAM197Y's 45 members are all human (a Y array); H3C has
  three human members and one gorilla. Reach is measured from other genomes' members, and there are none (or one).
  Without these two, reach of row 2155 is 902 of 942 (0.958).
- **UGT1A:** one locus per genome whose genes share exons (alternative first exons). `@clean` sets the nested gene
  models aside and one row of 70 to 140 kb per genome remains: six rows, correct for a single complex locus.
- **CGB (1.59 x):** 69 counted rows of 0.9 to 3.9 kb, median 1.4 kb; the genes are CGB, LHB and 68 unnamed LOC models.
  The graph (7.8 kb) is 5.8 x the median copy.
  Cause, from aligning the 69 rows to each other (asm20; "inside" = half of the row covered by the other row): the
  rows share a core of about 1.3 kb but are annotated spans of unequal extent. 48 rows are the core alone; 17 gorilla
  rows are 3.2 kb (core plus 1.9 kb on one side) and lie inside each other only; human CGB7 (3.5 kb) and one orangutan
  row over two gene models (4.9 kb) extend elsewhere and lie inside at most 4 other rows. The graph is the union of
  these different flanks, so it exceeds 1.5 x the longest row although every core folds. This is a property of `@own`
  (rows = annotated spans), not of the member rule. No fix tried.

## Correction (2026-12-05, `r2156_yoo_copies/result_fix.txt`)
The tables of row 2155 had lost their confirmed `whole` rows to a job-script fault (see the correction in
`PREREG_like_copy_2026-12-05.md`). On the rerun tables: T1 31 of 39 (0.795), T2 58 of 90 (0.644). Both still fail
and the reading stands: sheets 35 and 40 are not a per-copy truth.
