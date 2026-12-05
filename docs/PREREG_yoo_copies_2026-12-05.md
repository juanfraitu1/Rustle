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
