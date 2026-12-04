# PREREG row 2115: what the surplus rows of the member-query table are (2026-12-04)

Follow-up of row 2114 (user: "lets check the surplus rows"): its tables hold about twice as many rows as annotated
members. Written before any name, biotype or share of a surplus row was looked at (seen so far: the counts in row
2114's logs). Workspace `r2115_surplus_rows`; `blocks_units.py surplus`, on row 2114's `rows.tsv`, no new alignment.

## Definitions
- Rows of the seven tables of row 2114, pooled; a row overlapping an already taken row of the same genome by half
  of the shorter is counted once (GOLGA8 and GOLGA6L share 96 members). Member = member of any of the seven families.
- **Surplus row:** no member among the annotated genes at its place. Two kinds: *other gene* (some annotated gene
  there) and *no gene*.
- **Family name:** symbol or description of a gene matches, case ignored,
  GOLGA8 / GOLGA6L `GOLGA[68]|golgin subfamily A member [68]|golgin A[68]`; CT47A `CT47|cancer/testis antigen (family )?47`;
  XAGE `XAGE|X antigen family`; NPIP `NPIP|nuclear pore complex[- ]interacting protein`;
  SPATA31 `SPATA31|spermatogenesis[- ]associated (protein )?31`; TBC1D3 `TBC1D3|TBC1 domain family member 3`.
  The names come from the annotation's protein homology, not from the family rule.

## Claims (seven families pooled)
- **S1:** at least half of the *other gene* rows carry the family name (relatives the family rule left out, not
  unrelated genes). Predicted: holds, about 0.6; fails inside XAGE and TBC1D3.
- **S2:** of the human *no gene* rows, at least half have a CHM13 GENCODE gene whose name carries the family name.
  Predicted: holds, about 0.7.
Description: per family and kind, the biotype of the other gene, exon share (>= 0.9 or 0.5-0.9), assembled
transcripts, per species; for *no gene* rows of the other five apes only share and transcripts.

## Limits stated beforehand
A family name in an annotation is homology-based naming, not copy-level truth, and automated annotations name
unevenly ("uncharacterized LOC"). Nothing confirms a *no gene* row outside human. Why the family rule left a named
relative out is not examined here. Nothing here feeds the family definition.

## Result (`r2115_surplus_rows/surplus.log`; no job, row 2114's tables)
Counted once across families: 1,440 rows, 733 with a member, 307 on another gene only, 400 on no annotated gene.
- **S1 FAILS: 82 of 307 (0.267, bar 0.50; predicted 0.6).** Per family (named of other-gene rows): GOLGA8 14 of 50,
  GOLGA6L 8 of 42, CT47A 5 of 5, XAGE 24 of 25, NPIP 24 of 143, SPATA31 none, TBC1D3 7 of 42. I predicted XAGE and
  TBC1D3 to fail; XAGE is the cleanest and the large families fail.
- **S2 FAILS narrowly: 37 of 77 (0.481, bar 0.50; predicted 0.7);** 71 of 77 have some GENCODE gene. GOLGA8 5 of 7,
  GOLGA6L 5 of 20, CT47A 3 of 3, XAGE 0 of 2, NPIP 13 of 30, SPATA31 6 of 6, TBC1D3 5 of 9.
- What the unnamed other genes are: PKD1 and its neighbours (NPIP; the PKD1P-NPIP fusion members are queries), USP32
  and USP32 pseudogenes (TBC1D3; USP6 = USP32 + TBC1D3 is a member), GOLGA2 pseudogenes, UBE2Q2, DNM1 pseudogenes,
  ITSN2, ADAMTS7 (GOLGA). Mostly `part` rows (NPIP 84 of 119 unnamed, TBC1D3 29 of 35). Unnamed protein-coding: NPIP
  82, GOLGA8 20, GOLGA6L 15, TBC1D3 17.
- No-gene rows outside human: mostly `part` and without transcripts (bonobo NPIP 98 rows, 3 whole, 26 with
  transcripts). Whole ones with transcripts cluster in the orangutans (GOLGA6L 17 whole of 19, TBC1D3 8 of 20).

**Reading.** The surplus is not mainly unannotated family copies. A query that is a whole gene span carries (1) the
duplicated sequence next to and inside the member (introns, neighbouring duplicons of the same block) and (2) the
foreign half of fusion members, and each finds its own places at half of the exon bases. Where members are plain
genes the table is clean (CT47A, XAGE, SPATA31). So row 2114's member reach and tandem separation stand, and its row
count does not count copies. Candidates worth a look are the whole rows with transcripts: about 60 across the apes.
Not done: any fix (dropping fusion members as queries, or requiring exon share against the family's shared exons
only) would be a new registered row; the named rows were not checked for why the family rule left them out.

## Addendum, description (user: "ok lets check for that"): why the family rule left the named relatives out
`r2115_surplus_rows/why_named.py`, `why_named.log`; no claim. The 82 named rows hold 84 genes. The member rule of row
2082 (`copy_age.py`) asks for an alignment of the gene's longest transcript to a seed transcript of >= 500 bases and
>= half of the shorter one. Against that rule:
- **29 have no alignment to a seed at all** (minimap2 asm20): another subfamily, too far from the seeds. CT47C1 against
  the CT47A seeds (5 of 5), GOLGA6A-like genes against the GOLGA8 seeds (11), NPIP 8, GOLGA6L 3, TBC1D3 2.
- **24 align over less than half of the shorter transcript:** partial relatives and fusions (NPIP 14, e.g.
  PDXDC2P-NPIPB14P; GOLGA6L 4, GOLGA8 3, TBC1D3 3).
- **18 have a transcript under 500 bases, 13 an alignment under 500 bases:** 25 of these 31 are XAGE, whose
  transcripts are 330-800 bases; the 500-base floor cuts a short-gene family.
Reading: the member rule is bounded by the seeds' subfamily (asm20) and by a fixed 500-base floor. The genome rows
reach across subfamilies because the queries are members of all six genomes. Both are properties of row 2082's
member list, not of the `families` stage, and nothing here changes either.
