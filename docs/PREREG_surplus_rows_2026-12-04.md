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
