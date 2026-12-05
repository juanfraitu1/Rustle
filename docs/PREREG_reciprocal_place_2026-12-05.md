# Pre-registration, row 2161: is a candidate row a family copy? Its best place in another genome (2026-12-05)

Goal of 2026-12-04, criterion 2 (rows without a member are shown to be family copies or are removed). Written
before the run. Workspace `r2161_reciprocal_place`, script `bench/pan_graph/reciprocal_place.py`.

## Why this test
The copy table finds a candidate one way: a member of another genome aligns to the place. Earlier evidence for
candidates (transcripts, CAT exon lines, CAT names, identity to the query) was closed as weak or failing. Not yet
tried is the reverse direction: take the row's own sequence, align it to another genome, and ask where it fits
best. A family copy should fit best on a family copy; a differently named relative, a fusion partner or repeat
sequence should fit best elsewhere. This is evidence by similarity (user ruling 4 of 2026-12-05).

## Method
Rows of the 49 tables of row 2155 (`r2155_like_copy/fix_*`) and of the Y tables of row 2157. Each ape row's
sequence is aligned to the human genome, each human row's to the chimpanzee genome (minimap2 `-x asm20`, no
secondaries). The alignment with the most matching bases is the row's best place. A row **passes** when that place
overlaps a counted row (member or whole) of the same family in the target genome by at least half of the shorter.
Families without a counted row in the target genome are left out and counted.

## Claims
- R1 (known copies pass). Member rows: at least 0.90 pass.
- R2 (known non-copies fail). Partner rows: at most 0.20 pass.
- R3 (published copies pass). Y candidates lying on a published copy (15, row 2157): at least 0.80 pass.
If R1 or R2 fails, the test is not a measure and nothing is read from the candidates.

## Reported if the controls hold
Candidates passing and failing, pooled, per family, with and without PGM5P (1,270 of 1,613); fragments and pieces
passing; Y candidates not on a published copy passing. Criterion 2 is then read as: of the rows without a member
that are whole or candidate, the share that is confirmed (by name or by this test) or kept out of the count.
No default changes; whether a passing candidate is counted is the user's call.

## Predicted
R1 holds (about 0.95); R2 holds; R3 holds narrowly (BPY2 in the African apes passes). Most PGM5P candidates fail;
of the other candidates about half pass.

## Result (2026-12-05, job 4552892, `r2161_reciprocal_place/{main,ychr}/places.tsv`): both controls FAIL, not a measure
| rows | 49 families of row 2155 | Y families of row 2157 |
|---|---|---|
| member (R1, bar >= 0.90) | 922 of 1,091 (0.845) | 414 of 435 (0.952) |
| partner (R2, bar <= 0.20) | 39 of 48 (0.812) | 6 of 8 |
| whole | 38 of 48 (0.792) | 12 of 16 |
| candidate | 311 of 1,671 (0.186) | 125 of 147 (0.850) |
| fragment | 277 of 913 (0.303) | 78 of 205 (0.380) |

- R1 fails on the main set. Known members whose best place in the other genome is not a counted family row are
  concentrated in a few families (FAM41 2 of 21, ACTR3 9 of 29, GGTLC 37 of 62, PDXDC 3 of 7): long rows whose
  best alignment lands on neighbouring or host sequence.
- R2 fails clearly. Flagged partners pass as often as members: a partner row overlaps the place of a family copy,
  so its best place in the other genome is on a family row too. The test cannot tell a copy from a row that merely
  contains or touches one.
- R3 not scored: by the registered rule nothing is read from the candidates when a control fails. The candidate
  figures above are listed for the record only.
This is the fifth line of evidence for candidate rows that does not hold (transcripts, CAT exon lines, CAT names,
identity to the query, best place in another genome). Candidates stay listed and not counted.
