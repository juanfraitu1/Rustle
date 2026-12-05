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
