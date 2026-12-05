# Pre-registration: do candidate rows carry a gene model in an independent annotation (row 2151, 2026-12-05)

Goal of 2026-12-04, criterion 2. Rows 2147 and 2150 list whole rows without a named gene as `candidate` (not counted)
with no independent evidence on what they are. The CAT annotations of the five non-human genomes (Cactus / liftover
based, built independently of the RefSeq annotation the tables use) are on disk as exon lines without gene names:
`genomes/{PTR,PPA,PPY,PAB}/cat.gff3`, `r1735_ggo_cat/cat.gff3`.

## Measure (`bench/pan_graph/cat_support.py`)
A row is CAT-supported when a CAT exon on the row's strand overlaps the row's place. Without names this says "an
independent pipeline puts a gene model here", not "it is this family". Human rows are left out (no CAT file).
Tables: the seventeen of rows 2147 and 2150 (`own_*`), nothing rerun. No table and no CAT file was looked at for
this before registration.

## Claims
- **K1 (the measure works):** >= 0.80 of member rows are CAT-supported (pooled).
- **K2 (the candidate rule removes the right rows):** the CAT-supported share of candidate rows is at most half the
  share of member rows.
Reported without a bar: supported candidates per family (these are the rows most likely to be copies the count
misses), and the shares of whole, piece, fragment rows.

Predicted: K1 holds (about 0.9; pseudogene families GOLGA2P and REXO1L may pull it down). K2 uncertain: 1,669 of the
candidates are REXO1L array units, and if CAT lifts REXO1L models onto them K2 fails outright.

If K2 fails, the reading is that many candidates are gene-like copies and "listed, not counted" undercounts.
