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

## Result (2026-12-05, `r2151_cat_support/result.txt`)
| Claim | Measured | Outcome |
|---|---|---|
| K1 member rows CAT-supported >= 0.80 | 222 of 501 (0.443) | FAILS |
| K2 candidate share <= half the member share | 70 of 1,886 (0.037) against 0.443 | holds by the letter, VOID because K1 fails |

Prediction for K1 wrong (said about 0.9). The measure does not work: CAT has no exon on any member row of REXO1L
(0 of 121) or XKRY (0 of 8) and on few of FRG1 (15 of 84), TPTE (16 of 53), GOLGA2P (8 of 23). K2's low share is
REXO1L (0 of 1,668 candidates), where CAT is silent on members too, so it says nothing about the candidate rule.

Seen after the run, not a claim: in the seven families with candidates where CAT supports at least one member row,
candidates are supported 70 of 157 (0.446) against member rows 113 of 228 (0.496). There the candidate rows look
as gene-like to CAT as the members do (GOLGA2P 47 of 84 candidates against 8 of 23 members, PKD1P 8 of 15 against
35 of 43). This points to "listed, not counted" undercounting copies in such families; it does not show family
identity, because CAT has no names here.

Other kinds, pooled: whole 7 of 20, piece 17 of 50, fragment 235 of 544, partner 0 of 8.
Not checked: CAT files with gene names (would allow a family test); why CAT is silent on REXO1L, XKRY.
