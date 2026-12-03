# PREREG row 2093 (check): is the SMN mix on the graph page in HG002's own genome? (2026-12-03; goal step 3)

Registered before looking. Goal `docs/GOAL_assignment_method_2026-12-03.md`, step 3. Workspace `~/ws/r2093_smn_mix`.

## Claim on the page "Reads on two gene copies"
217 HG002 reads carry SMN1's base at the first of the six transcript differences (position 157) and SMN2's bases at the
later ones they cross (1241, 1970). The page says this recurs too often to be a sequencing error and is a sequence of
this person that the reference does not have, "not checked here against the person's genome".

## Check
The SMN1 and SMN2 transcripts of CHM13 aligned to HG002's maternal and paternal assemblies (row 2078's alignments,
`mat.cdna.paf`, `pat.cdna.paf`; hits covering >= 0.90). For every SMN copy found there: the haplotype's base at each of
the six positions, written as 1 (SMN1's base), 2 (SMN2's base) or x.

## Verdict rule
CONFIRMED when at least one HG002 copy carries 1 at position 157 and 2 at positions 1241 and 1970. NOT CONFIRMED
otherwise: the page's sentence is then replaced by what the genome shows.

## Prediction
CONFIRMED.

## Current state (2026-12-03): CONFIRMED
| HG002 copy | bases at 157, 1123, 1241, 1389, 1504, 1970 (1 = SMN1's, 2 = SMN2's) |
|---|---|
| maternal chr5:72.65 Mb | 1 1 1 1 1 1 |
| maternal chr5:71.76 Mb | 1 1 2 2 2 2 (the mix) |
| paternal chr5:78.20 Mb | 1 1 1 1 1 1 |
| paternal chr5:77.58 Mb | 2 1 2 2 2 2 |
The 217 reads are reads of the maternal hybrid copy. The page's sentence now says so (`r2091_read_class/graph_page`).
Output: `~/ws/r2093_smn_mix/result.txt`.
