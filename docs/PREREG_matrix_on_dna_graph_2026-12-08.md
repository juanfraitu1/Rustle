# Row 2225: substitution matrices on the coding bubbles of the DNA family graphs (2026-12-08)

User, 2026-12-08, after row 2223 (matrices on the protein graphs define neither tier better): "Matrices on the DNA
graphs". Question: inside a multi-copy family, do the amino-acid changes a copy carries, weighted by BLOSUM62,
PAM250 or Grantham's distance, separate functional copies from decaying ones?

## What is already known
- The reading frame on the DNA family graph (`codon_graph.py`, rows 2117 / 2120): on seven families coding copies
  0.89 intact, pseudogenes 0.82 broken; on GOLGA8 / GOLGA6L / NPIP (human) coding 0.71 intact, and 8 of 14 curated
  pseudogenes keep an open frame. The frame cannot label those.
- Missense / synonymous counts were 1.87 (coding), 2.58 (pseudogene), 2.31 (low quality): a count, no matrix.

## Method
`codon_graph.py` now writes the amino-acid pair of every missense change (reference residue, member residue; the
member is read against its nearest other protein-coding member on the DNA family graph; self-test extended).
`matrix_graph.py coding` gives per member with >= 0.5 of the reference coding bases reached:
count = missense / (synonymous + 1) (the baseline, no matrix); grantham = sum of Grantham distances / (synonymous + 1);
radical = changes with Grantham > 100 / (synonymous + 1); b62, pam = sum of max(0, -score) / (synonymous + 1).
Label = the annotation: protein_coding v pseudogene (Gnomon "LOW QUALITY PROTEIN" and other biotypes set aside).
Measure = area under the curve, pseudogene above coding.

## Families and graphs (none looked at for a matrix measure; nothing is tuned)
Six apes per graph. Graph walk: CT47A, XAGE, LRPAP1, MAPKBP1, SPTBN5, SPATA31, TBC1D3 (`r2087_pan_family_splicing/graphs`).
Pairwise anchors (the graph folds): GOLGA8, GOLGA6L, NPIP (`r2117_codon_frame/g_*`). A member in two families counts once.

## Claims
- **M1 (the matrix adds to the count): the best of grantham, radical, b62, pam has an area under the curve >= that of
  count + 0.03, on all ten families pooled AND on the human members alone.**
- **M2 (where the frame cannot decide): among members the frame call says are intact, the best matrix measure
  reaches an area under the curve >= 0.70, all species pooled** (not judged under 10 pseudogenes).
Description: mean Grantham distance per missense change (members with >= 3), per family tables.

## Verdict rule
M1 and M2 hold -> the matrix-weighted load is a candidate per-copy label on the family graph (opt-in; the user's
call). M1 fails -> the matrices add nothing to a count on the DNA graphs either; the bubble values stay a description.

## My predictions
M1 fails (young copies carry few changes each; weighting a handful of changes adds noise, not signal). M2 fails
(under 0.70). The count itself separates weakly (about 0.6).

## Limits
Gnomon calls ape pseudogenes partly from a broken frame (circular for the apes; the human biotypes are curated);
one reference frame per member; pseudogenes are few (about 50); no site normalisation (not a dN / dS).

## Outcome (run 2026-12-08, job 4576718, 106 s on one node)
**M1 FAILS, M2 FAILS: the matrices add nothing to a count on the DNA family graphs. Nothing is wired.** Both predicted.

Area under the curve, pseudogene above coding (0.5 = chance):

| measure | all species (89 pseudogenes, 541 coding) | human (18, 84) | frame intact, all species (25, 448) | frame intact, human (9, 65) |
|---|---|---|---|---|
| count (no matrix) | 0.659 | 0.474 | 0.533 | 0.389 |
| Grantham load | 0.670 | 0.479 | 0.554 | 0.380 |
| radical load (Grantham > 100) | 0.663 | 0.499 | 0.592 | 0.417 |
| BLOSUM62 load | 0.671 | 0.471 | 0.616 | 0.387 |
| PAM250 load | 0.678 | 0.507 | 0.543 | 0.428 |
| mean Grantham per change (>= 3 changes) | 0.560 | 0.523 | 0.565 | 0.418 |

- M1: best matrix 0.678 against count 0.659 on all species (+0.019, bar +0.03): fails. On human alone the difference
  is +0.033, but every measure is at chance (0.47-0.51) there, so it means nothing.
- M2: best 0.616 among frame-intact copies (bar 0.70): fails.
- On the curated human labels no measure separates coding copies from pseudogenes at all; the 0.66 on all species
  comes from the ape labels, which Gnomon derives partly from the sequence itself.
- Per family the sign changes: SPATA31 count 0.839 / Grantham 0.810; GOLGA8 0.725 / 0.722; GOLGA6L 0.648 / 0.696;
  LRPAP1 0.617 / 0.734 (4 pseudogenes); MAPKBP1 0.540 / 0.515; TBC1D3 0.641 / 0.614; NPIP 0.392 / 0.405; CT47A, XAGE,
  SPTBN5 have no pseudogene.
Kept: `codon_graph.py` writes each copy's missense changes (reference residue + member residue), so a change on the
DNA family graph can be shown with its matrix value. Not a label for functional v decaying copies.
Not done: site normalisation (dN / dS proper), more families, expression as the label instead of the biotype.
