# PREREG row 2125: are the protein rule's families older than the RNA rule's? (2026-12-04)

User goal (2026-12-04): an advisor-ready page that shows "what the protein family rule and the RNA family rule
each find and miss"; its step 2: "show that the two rules differ by age ... register it as a row before looking".
Written before any pair identity was computed. Workspace `r2125_rule_ages`; `bench/pan_graph/rule_ages.py` at the
commit of this document.

## Seen
The family counts of the two rules on the human testis run (row 2123's addendum): 2,672 protein families made
only of genes outside every RNA family; 0.76 of RNA family pairs with two proteins in one protein family; 63
comparable RNA families with no protein link; 508 not comparable. No identity between any pair has been looked at.

## Measure (frozen; the header of the script is the full statement)
Human testis run of row 2087, proteins of `tools/transcript_proteins.py` without `open_frame`, protein families of
`protein_families.py`. Up to 20 random pairs per family (seed 0). Pair groups: `both`, `protein_only`,
`rna_unlinked` (same RNA family, two proteins, no protein link), `rna_noprot` (same RNA family, a locus without a
protein). Identity = matches / columns of the best minimap2 asm20 alignment of the two spliced transcripts (at
least 200 columns); no alignment = `none`.

## Claims
- **A1:** at most 0.25 of the `protein_only` pairs align at 0.90 identity or more. Predicted: holds (about 0.10).
- **A2:** at least 0.75 of the `both` pairs align at 0.90 or more. Predicted: holds.
- **A3:** at least 0.50 of the loci without a protein in the `rna_noprot` pairs overlap no annotated
  protein-coding gene. Predicted: holds (0.6 to 0.8).
Description, not judged: the `rna_unlinked` and `rna_noprot` identities; the shares aligned at all and at 0.95;
the identity histogram of each group (the figure of the page); the gorilla run of `protein_families.py`.

## Limits stated beforehand
The RNA rule is itself built on DNA similarity, so high identity inside RNA families (A2 and the two rna groups)
is partly circular; A1 is the claim that carries information. A DNA aligner finds nothing below roughly 0.75 to
0.80 identity: `none` means "older than that", not a measured age. Identity of spliced transcripts, not of the
loci. One species, one tissue; the proteins are those of assembled transcripts, often partial (row 2123).
`protein_only` pairs can be splice-incompatible fragments of one recent family that the RNA rule missed for want
of expression at one locus: A1 failing would say so.

## Amendment 1 (2026-12-04, written before the result of the job was read)
While the job ran I drew the sample for the hand reading (step 3 of the goal; 20 protein-only families, 20 RNA
families whose proteins do not link; names, protein lengths and blastp hits only, no DNA identity). 8 of the 20
protein-only families are ONE gene that the assembly holds under two or more gene_ids (ZMYM2, RLN2, MRAP2, FOXO1,
AKAP3, ANKRD17, ZNHIT6, TTYH2): my unit "a gene_id outside the families" made a family of a gene with itself.
Such a pair aligns at 1.00 and says nothing about age. Change, for every group: a pair is dropped when the two
units are the same place = their protein-carrying transcripts share coding bases on the same strand
(`protein_families.py` now builds its units this way; the pair table of the job is rescored with the new units,
`rule_ages.py rescore`). A1, A2, A3 are judged on the rescored table; the table as first registered is reported
beside it.
