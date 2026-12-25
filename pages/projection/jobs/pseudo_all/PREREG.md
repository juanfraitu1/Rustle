# Row 2625 (2026-12-25, before any run): pseudogenes and Soto families from lifting genes with extra copies
User: "can we add another pseudogene to prove it was not a fluke? Also could this way find the gene families proposed by Soto?"
Known before: 16 hand-picked genes (row 2620): SBDS the only one whose extra copy is an annotated pseudogene (chimp, gorilla).
Tools: `rustle minilift lift --copies --copy-id 0.9` and Liftoff 1.6.3 `-copies -sc 0.9`; other settings default.
## A. Pseudogenes. Source: human.gff3 of row 2620; scored: extra copies of protein-coding genes.
Targets: human itself, PTR, GGO, PAB. A copy MEETS an annotated gene when same-strand exonic bases shared are >= 0.5 of the shorter of the two.
 A1 per copy: meets a pseudogene / a coding gene / another gene / nothing annotated (in this order of: most shared bases).
 A2 human only: of copies meeting a pseudogene that NCBI gives a parent (gene_group "Related functional gene"): source gene = that parent.
 A3 human only, recall: of NCBI pseudogenes whose parent is in the input, the share met by a copy of that parent; split by
    CAT/GENCODE type at the same place (processed / unprocessed). Expected: low for processed (introns lost), higher for unprocessed.
 "Not a fluke" HOLDS if in human >= 100 different parents have a pseudogene found and A2 >= 0.80; apes: >= 20 parents each.
## Example for the page, by rule: coding gene other than SBDS, <= 15 coding exons and >= 3, whose copies meet a pseudogene in at least two of
 the three apes with Liftoff and Rustle giving identical exons there; longest human coding sequence first. If none: two -> one ape.
## B. Soto. CHM13 v1.0 lifted onto itself, source = all CAT v4 coding + unprocessed pseudogene genes, Rustle, copy id 0.9.
 Edge A-B: a copy of A meets B (rule above). Families = connected components. No copy number, no SD table used.
 B1 (primary) copies >= 0.98 identity; B2 >= 0.90. Scored on the 1,793 S1C genes with `soto score` (pair P / R, ARI); also families of
 >= 2 eligible genes complete, and complete and alone; and genes outside S1C joined to them.
 Reading of B1: "finds them" if pair P and R both >= 0.80; "finds part" if R >= 0.50; else "does not".
 References on the same score: full recipe 0.970 ARI, sequence only without copy number (ladder).
 Expected: part only: a copy must hold half of the gene's exons, Soto needs one shared exon; and copy number separates families.
