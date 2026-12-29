# Row 2662: does the family-finding step find families, does a 10-point lead name the right copy, do rival places lie in the same family
2026-12-28, written before any run of this row. User: the advisor does not believe that the step finds families; a new tab has to show whether and how it works.
Binary ~/rustle_target/release/rustle, step 4 / 5 as `rustle_pipeline.sh` calls it (asm10, --min-exonic-bp 1 --min-shared-exon-frac 0.0 --min-exon-share 0.5 --inflation 2.0). Family tables: row 2643 `def` runs (today's default), A119b and HG002 on CHM13.

## F. Families
F1 KNOWN ANSWER. Input = loci of A119b's own assembly, each cut out as its own small contig (+-1 kb), its transcripts moved with it; no names, no positions, no SEDEF table reach the step.
 - S (nothing to find): loci on protein-coding genes for which Ensembl Compara lists NO paralogue at any age, 3+ exons, span <= 60 kb, overlapping no other locus. Bar S: <= 1 % of them end up in a family.
 - P (planted): the same loci, each with one made-up copy at 1, 3, 5, 10, 15, 20, 25 or 30 % changed bases (90 % substitutions, 10 % 1-base indels, exons and introns alike), equal numbers, order fixed by seed 2662.
   Bar P1: >= 95 % of the pairs up to 10 % in one family. Bar P2: families holding two different originals <= 1 % of all. Above 10 %: reported.
 - R (real members): the members of A119b's families that overlap no other member. N (scrambled): the same loci, exons and lengths, each sequence replaced by a random one with the same dinucleotide frequencies. Bar N: no family at all. R reported (positive control).
F2 INDEPENDENT ANSWER. Pair precision / recall against Ensembl Compara (`rustle pair-score`, default level), A119b and HG002. Null: the same table with its members dealt at random to families of the same sizes, 20 times (seeds 1-20).
 The real values are KNOWN (0.915 / 0.670 A119b). Bar F2: real precision >= 10 x the null's mean in both.
F3 20 families drawn at random (seed 2662) from A119b's table, annotated names added afterwards, all shown whatever they are. No bar.

## L. The 10-point lead
Lead = AS of the primary - best AS of the read's other places. Real reads of family genes: HG002 on CHM13 (another person's genome) and gorilla KB3781 on its own genome; true place = where the read fits the individual's own two assembled haplotypes (row 1785's tables, decidable reads only).
KNOWN from rows 1786 / 2550: primary right among reads leading by > 10 is > 0.99 in both. This is a re-count with the primary's own lead, by band; no bar can be called blind.
Shown beside it, also known: copies >= 99.5 % identical (row 2611: 0.857 for other people's reads, 3,684 / 3,685 for the genome's own), row 2606 (a read of a known copy often does not lead by 10).

## M. Are the rival places, and the true copy, the other members of the family?
M1 real reads (HG002, row 1785's table) whose primary lies on a member of a family of HG002's own table: the best other place that is within 10 AS of the primary. Share on a member of the SAME family / of another family / on a locus of no family / on no locus of the assembly. Bar M1: same family >= 80 % of those on an assembled locus.
M2 simulated reads (sets B and H of row 2601, 0.5 % read error, AS), families = A119b's table: reads whose primary is WRONG and lies on a family member: the true place on a member of the same family. Bar M2: >= 80 % of those whose true place is an assembled locus.
Null for both: the chance that a member drawn at random from the table is of the same family (sum over the reads).
A place is on a member / locus when it shares an aligned or annotated exon base... for M1 / M2 only spans are kept, so: largest span overlap with a locus on the same strand (M2: the start position lies in the locus span).
The family table with the unspliced members (`fam.copies.mingled.tsv`, default product) is used; the plain table is reported beside it.

## Predictions
S holds, N holds, P1 holds, P2 holds, P falls under 0.5 between 15 and 25 %. F2 holds. M1 holds. M2 holds, less clearly.
A failed bar is shown on the page like the others.

## Amendment 1 (after the first look at M1 / M2, 2026-12-28)
First M1 / M2 values by span overlap: M1 0.818, M2 B 0.858, H 0.739. The span rule put reads of SMN1 and SMN2 on a 276 kb read-through locus that spans SMN1 (MCL35), although the table holds both genes in one family (MCL137).
New rule, fixed before the re-count: a place is on a member / locus when it touches one of its EXONS (M1: the read's span; M2: the start position +-20 b); among several, the one whose span is most like the read's (M1: highest overlap / union; M2: shortest span). Same bars. Both values are kept in RESULT.md.

## Addition 2 (after F1, no bar)
P1 FAILS: 91 of 91 at 1, 3, 5 %, 34 of 91 at 10 %, 0 from 15 %. Finer steps 5, 6, 7, 8, 9, 10, 11, 12 % (same loci, seed 26622) to draw the curve; the same input with `asm20` (the preset before 2026-12-14, a switch today). Description only.
