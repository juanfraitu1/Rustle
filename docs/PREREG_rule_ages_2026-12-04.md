# PREREG row 2125: are the protein rule's families older than the RNA rule's? (2026-12-04)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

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

## Result on the fixed units (2026-12-07, row 2201): the valid numbers: the family comparison on the fixed units
**Correction 2026-12-07 (row 2201).** The table above was made before the unit fix of row 2199 (a gene with a single coding transcript had no unit). Same inputs, fixed units (`r2201_protein_tier_fixed/{HSA,GGO}.b.pf.log`, proteins without `open_frame`):
| | human | gorilla |
|---|---|---|
| RNA families with two or more transcribed loci | 843 | 422 |
| ... fewer than two loci with a protein (the protein rule cannot see them) | 521 (was 603) | 89 (was 219) |
| ... comparable: all protein loci linked / some / none | 210 / 50 / 62 | 201 / 47 / 85 |
| pairs of one RNA family, both with a protein, in one protein family | 2,030 of 2,682 = 0.76 (was 0.78) | 1,015 of 1,393 = 0.73 (was 0.72) |
| protein families | 2,027 (was 1,632) | 1,892 (was 1,236) |
| ... wholly outside the RNA families | 1,740 (was 1,412) | 1,595 (was 1,035) |
| ... inside one RNA family / one plus outside genes / joining several | 135 / 115 / 37 | 125 / 156 / 16 |
| largest protein family (units) | 402 (was 370) | 384 (was 336) |

**Pair ages on the fixed families (row 2201, amendment 1, same script, inputs and seed):**
| group | pairs (was) | aligned at all (was) | at 0.90 or more (was) |
|---|---|---|---|
| both rules | 1,031 (715) | 0.952 (0.959) | 0.694 (0.681) |
| protein only | 5,043 (3,553) | 0.089 (0.065) | 0.053 (0.039) |
| RNA only, two proteins that do not link | 282 (195) | 0.571 (0.549) | 0.394 (0.431) |
| RNA only, a locus without a protein | 2,568 (2,926) | 0.738 (0.742) | 0.591 (0.588) |

A1 holds (0.053, bar <= 0.25; 0.911 of the protein-only pairs do not align at all, was 0.935). A2 FAILS (0.694, bar >= 0.75).
A3 holds (0.886 of the protein-less RNA-family loci overlap no annotated protein-coding gene, was 0.83). All three verdicts
as recorded, as predicted.

**Hand reading on the fixed units.** Forty families redrawn on the fixed units (row 2201, amendment 3; `sample.py`, seed 0, `r2201_protein_tier_fixed/sample/sample.txt`;
names, protein lengths, blastp hits), read 2026-12-07:
- 20 protein-only families: 20 real old paralog pairs or triplets (PXDN / PXDNL, HSPH1 / HSPA4 / HSPA4L, PHB1 / PHB2,
  EAF1 / EAF2, SMARCD1 / 2 / 3, INTS6 / INTS6L, ADGRL1 / 2 / 3, LNX1 / LNX2, U2AF1 / U2AF1L4, CD151 / TSPAN11, GCA / SRI,
  LRP5 / LRP6, MACF1 / DST, TBC1D15 / TBC1D17, KCTD2 / 5 / 17, EIF1 / EIF1B, ABCD1 / ABCD2, S100A2 / A4 / A6, ZCCHC12 /
  ZCCHC18, CACNA2D3 / CACNA2D4; 50 to 92 % protein identity). None is one gene with itself. In one (CACNA2D4) the gene
  lies under two units that share no coding base; they do not link to each other, both link to CACNA2D3.
- 20 RNA families whose proteins do not link: 12 hold a truncated copy whose protein matches at 76 to 98 % identity but
  covers under 35 % of the longer protein (8 named pseudogenes: CD177P1, PMS2CL, SUZ12P1, AMZ2P1, PARGP1, ANAPC1P2,
  RABGEF1P2, the GLUD1 pseudogene; also PRDM7 against PRDM9), 7 show no protein similarity (DND1P1, a 30 aa and a 36 aa
  protein, DISP1 with RAB40A, TOGARAM1 with ERVW-1: unrelated genes or a link outside the coding sequence), 1 is a real
  paralog pair under the 50 % identity floor (BEX2 / BEX4, 38 %).
Before the fix (first units): 12 real and 8 one gene with itself; 14 truncated and 6 without similarity. Predicted for
the redraw: no gene with itself, mostly old paralogs, mostly truncated copies: right.

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Result (2026-12-04, job of `run2.sbatch`, 43 s): A1 holds, A2 FAILS, A3 holds
The first job stopped at `import pysam` (wrong Python first on PATH) before any identity was computed, so there is
no table "as first registered"; the run used the corrected units directly (no pair is one gene: 0 dropped).
| group | pairs | no alignment | below 0.90 | 0.90 to 0.95 | 0.95 and above | share at 0.90+ |
|---|---|---|---|---|---|---|
| both rules | 715 | 29 | 199 | 94 | 393 | 0.68 |
| protein only | 3,553 | 3,321 | 93 | 55 | 84 | 0.04 |
| RNA only, two proteins that do not link | 195 | 88 | 23 | 22 | 62 | 0.43 |
| RNA only, a locus without a protein | 2,926 | 755 | 450 | 351 | 1,370 | 0.59 |
- **A1 holds as predicted:** 0.039 of the protein-only pairs align at 0.90 or more (bar 0.25, predicted about
  0.10); 0.935 do not align at all.
- **A2 FAILS, prediction wrong:** 0.68 of the pairs both rules join align at 0.90 or more (bar 0.75). 0.28 of them
  align below 0.90: RNA families are not only near-identical copies.
- **A3 holds, above my range:** 0.83 of the RNA-family loci without a protein overlap no annotated protein-coding
  gene (bar 0.50, predicted 0.6 to 0.8).
Description: 0.26 of the pairs with a protein-less locus and 0.45 of the unlinked pairs do not align as spliced
transcripts although they share an RNA family (the family link runs through another transcript, another part of
the locus, or a chain of members: not looked at). Loci overlapping a protein-coding gene: both 0.76, protein only
0.98, unlinked 0.63.
Reading: the protein rule's own families are old (19 of 20 pairs beyond the reach of a DNA aligner); the RNA
rule's own families are recent copies without a coding gene. The middle ground both rules reach is wider in age
than I said.

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): The other steps of the goal (description, 2026-12-04)
**Corrected family comparison** (`protein_families.py` with units by shared coding bases; workspace
`protein_families_step4_2026-12-04`, `HSA2.*`, `GGO2.*`; proteins without `open_frame`):
| | human | gorilla |
|---|---|---|
| RNA families (two or more transcribed loci) | 843 | 422 |
| ... not comparable (fewer than two loci with a protein) | 603 | 219 |
| ... comparable: all linked / some / none | 154 / 36 / 50 | 117 / 33 / 53 |
| pairs of one RNA family, both with a protein, in one protein family | 1,646 of 2,098 = 0.78 | 558 of 774 = 0.72 |
| protein families | 1,632 | 1,236 |
| ... wholly outside the RNA families | 1,412 | 1,035 |
| ... inside one RNA family / one plus outside genes / joining several | 103 / 86 / 31 | 85 / 105 / 11 |
| largest protein family (units) | 370 | 336 |
The figures of row 2123's addendum (2,672 protein-only families, 0.76) were inflated by the unit flaw: 1,412.
The gorilla, whose own annotation covers 0.73 of the family transcripts, gives the same picture.

**Hand reading of 20 + 20 families** (drawn with seed 0 on the first units; `sample.txt` in the same workspace;
names, protein lengths, blastp hits):
- 20 protein-only families: 12 real old paralog pairs or triplets (CA10 / CA11, RAD23A / B, PLPP1 / 2 / 3,
  HNF4A / G, CPXM1 / CPXM2 / AEBP1, RCBTB1 / 2, TST / MPST, THRA / THRB, VAV1 / 2 / 3, ALAS1 / 2, TRA2A / B,
  MEX3B / C; 52 to 81 % protein identity), 8 one gene under two gene_ids (the flaw, since corrected; 12 of 20
  agrees with 1,412 of 2,672). No chance frame, no partial protein.
- 20 RNA families whose proteins do not link: 14 hold a truncated copy whose protein is too short for the 35 %
  rule (8 of them named pseudogenes: DNAJB1P1, PMS2CL, CDRT15P1 / P2, CCDC121P1, CD177P1, SUZ12P1, the CT55 and
  GLUD1 pseudogenes; hits of 76 to 100 % identity over 21 to 279 aa), 6 show no protein similarity at all (the
  RNA link lies outside the coding sequence, or the two transcripts took the frames of different genes).
  Not separated: a copy that is truncated in the genome from a transcript that is partial.
So the stop condition of the goal is not met: the protein-only side is real, and the unlinked RNA side is mostly
truncated copies, which is itself what the protein rule cannot see.

**Why JMJD7-PLA2G4B gave no full protein in row 2123** (17 marked copies with a transcript): at 14 the longest
annotated protein of the copy is itself under 0.90 of the 1,012 aa human read-through protein (86 to 891 aa;
most are PLA2G4B-like, 706 to 789 aa), so the bar could not be met there by any transcript. Against the copy's
own annotated protein, 7 of 17 of ours reach 0.90; of the 10 that do not, 6 transcripts do not span the annotated
one and 4 span it but end the frame early (other exons). Both causes; the reference length was the larger one.
