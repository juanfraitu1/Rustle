# Which gene pairs the strict family rule removes on human (2026-12-06, user request)

> **Read first (2026-12-07, row 2201).** The result numbers in this file were made before the unit fix of row 2199 (a gene with a single coding transcript had no unit in the protein rule) and are kept as the record of what was run. The valid numbers and verdicts are in the section "Result on the fixed units" of this file; every section marked SUPERSEDED holds pre-fix numbers and, for every claim, in `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`.

Description, not a registered test. Rule = row 2170 (a locus leaves its stage family when its protein lies in another
protein family and no 0.97-identity group ties it to a staying locus). Six human samples: A119b, HG002, WTC11 r1 to
r3 (stage and strict tables of rows 2168 / 2170) and the human testis run (row 2171). Workspace `r2177_partner_table`.
- `strict_removed_pairs_2026-12-06.tsv`: every protein-coding gene pair the rule removes (105 distinct), its class
  (unrelated = related by no source; related, older; true = a Compara pair at the simiiform level), the gene that left,
  the samples.
- `strict_leaving_genes_2026-12-06.tsv`: the 29 annotated genes whose leaving removes a scored pair, with the family
  they left and the pairs removed by class.

## Result on the fixed units (2026-12-07, row 2201): the valid numbers: the same count on the fixed units
Everything above was made with strict tables built before the unit fix of row 2199.
Removed / present in the stage, per sample (unrelated; true), strict table on the fixed units: A119b 41 / 111; 56 / 1,385.
HG002 7 / 22; 5 / 182. WTC11 r1 17 / 19; 6 / 146. r2 15 / 24; 7 / 139. r3 8 / 13; 4 / 156. Testis 42 / 113; 61 / 1,722.
Distinct removed pairs 153: 73 unrelated, 7 related at an older level, 73 true (before the fix 105: 72, 6, 27). The
unrelated pairs removed are the same ones (MTPAP and AC005154.5 leaving GOLGA; the mixed family of RPL39L, OR52A1, TRDN,
HHLA1, TFPI on WTC11). The true pairs removed rise from 27 to 73: GOLGA2 still leaves in five of six samples, and two new
genes leave on the two testis-rich samples, GAGE10 and PAGE1, each taking 35 true pairs per sample. So on the fixed units
the rule removes as many true pairs as unrelated ones. Table: `strict_removed_pairs_fixed_units_2026-12-07.tsv`
(workspace `r2201_protein_tier_fixed/removed`). Not redone: the trace of why GOLGA2 leaves and PKD1 / NOTCH2NL stay.

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Counts
Distinct removed pairs: 72 unrelated, 6 related at an older level, 27 true.
Removed / present in the stage, per sample (unrelated; true): A119b 40 / 111; 23 / 1,385. HG002 7 / 22; 1 / 182.
WTC11 r1 17 / 19; 3 / 146. r2 15 / 24; 6 / 139. r3 8 / 13; 4 / 156. Testis 41 / 113; 23 / 1,722.

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): What leaves
| leaving gene | family it left | unrelated pairs removed | true pairs removed | samples |
|---|---|---|---|---|
| MTPAP (chr10) | GOLGA | 20 | 0 | A119b, testis |
| AC005154.5 (chr7) | GOLGA | 20 | 0 | A119b, testis |
| RPL39L, HHLA1, OR52A1, TFPI, TRDN, ABHD12B | one mixed family of unrelated genes | 26 between them | 0 | WTC11 r1 to r3 |
| SLC7A5 (chr16) | NPIPB / BOLA2 | 3 | 0 | HG002 |
| RHEX, UGT2B17, UBE2D2 | one mixed family | 3 between them | 0 | HG002 |
| ERVW-1, YY1AP1, RAB40A, MSTRG.2518 | single partners | 1 each | 0 | one or two |
| **GOLGA2 (chr9)** | GOLGA | 2 | **18** | five of six |
| TCEAL3 / TCEAL4, PRDM7 / PRDM9, BEX2 | own family | 0 (6 older-related) | 1 | two to five |
| ZNF718, CYP3A4, HPR, REG3A, DHFR2, SPATA31D1, EOLA2 | own family | 0 | 8 between them | one to three |

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Reading
- The gain is two things: the GOLGA family losing its two partner genes MTPAP and AC005154.5 (the two testis-rich
  samples), and one mixed family of unrelated genes dissolving on the three WTC11 replicates (HHLA1, the HERV-H
  LTR-associating gene, is among them; whether a shared repeat joins them was not checked here).
- The cost is mostly ONE gene: GOLGA2, a real GOLGA member, leaves in five of six samples and takes 18 of the 27 true
  pairs removed. Keeping GOLGA2 would remove most of the recall loss of rows 2170 / 2171.
- **Correction of rows 2171 / 2174 texts:** I wrote that the rule removes the NPIP - PKD1 and NBPF - NOTCH2NL pairs.
  It does not: no removed pair contains PKD1, NOTCH2NL or GCC2, and on the testis run 34 false pairs with PKD1 or
  NOTCH2NL remain after the rule. Those are the stage's unrelated pairs (true), not what the rule removes (wrong).
  Why they stay (no protein for the long gene, or a 0.97 tie to a family member) was not checked.

## SUPERSEDED, pre-fix run (kept only as the record of what was run; its numbers are NOT valid, see "Result on the fixed units" above): Why GOLGA2 leaves and PKD1 / NOTCH2NL stay (testis run, traced through `r2171_strict_fresh/HSA.{veto,tier,strict}.copies.tsv`)
- GOLGA family (35 loci: GOLGA8, GOLGA6, pseudogenes, MTPAP, AC005154.5, GOLGA2): the veto flags GOLGA2, MTPAP and
  AC005154.5 alike, and none of the three sits in a 0.97-identity group, so all three leave. To the rule's two lines
  GOLGA2 looks like a partner: its protein is outside the GOLGA8 / GOLGA6 protein family and its DNA is below 0.97 to
  every member. It is the old parent gene of the family, a "gene family" member rather than a recent copy.
- NPIP family (28 loci): PKD1 is not flagged by the veto, and it sits in the 0.97-identity group with 24 other loci.
- NBPF family (34 loci): NOTCH2NLA is not flagged, and it sits in the 0.97-identity group with 29 other loci.
So both lines keep PKD1 and NOTCH2NL: their loci carry near-identical DNA of the family's duplication block.
Not checked: whether PKD1 / NOTCH2NLA are unflagged because they got no protein or because of the majority vote.
