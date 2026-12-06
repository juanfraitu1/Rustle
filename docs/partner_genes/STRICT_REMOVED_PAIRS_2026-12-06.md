# Which gene pairs the strict family rule removes on human (2026-12-06, user request)

Description, not a registered test. Rule = row 2170 (a locus leaves its stage family when its protein lies in another
protein family and no 0.97-identity group ties it to a staying locus). Six human samples: A119b, HG002, WTC11 r1 to
r3 (stage and strict tables of rows 2168 / 2170) and the human testis run (row 2171). Workspace `r2177_partner_table`.
- `strict_removed_pairs_2026-12-06.tsv`: every protein-coding gene pair the rule removes (105 distinct), its class
  (unrelated = related by no source; related, older; true = a Compara pair at the simiiform level), the gene that left,
  the samples.
- `strict_leaving_genes_2026-12-06.tsv`: the 29 annotated genes whose leaving removes a scored pair, with the family
  they left and the pairs removed by class.

## Counts
Distinct removed pairs: 72 unrelated, 6 related at an older level, 27 true.
Removed / present in the stage, per sample (unrelated; true): A119b 40 / 111; 23 / 1,385. HG002 7 / 22; 1 / 182.
WTC11 r1 17 / 19; 3 / 146. r2 15 / 24; 6 / 139. r3 8 / 13; 4 / 156. Testis 41 / 113; 23 / 1,722.

## What leaves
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

## Reading
- The gain is two things: the GOLGA family losing its two partner genes MTPAP and AC005154.5 (the two testis-rich
  samples), and one mixed family of unrelated genes dissolving on the three WTC11 replicates (HHLA1, the HERV-H
  LTR-associating gene, is among them; whether a shared repeat joins them was not checked here).
- The cost is mostly ONE gene: GOLGA2, a real GOLGA member, leaves in five of six samples and takes 18 of the 27 true
  pairs removed. Keeping GOLGA2 would remove most of the recall loss of rows 2170 / 2171.
- **Correction of rows 2171 / 2174 texts:** I wrote that the rule removes the NPIP - PKD1 and NBPF - NOTCH2NL pairs.
  It does not: no removed pair contains PKD1, NOTCH2NL or GCC2, and on the testis run 34 false pairs with PKD1 or
  NOTCH2NL remain after the rule. Those are the stage's unrelated pairs (true), not what the rule removes (wrong).
  Why they stay (no protein for the long gene, or a 0.97 tie to a family member) was not checked.
