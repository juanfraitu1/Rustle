# PREREG row 1999: what do near-tied reads tie between?

2026-11-30. Workspace `r1999_tied_places`. Script `bench/o2_truth/tied_places.py`. Written before any count was made.

## Question (user, about the advisor's reading)

The advisor reads the Eichler lab's 10-point filter (Guitart 2024) as two general facts:

1. the right copy is the one whose alignment leads the others by 10 (AS or `ms`);
2. the alignments that tie are all copies of one multi-copy gene family.

The user thinks the filter is a heuristic for the paper's own case. Part 1 is measured (rows 1786, 1954, 1972, 1974); this
row counts part 2, which was never counted directly.

## Data (cached, nothing is re-aligned or re-assembled)

Tie tables of the `o2` stage (`tools/tie_table.py`: reads with a rival within 10 `ms`, one row per read and assembled locus,
`outside` = an alignment on no assembled locus):

| sample | tie table | assembly | families | annotation |
|---|---|---|---|---|
| HG002 on CHM13 | `r1949_assign_two_questions/hg.ties.tsv.gz` | `r1931_hg002_sequences/hg/g.multicopy.gtf` | `g.o2.copies.tsv` + `g.fam.copies.tsv` there | CAT / Liftoff table |
| WTC11 on CHM13 | `r1996_families_additions/wtc2.off/x.o2.ties.tsv.gz` | `x.multicopy.gtf` there | `x.o2.copies.tsv` + `x.fam.copies.tsv` | same |
| KB3781 gorilla | `r1996_families_additions/kb.off/x.o2.ties.tsv.gz` | `x.multicopy.gtf` there | same pair | RefSeq GFF |
| OR6737 gorilla | `advisor_ready_2026-11-25/or6737/g.o2.ties.tsv.gz` | `r1920_mono_from_primaries/real_or/g.multicopy.gtf` | `g.o2.copies.tsv` + `g.fam.copies.tsv` | RefSeq GFF |

All four were used before (reuse, said).

## Classes, per read

- **one locus**: every tied alignment falls on the same assembled locus (the read does not tie between two copies).
- **outside**: a tied alignment falls on no assembled locus.
- **one family**: two or more loci, all in one family of the run.
- **loci, not one family**: two or more loci, not all in one family of the run.

For the last two also the annotation of each locus (annotated gene with the largest overlap over union of spans): coding,
pseudogene (processed / unprocessed where the annotation says), lncRNA, other RNA gene, no annotated gene.

Band: within 10 `ms` (the table's). Beside it: exact ties (rows with gap 0, reads with two or more such rows).

## Claims

- **T1 (the advisor's part 2)**: in every sample >= 95% of near-tied reads tie between loci of one family of the run.
  My prediction: FAILS.
- **T2**: in every sample >= 10% of near-tied reads do not tie between two assembled loci at all (one locus + outside).
  My prediction: holds.
- **T3**: of the reads tied between two or more loci, >= 20% have a pseudogene or an unannotated locus among the places
  (not gene copy against gene copy), in every sample. My prediction: holds.

## Limits (known before the run)

- "Family of the run" is the pipeline's call (gated, conservative): a locus pair outside it can still be two real copies.
  The annotation breakdown is the view that does not depend on it.
- The annotation is assigned to an assembled locus by span overlap, any strand; a locus spanning two genes gets one label.
- `outside` mixes alignments on unassembled copies with alignments on non-genic sequence; it is not split here.
- A tie between two loci within 10 `ms` is by construction a tie between two near-identical sequences over the read; the
  count says what those sequences are, not whether the read is placed right (that is part 1).
- No coverage, tissue or family breakdown.

## Current state

Run (job 4524228, 36 s). Outputs `r1999_tied_places/{hg,wtc,kb,or}.txt`.

## Outcome

Near-tied reads (rival within 10 `ms`), share of reads:

| class | HG002 | WTC11 | KB3781 | OR6737 |
|---|---|---|---|---|
| reads | 198,768 | 33,189 | 53,713 | 16,275 |
| one locus | 1.0% | 0.0% | 0.1% | 0.8% |
| a place outside any assembled locus | 31.0% | 23.5% | 33.7% | 22.2% |
| loci of one family of the run | 35.3% | 22.6% | 52.4% | 63.9% |
| loci, not one family | 32.7% | 53.9% | 13.7% | 13.1% |

Reads tied between two or more loci, by annotation of the loci:

| | HG002 | WTC11 | KB3781 | OR6737 |
|---|---|---|---|---|
| all loci on coding genes | 53.9% | 21.1% | 93.1% | 83.9% |
| a pseudogene among them | 28.9% | 73.2% | 4.4% | 7.9% |
| an unannotated locus (no pseudogene) | 5.9% | 0.8% | 1.2% | 3.2% |
| other (lncRNA, small RNA genes) | 11.3% | 4.9% | 1.2% | 5.0% |

Exact ties only (gap 0): one family 36.9 / 36.7 / 64.6 / 74.9%, outside 27.6 / 14.4 / 30.5 / 12.0%.

- **T1 FAILS** in all four samples (bar 95%; 23-64%). Predicted.
- **T2 HOLDS** (23-34% do not tie between two assembled loci). Predicted.
- **T3 FAILS**: holds on the two human samples (34.8%, 74.0%), not on the gorillas (5.6%, 11.1%). My prediction was wrong.
  Not tested: whether the gorilla figure is low because RefSeq names few pseudogenes (CAT names 15,000 on CHM13).
- WTC11: 62.5% of its multi-locus ties are a coding gene against a processed pseudogene.
- What may be said: a near tie is not by itself a tie between copies of one gene family; that describes a quarter to two
  thirds of near-tied reads depending on the sample. Not shown: that the other ties are errors (a gene and its pseudogene
  are related sequence too), nor what the `outside` places are.
