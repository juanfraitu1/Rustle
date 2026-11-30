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

Registered, not run.
