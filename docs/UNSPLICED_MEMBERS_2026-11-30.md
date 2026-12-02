# Unspliced members of gene families (2026-11-30, register 2008, 2009, 2013)

## Current state
Default since 2026-11-30 (user). Stage `families` now also writes, for every run, which unspliced loci are intronless
copies of a spliced gene and a second family table in which they sit in that gene's family. The tables the stage wrote
before are unchanged. `RUSTLE_UNSPLICED_MEMBERS=0` turns it off. Nothing downstream reads the new tables yet (open).

## Why
The families stage aligns locus spans. A processed pseudogene or retrogene meets its spliced parent exon by exon, with
the parent's introns between, so the two rarely end up in one family: of the annotated related single-exon / spliced
pairs, 0.04 (A119b) to 0.11 (WTC11 r2) shared a family.

## The rule (`tools/unspliced_members.py`)
- A locus whose transcripts are all single-exon is aligned (`minimap2 -x asm20 -c -N 50`) to the joined exons of the
  most-reads transcript of every spliced locus.
- It becomes a member when one alignment runs across >= 2 exon junctions with the intron absent (no insertion or
  deletion >= 10 bases within 15 bases of the junction), at identity >= 0.80, and the two loci do not overlap.
- Each unspliced locus joins ONE spliced locus (most junctions, then identity) as a leaf, so two families are never merged.
- A locus the stage had in another family of >= 2 loci moves to its spliced gene's family (user, 2026-11-30).

## Products
| file | content |
|---|---|
| `PREFIX.fam.unspliced.tsv` | one row per joined unspliced locus: place, spliced locus, junctions, identity, family, `joined` / `moved`, `from_family` |
| `PREFIX.fam.mingled.tsv` | family, member, kind (`family_copy`, `spliced_locus`, `unspliced_member`), `families_stage_id`; new families are named `UM_<spliced locus>` |
| `PREFIX.fam.unspliced.d/` | the loci table and the alignments, kept |
| `PREFIX.fam.unspliced.log` | the one-line count |

`PREFIX.fam.copies.tsv` still pairs row by row with `PREFIX.fam.copies.fa` (byte-identical on WTC11 r2). The step runs
twice per `families` call (once in the `famreps` pass). WTC11 r2: 148 of 541 unspliced loci joined 125 spliced loci, 21
moved; families of >= 2 loci 176 in the stage table, 280 in the mingled table.

## Evidence
Row 2008, against the pseudogene-parent truth (CHM13 samples), A119b / WTC11 r1 / WTC11 r2. BOTH BARS FAILED as registered:

| | A119b | WTC11 r1 | WTC11 r2 | bar |
|---|---|---|---|---|
| attachments | 256 | 119 | 148 | |
| judged related | 0.597 | 0.697 | 0.738 | 0.80 |
| the same, pseudogenes with no parent in the truth set aside (post hoc) | 0.80 | 0.89 | 0.91 | |
| related pairs reached (before: 0.039 / 0.080 / 0.111) | 0.382 | 0.954 | 0.991 | 0.50 on A119b |

Row 2009: a containment edge beside it adds nothing (precision down, A119b reach 0.382 -> 0.393); a more sensitive
alignment preset lifts A119b reach only to 0.42. One junction instead of two adds 648 attachments on nothing annotated.

Row 2013, the check for the default (`bench/o2_truth/retro_judge.py`): each joined locus is aligned to every spliced
annotated transcript; RIGHT = the gene of its spliced locus is the best-scoring gene or within 0.98 of it. All three
claims held (bar 0.80):

| sample | used for the rule | right |
|---|---|---|
| A119b | yes | 210 of 242 (0.868) |
| WTC11 r1 | yes | 114 of 118 (0.966) |
| WTC11 r2 | yes | 145 of 146 (0.993) |
| HG002 on its own paternal genome | no | 49 of 51 (0.961) |
| HG002 on CHM13 | no | 109 of 112 (0.973) |
| OR6737 (orangutan) | no | 112 of 122 (0.918) |
| KB3781 (gorilla) | no | 36 of 39 (0.923) |

Pseudogenes with no parent in the truth: 126 of 138 right (0.913, the three rule samples pooled). Moved loci: 87 of 89, and 7 of 7 on HG002's own genome.

## Limits
- The judge uses the same kind of evidence as the rule (sequence alignment). It tests the CHOICE of gene, not that the
  locus is transcribed as a copy of it.
- A119b is the weakest sample, in reach (0.38) and in the judge (0.868).
- Small counts: KB3781 39, HG002 on its own genome 51. That run has no SD table, so its family table is not comparable.
- Not explained: 55 loci join on HG002's own genome against 112 on CHM13.

## Open (user)
Whether `assign`, `o2` and the family scoring should read `PREFIX.fam.mingled.tsv`. A driver test for the switch.

Pre-registrations: `PREREG_retro_edges_2026-11-30.md`, `PREREG_containment_edges_2026-11-30.md`,
`PREREG_unspliced_members_judge_2026-11-30.md`. Workspaces `r2008_retro_edges`, `r2009_containment_edges`,
`r2013_unspliced_members_judge`.
