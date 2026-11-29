# PREREG: reads tied between a spliced and an unspliced family member (row 1995, 2026-11-28)

User: how to model spliced against unspliced family members; yes to the measurement proposed.
A read of a spliced gene and a read of its processed (intronless) copy carry the same joined exons; one aligns with introns,
the other in one piece. What can tell them apart: something in the read itself (clipping at one place and not the other,
mismatches), or evidence across reads (reads placed at one member alone).
Correction to my own proposal before running: a read counted as tied is within 10 `ms` of its best, and `ms` already holds
the aligned length and the mismatches. A flank that matches only one place, or a copy-specific variant, would mostly break
the tie. So little per-read evidence is expected among TIED reads by construction (row 1922 found none for exact ties);
the measurement says how little, and what the evidence across reads can do.

## Data and units
Reads with a known origin from the individual's own haplotypes: gorilla KB3781 and human HG002
(`r1785_truth_repair/{kb,hg}/reads.tsv`, alignments `r1775_eichler_baseline/mm.sel.bam`, `r1776_hg002_room/mm.sel.bam`;
families of the Compara truth only; a sample of reads). Units = decidable reads with, within 10 `ms` of the best record,
one SPLICED record (an N of >= 50 bp) and one UNSPLICED record at different loci. `bench/o2_truth/spliced_unspliced.py`.
Planted reads are not used: they are transcript sequence without flanks, so they cannot show flank evidence.
## Measured
Where the read truly comes from (spliced member / unspliced member); whether minimap2's primary is there; per-read
evidence (clipped bases differ by >= 10, NM differs by >= 2, `ms` differs at all) and whether it points to the origin;
across reads: the member with more reads placed alone (best `ms` there, no other locus within 10), ties to the primary.
## Claims
- **P1:** fewer than 20% of the units carry per-read evidence (clip or NM difference as above).
- **P2:** the default "it comes from the spliced member" is right for >= 0.80 of the units on both individuals.
- **P3:** "the member with more reads placed alone" is right for >= 0.90 and at least as often as the aligner's primary.
Prediction: P1 holds; P2 holds on both; P3 holds. If the units number under 50 on an individual its claims are reported, not judged.

## First run: the truth tables hold almost no units (KB3781 3, HG002 1), so nothing is judged
The tables cover reads on Compara coding families; processed copies are mostly not in them. All four units come from the
spliced member and the primary is there. Too few for any claim.
Size of the class genome-wide, from the score tables (primary and its best rival differ in spliced / unspliced):
KB3781 2,420,465 of 13.5 million molecules, but only 9,719 within 10 `ms` (0.07% of the molecules); OR6737 688,678 and
1,021 (0.02%); WTC11 r1 656,209 and 10,106 (0.39%); mouse heart 398,178 and 33,058 (1.9%). The primary is the spliced
record in 85-97% of the tied ones. So a spliced gene and its intronless copies are separated by the score for 98.5-99.9%
of the reads that reach both; the tied remainder is small in apes and human, larger in mouse.

## Second run, before looking: build the truth for the tied reads themselves
KB3781 (9,719 reads) and HG002 (its tied reads from the score table): the reads' sequences realigned with the command of
row 1775, origin by `neutral_truth.py score` with the repair of row 1785 (no cap), then the same measurement.
Claims P1-P3 as registered above, judged on an individual when it has >= 50 decidable units.

## Second run result (job 4520907; `units.tsv` and the join with the label table in the workspace)
Truth status of the tied reads: KB3781 9,719 = 7,050 tie (even against the animal's own haplotypes), 1,935 no near-perfect
hit, 610 decidable, 112 outside, 12 unlocatable; HG002 14,441 = 7,321 tie, 3,818 no near-perfect hit, 1,094 decidable,
1,068 outside, 1,140 unlocatable. So 51-73% of these reads cannot be decided by any per-read evidence at all.
Decidable units (tied within 10 `ms`, one spliced and one unspliced record at different loci):
| | KB3781 (607) | HG002 (1,070) |
|---|---|---|
| truly from the SPLICED member | 0.300 | 0.875 |
| truly from the UNSPLICED member | 0.700 | 0.122 |
| minimap2's primary is the origin | 0.982 | 0.919 |
| clip differs by >= 10 or NM by >= 2 | 0.354 | 0.826 |
| ... and the cleaner record is the origin | 60 of 215 | 650 of 884 |
| `ms` differs; the higher one is the origin | 269 of 294 | 882 of 1,002 |
- **P1 FAILS** (my prediction wrong): a third to four fifths of the units show a clip or NM difference, but it is no
  guide (right 28% and 74%). `ms`, where it differs, is right 88-91%: that is the primary.
- **P2 FAILS:** "it comes from the spliced member" is right 0.875 on HG002 and 0.300 on KB3781. The asymmetric default I
  proposed to the user is WRONG as a general rule.
- **P3 FAILS badly** (first computed inside the selected reads, a flaw of mine; redone with the placed-read counts of the
  whole library, KB3781 labels of row 1994): the member with more placed reads is the origin for 0.283 of the units, the
  primary for 0.982. Abundance points the wrong way.
- Why, KB3781: in 396 of 607 units ONLY the spliced member is an assembled locus; the unspliced member the read comes
  from has no model (414 units: origin and primary both unspliced; 182 both spliced; 11 origin unspliced, primary spliced).
Reading for the model: (1) the score separates the two kinds of member for 98.5-99.9% of the reads that reach both;
(2) of the tied rest most are undecidable per read; (3) where they are decidable the aligner's primary is right 92-98%
and neither a spliced prior nor abundance improves on it; (4) the unspliced member is often missing as a locus, so a
count-based sharing sends its reads to the spliced neighbour.

## Step 0 of the next part, before running (user: proceed): the unspliced members the assembler does not write
Not an admission rule yet. Rows 1919 / 1920 closed family-based single-exon rescue because the rescued models were rarely on
an annotated exon (13% against 56%); what is different here is the evidence: a read whose PRIMARY is unspliced while another
of its alignments is SPLICED through an intron of an assembled transcript. Such a read is spliced-mRNA sequence that the
genome holds in one piece at the primary's place: the signature of a processed copy, read off the reads themselves.
Size from the score tables (unspliced primary, spliced best rival): KB3781 45,255 reads (43,730 with the primary clearly
ahead), HG002 524,649, WTC11 r1 40,614, mouse heart 8,807.
`bench/o2_truth/processed_places.py`: those reads' primaries merged into places; a place carries the signature when >= 2 of
its reads have a spliced record with an intron of an assembled multi-exon transcript. Per place: reads, whether the main
assembly has a single-exon model there, or the place lies inside an exon of a spliced model, or nothing; and the annotation
(single-exon gene / pseudogene, exon of a spliced gene, nothing).
Reported, no bar: how many signature places have no model, how many reads they hold, and how often they are annotated,
beside the single-exon models the assembly already writes.
Prediction: most signature places lie inside an exon of a spliced model or already have a model; a few hundred per library
have none; about half of those are annotated.

## Step 0 result (job 4521437) and the class written down before the other libraries are opened
Places with >= 2 signature reads: KB3781 162, WTC11 r1 84, HG002 1,034, mouse heart 135. Of them the assembly has NO model
at 103 / 29 / 488 / 97 (64% / 35% / 47% / 72%; my prediction that most would already be covered was wrong), holding 1,907 /
161 / 5,509 / 3,937 reads; 28 / 13 / 203 / 63 of these places hold >= 5 reads.
Annotated as a single-exon gene, among places without a model:
| | no signature read | 1 signature read | >= 2 signature reads | the assembly's own single-exon models |
|---|---|---|---|---|
| KB3781 | 0.016 (3,170) | 0.233 (193) | 0.427 (103) | 0.383 (243) |
| WTC11 r1 | 0.029 (1,339) | 0.182 (77) | 0.483 (29) | 0.476 (456) |
| HG002 | 0.003 (20,443) | 0.039 (1,083) | 0.098 (488) | 0.214 (1,403) |
| mouse heart | 0.074 (474) | 0.459 (61) | 0.577 (97) | 0.707 (181) |
Any annotation at the place: 0.90 / 0.76 / 0.41 / 0.88 with >= 2 signature reads against 0.13 / 0.21 / 0.09 / 0.32 with none.
The signature separates by a factor 8 to 30. Further cuts (>= 5 reads, >= 3 signature reads, clear lead, length) move the
rate up on some libraries and down on others; none is taken.
Against rows 1919 / 1920: family membership gave 13% on an annotated exon; this signature gives 41-90%.
**Class, fixed:** a place where the merged unspliced primaries hold >= 2 reads that also align spliced through an intron of an
assembled transcript, and the assembly has no model. Judged on OR6737, WTC11 r2, mouse adrenal, mouse cortex:
- **G1:** annotated as a single-exon gene at least 5 times as often as the places with no signature read, on each.
- **G2:** at least 0.80 of the rate of the assembly's own single-exon models on at least 3 of the 4.
Prediction: G1 holds on all four; G2 holds on the gorilla and WTC11, fails on one mouse library.

## Confirmation result (job 4521495)
| library | no signature read | >= 2 signature reads, no model | the assembly's own single-exon models |
|---|---|---|---|
| gorilla OR6737 | 0.014 (4,108) | 0.429 (140 places, 2,211 reads); any annotation 0.936 | 0.284; 0.774 |
| WTC11 r2 | 0.037 (1,201) | 0.300 (20, 110); 0.700 | 0.505; 0.802 |
| mouse adrenal | 0.115 (445) | 0.589 (112, 4,801); 0.866 | 0.732; 0.923 |
| mouse cortex | 0.057 (790) | 0.510 (98, 2,320); 0.949 | 0.681; 0.931 |
- **G1 HOLDS on all four** (30, 8, 5.1 and 9 times the rate of places without a signature read).
- **G2 FAILS (2 of 4):** 1.51 of the own models' rate on OR6737 and 0.80 on adrenal; 0.59 on WTC11 r2 (20 places) and 0.75 on cortex.
The class is real and the signature separates; as single-exon GENES these places are annotated somewhat less often than the
models the assembler writes itself on human and mouse. Built as an opt-in only (`tools/processed_copies.py`,
`RUSTLE_PROCESSED_COPIES=1`).

## Check of the opt-in, before running
KB3781 through the label stage with and without it; fly through the whole `all`.
- **H1:** the tool writes the class of the bench (KB3781: the places counted above, give or take the ends rule), every model
  a valid single exon, none overlapping a model of the assembly on its strand by more than half.
- **H2:** KB3781: families with >= 2 copies that exist without the option still exist with it (as sets of loci or grown);
  how many of the new models join a family is REPORTED.
- **H3:** the labels of the loci that exist without the option change for at most 1% of them.
- **H4:** no warning, cargo test passes.

## Check of the opt-in, first run (job 4521508), and a flaw it exposed in my earlier family checks
- H1 holds (KB3781: 102 models, 1,894 reads, all single exons, none on a model of the assembly; fly: 5 models, all 5 at a
  true single-exon transcript). H3 holds (0 of 18,316 existing loci change label; the new models are labelled expressed 95,
  homology_only 7). H4 holds (no warning; cargo test 1,591 passed).
- **H2 said nothing: 0 of 102 new models appear in the family table at all.** The families stage reads
  `PREFIX.families.gtf`, a file the assembler writes, not `PREFIX.gtf`; nothing added after the assembly reaches it.
- **Consequence for earlier rows (stated to the user):** the "families identical" results of rows 1990 (one-read chains),
  1992 (ends), 1993 (second models) and 1994 were true and EMPTY: those additions never entered the families stage. The
  LABEL results of those rows are real (the label stage reads `PREFIX.multicopy.gtf`, which is built from `PREFIX.gtf`).
Repair for this option only: its models are also appended to `PREFIX.families.gtf`. Second run registered with the same
claims; H2 now says something.

## Check of the opt-in, second run (job 4521730; the models also go to `PREFIX.families.gtf`)
KB3781: 102 models, 1,894 reads. Families with >= 2 copies 260 -> 268; all 260 of the run without the option are unchanged
(257) or grown (3); 8 new families; copies 724 -> 743. **11 of the 102 new models join a family**; the other 91 are not
linked to any locus by the families stage. Labels: 0 of 18,316 existing loci change; new models expressed 95, homology_only 7.
No warning; cargo test 1,591 passed. **H1-H4 hold.**
Open: the families stage links a processed copy to its spliced parent for only 11 of 102, although each of these models
exists BECAUSE its reads also align spliced at an assembled locus; that read-given link (copy -> parent locus) is not used.
State: opt-in `RUSTLE_PROCESSED_COPIES=1`, default off (user's call). The one-read chains and second models still do not
enter `PREFIX.families.gtf`.

## The read-given parent link as a family edge, before running (user: do this, then the families input)
Each processed-copy model exists because >= 2 of its reads also align spliced through an intron of an assembled transcript.
The gene that intron belongs to is the copy's PARENT, named by the reads. Built without touching the family tables the
other stages and binaries read (`PREFIX.fam.copies.tsv` pairs row by row with `PREFIX.fam.copies.fa`):
- `tools/processed_copies.py` writes `processed_parent` and `parent_reads` on each model (the gene most of its signature reads name);
- `tools/processed_links.py` writes `PREFIX.fam.links.tsv` (copy, parent, the family of each from the families stage) and
  `PREFIX.fam.linked.tsv` = the families of the families stage JOINED through these links (a union; no family is split).
Check on KB3781 (102 models) and mouse heart:
- **K1:** a parent is named for >= 95% of the models.
- **K2 (the link is homology, checked without the reads):** the copy's genome sequence aligns to the parent's spliced
  transcript over >= 50% of the copy at >= 0.85 identity for >= 90% of the links (minimap2 asm20).
- **K3:** on KB3781 the processed copies that share a linked family with another locus rise from 11 to >= 90 of 102, and
  every family of the families stage is contained whole in one linked family.
Prediction: K1, K2 and K3 hold.

## Result of the link step (job 4521895; `k2.py` in the workspace)
| | KB3781 | mouse heart |
|---|---|---|
| models; with a parent named | 103; 103 | 97; 97 |
| sharing a linked family with another locus | 103 (11 through the families stage alone) | 97 |
| families of the stage contained whole in one linked family | 268 of 268 | all |
| families of the stage joined to each other by a link | 0 | 0 |
| copy alone and parent alone before the link | 88 | 84 |
| copy aligns to the parent's transcript at all | 96 | 93 |
| ... over >= 50% of the copy at >= 0.85 identity (K2) | 50 (0.485) | 80 (0.825) |
| share of the copy aligned, quartiles; identity, quartiles | 0.36 / 0.55 / 0.89; 0.900 / 0.931 / 0.972 | 0.95 / 1.00 / 1.00; 0.956 / 0.993 / 0.997 |
- **K1 HOLDS** (every model names a parent). **K3 HOLDS** (all copies in a linked family; no family split or merged).
- **K2 FAILS** (bar 0.90): on mouse heart the copies are clean processed copies of their parent (whole copy aligned, 0.99
  identity) and 0.825 pass; on KB3781 half of the copies align to the parent over less than 55% of their length at a median
  0.93 identity. Post hoc, a looser test (identity >= 0.85 over >= 200 bp) is met by 0.845 / 0.938: the relation is real
  homology for most, but on the gorilla many of these places are diverged or partial relatives, not clean processed copies
  of that transcript. The name "processed copy" fits mouse better than gorilla; "a place reads share with a spliced gene"
  is what the signature guarantees.
Wired: with `RUSTLE_PROCESSED_COPIES=1` the families stage also writes `PREFIX.fam.links.tsv` and `PREFIX.fam.linked.tsv`.

## Renamed 2026-11-29 (user): "processed copy" -> "unspliced relative"
The text above keeps the names in use when it was written. Today's names: `RUSTLE_UNSPLICED_RELATIVES=1`; tags
`unspliced_relative "1"`, `relative_of "GENE"`, `relative_reads`; model ids `UR_`; `tools/unspliced_relatives.py`,
`tools/relative_links.py`; columns of `PREFIX.fam.links.tsv`: relative, spliced_gene, relative_family, gene_family; member
kinds in `PREFIX.fam.linked.tsv`: family, spliced_gene, unspliced_relative. `RUSTLE_PROCESSED_COPIES` is refused with a message.
Reason: the sequence check (mouse heart 0.83, KB3781 0.49) says clean processed copies on mouse, diverged or partial
relatives on the gorilla; the reads guarantee only a relative of a spliced gene.
Check (job 4522490, mouse heart to the families stage): 97 models, all with `relative_of`, no old tag left, 97 links, the
old name refused; cargo test 1,591 passed.
A fault of mine on the way, caught by that check before any commit: I first named the driver function `stage_relatives`
and its log `PREFIX.relatives.log`; the driver already has an older stage and log of those names, the older function ran
and the assemble stage failed (one cargo test failed). Mine are `stage_unspliced_relatives` and
`PREFIX.unspliced_relatives.log`; the older stage is untouched.
