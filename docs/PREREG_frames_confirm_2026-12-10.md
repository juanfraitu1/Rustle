# Row 2321: annotated reading frames under today's link rule, confirmation on gorilla and mouse

Registered 2026-12-10, before any run (user goal 2026-12-10). Rows 2301 / 2302 found post hoc, on six human samples,
that annotated frames raise the gene family's recall when the proteins are linked by today's rule. This row tests
that on samples those rows did not use. Script `bench/denovo_eval/frames_confirm.py` (self-test), workspace
`r2321_frames_confirm` (snapshot of the WORKING COPY, not HEAD). Read: rows 2301-2303, 2240, the status section of
`docs/PROTEIN_AND_RNA_FAMILIES.md`. `protein_families.py`, `transcript_proteins.py`, `silent_copies.py`,
`graph_compare.py` and the advisor page are not edited.

## Arms, fixed
- iso (today's default): stage `proteins` without `--gff` (open frames of 100 amino acids, exact alignment, similar
  positions 50, MCL 2.0, score floor 80).
- cand (the candidate): `proteins --gff ANNOTATION` with `RUSTLE_PROTEINS_OPEN_ALL=1` and `PF_ALIGN=sw` (same link
  rule as iso; frames from the annotation, then siblings, then open frames).
- drv (described, not judged): `proteins --gff ANNOTATION` as the driver runs it today (blastp, rule before
  2026-12-09, open frames for family transcripts only).

## Samples and annotations (stated before the run)
The seven of row 2240's thirteen samples that rows 2301 / 2302 did not use. The goal names "gorilla and orangutan
samples": there is no orangutan among the thirteen; `or` is OR6737, gorilla testis. So three gorilla, four mouse.
| genome | annotation file | release | coding lines |
|---|---|---|---|
| gorilla (mGorGor1 v2.0) | `~/data/denovo_eval/GGO_genomic.gff` | NCBI RefSeq GCF_029281585.2, annotation of 2024-02-27 | 1,022,353 |
| mouse (GRCm39) | workspace `genomes/MMU/gencode.vM27.gtf` | GENCODE M27 (Ensembl 104), 2021-03-04 | 528,004 |
Both on Fritz, chromosome names as in the genome; nothing is downloaded. The mouse file is a GTF; if the stage does
not read it, it is converted to GFF3 with gffread (a format change only, said in the outcome).
| sample | transcripts | with an exon on annotated coding sequence (same strand) |
|---|---|---|
| GGO (gorilla testis, uniform run) | 72,204 | 65,234 |
| or (OR6737, gorilla testis) | 71,939 | 66,475 |
| kb (KB3781, gorilla fibroblast) | 63,152 | 57,364 |
| testis (mouse) | 32,261 | 20,158 |
| adrenal (mouse) | 27,235 | 25,660 |
| cortex (mouse) | 34,141 | 32,362 |
| heart (mouse) | 24,708 | 23,364 |
Known before the run: the scorer maps genes with the same annotation files (gorilla RefSeq, mouse GENCODE), so the
annotation is not independent of the truth's gene models; the truth pairs are Ensembl's paralogues.

## Bars for cand against iso (same as row 2302)
- P1: recall at least +0.010 on at least two thirds of the samples that ran, and lower on none.
- P2: unrelated false pairs (row 2290's count) at most 1.10 x on every sample.
- P3: largest family at most 1.10 x on every sample.
Fewer than four samples run: P1 fails as not measurable. A sample whose arm fails to run is reported and left out.

## Stated per sample
Truth pairs found, gained, lost; protein units under 100 amino acids. Gained pairs by cause, rules fixed here:
a gene had no protein in iso and its cand protein is under 100 amino acids = "protein under 100 amino acids"; no
protein in iso, cand protein of 100 or more; both had proteins and one differs = "another frame than the open frame
(includes a neighbour's)"; same proteins = other. Lost pairs by where they break: frame (a gene has no protein in
cand); link (proteins differ and no pair of the two genes' cand proteins passes 50 % similar positions over 35 % of
the longer); clustering (a pair passes, or the proteins are the same, and they are apart after MCL).
Limit: genes are tied to proteins through the scorer's exon overlap, one protein per unit.

## Check
iso on each sample against row 2240's stored table (`r2240_score_floor/SAMPLE.sim80.*`): truth pairs found, and the
pairs in one and not the other. More than five differing pairs on any sample: traced.

## If the bars hold
A patch is prepared, NOT applied: `pf_align` in `tools/rustle_pipeline.sh` gives the exact alignment with `--gff`
too (`PF_ALIGN=blastp` keeps the old behaviour), driver test, ENV_SWITCHES regenerated, tables without `--gff`
byte-identical, SIRV checked. The default waits for the user. P2 or P3 fails: closed, no patch. Only P1 fails:
reported, no patch.

## My predictions
P1 HOLDS on gorilla (+0.01 to +0.03) and is the risk on mouse (testis has many unannotated transcripts; GENCODE
proteins under 100 amino acids are fewer): 5 of 7 up, none lower, so P1 holds narrowly. P2 and P3 HOLD. Lost pairs
are few (under 30 per sample) and mostly clustering. iso differs from row 2240's stored tables by a few pairs.

## Cost
Estimate 1.8 node-hours (21 stage runs, three at a time, then scoring); the job is limited to 3.5 hours (twice).

## Outcome
