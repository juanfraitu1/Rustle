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
Run 2026-12-10 (workspace `r2321_frames_confirm`, job 4595700; about 0.7 node-hours against 1.8 estimated; all 21
stage runs finished, the mouse GTF was read without conversion).

### Current state
**P1 HOLDS (7 of 7 samples, lower on none). P2 FAILS (mouse testis 1.47 x). P3 HOLDS.** By the rule registered
above, a failed P2 closes the row: NO patch is prepared and no default changes.

| sample | recall open frames > candidate | truth pairs found (gained / lost) | unrelated false pairs | largest family | protein units under 100 aa |
|---|---|---|---|---|---|
| GGO | 0.854 > 0.869 | 1,183 > 1,203 (28 / 8) | 12,452 > 12,364 | 539 > 535 | 0 > 797 |
| or | 0.763 > 0.791 | 657 > 681 (28 / 4) | 10,087 > 10,249 | 495 > 491 | 0 > 670 |
| kb | 0.837 > 0.862 | 401 > 413 (14 / 2) | 8,102 > 8,208 | 458 > 458 | 0 > 538 |
| testis | 0.702 > 0.729 | 8,445 > 8,766 (321 / 0) | 8,401 > 12,363 (1.47 x) | 658 > 665 | 0 > 891 |
| adrenal | 0.889 > 0.915 | 1,508 > 1,552 (44 / 0) | 36,767 > 38,055 (1.04 x) | 390 > 413 | 0 > 408 |
| cortex | 0.932 > 0.968 | 1,578 > 1,639 (61 / 0) | 45,847 > 46,799 (1.02 x) | 441 > 461 | 0 > 376 |
| heart | 0.857 > 0.916 | 1,296 > 1,386 (90 / 0) | 36,987 > 38,535 (1.04 x) | 402 > 418 | 0 > 363 |

Gained pairs by cause (586 over the seven samples): protein under 100 amino acids 431; no protein before, annotated
protein of 100 or more 78; another frame than the open frame 43; same proteins 34 (testis only).
Lost pairs (14, gorilla only): all at the link (the annotated proteins of the two genes do not pass the link rule
where the open frames did; LOC zinc-finger genes, ZNF487-ZNF778); none at the frame, none at clustering.

Gained pairs by cause, per sample (`r2321_frames_confirm/SAMPLE.why.txt`):
| sample | gained | protein under 100 aa | no protein before, annotated protein of 100 or more | another frame than the open frame (includes a neighbour's) | other: same proteins |
|---|---|---|---|---|---|
| GGO | 28 | 26 | 0 | 2 | 0 |
| or | 28 | 26 | 0 | 2 | 0 |
| kb | 14 | 12 | 0 | 2 | 0 |
| testis | 321 | 219 | 44 | 24 | 34 |
| adrenal | 44 | 32 | 0 | 12 | 0 |
| cortex | 61 | 31 | 29 | 1 | 0 |
| heart | 90 | 85 | 5 | 0 | 0 |

Lost pairs by where they break, per sample:
| sample | lost | frame | link | clustering | pairs |
|---|---|---|---|---|---|
| GGO | 8 | 0 | 8 | 0 | LOC101126415 with LOC101128712, LOC101130877, ZNF440; LOC101136480, LOC115933250, LOC115933349 with LOC129527569; two more in `GGO.why.txt` |
| or | 4 | 0 | 4 | 0 | LOC101126415 with LOC101128712, LOC101130877, ZNF440; ZNF487-ZNF778 |
| kb | 2 | 0 | 2 | 0 | LOC101134607-LOC109023068; ZNF487-ZNF778 |
| testis, adrenal, cortex, heart | 0 | 0 | 0 | 0 | |

Described, not judged, `--gff` as the driver runs it today (blastp, old rule): recall lower than open frames on
three samples (GGO 0.848, or 0.748, testis 0.696), unrelated pairs 0.15 to 0.93 x. The same picture as on human.

Check against row 2240's stored tables: the open-frame arm finds the same number of truth pairs on all seven; the
pairs are identical on six and differ by 2 on GGO (under the five that call for tracing). On the three gorilla
samples the table has a different number of rows (GGO 18,330 v 17,718; or 16,859 v 16,931; kb 14,304 v 14,374), on
the four mouse samples the same number.

### The failed bar, described (nothing changed after looking)
Mouse testis gains 3,962 unrelated pairs. By the scorer's name classes they are zinc-finger genes: Zfp pairs 1,066 >
2,158 and Gm / Zfp pairs 319 > 1,756 (5,535 new false pairs before the recount, 144 gone; the top genes each gain
128). With annotated frames more zinc-finger genes get a protein and join one large zinc-finger family; the truth
does not list those pairs as related. Whether they are relatives the truth lacks is not checked.

### In plain words
- Do annotated frames help outside human? Yes, on every sample: +0.015 to +0.059 recall, 14 to 321 pairs more.
- From what? Three quarters of the gain are proteins shorter than 100 amino acids, which open frames cannot call.
- At what cost? None on six samples. On mouse testis the unrelated pairs rise by half, in the zinc-finger genes, and
  that fails the registered bar.
- What is still missed afterwards: 0.03 to 0.27 of the truth pairs (cortex 54 of 1,693; testis 3,264 of 12,030; or
  180 of 861). Their causes are not classed outside level A.

### Three sentences for the advisor page (not put on the page by this row)
With an annotation, reading frames taken from it find 1 to 6 % more of the related gene pairs than open frames alone,
on human, gorilla and mouse, mostly through proteins shorter than 100 amino acids. On one mouse sample this also
adds many zinc-finger pairs the truth does not list, so it failed its pre-set bar and is not a default. Without an
annotation nothing changes.

### Predictions
P1 holds narrowly (5 of 7): right verdict, wrong size (7 of 7; mouse gains most). P2 holds: WRONG (testis). P3
holds: right. Lost pairs few and mostly clustering: few is right (14), the place is WRONG (all at the link). The
open-frame arm differs from row 2240 by a few pairs: right (2 pairs on one sample).

### Recommendation
Closed as registered: no patch, `--gff` keeps its behaviour, no default changed. What remains true and usable: with
an annotation, `PF_ALIGN=sw RUSTLE_PROTEINS_OPEN_ALL=1` is the better opt-in setting on thirteen samples but one,
and the driver's `--gff` path still links by the rule before 2026-12-09 (stated in the status section). Reopening
would need a new row with a treatment of the zinc-finger family stated beforehand; that is the user's call.

### Post hoc check: are the mouse testis zinc-finger pairs relatives the truth lacks? (user 2026-12-10)
Criterion written and pushed BEFORE computing; it changes no verdict of this row (P2 stays failed, the row closed).
Known: "unrelated" already excludes every pair Ensembl lists as paralogues at any level, so Ensembl cannot answer.
Evidence independent of the link rule: the C2H2 zinc-finger motif (C-x(2,4)-C-x(12)-H-x(3,5)-H) counted in each
gene's longest GENCODE M27 protein; a gene with three or more motifs is a C2H2 zinc-finger gene.
- Z1: of the unrelated pairs the candidate adds on mouse testis (scorer's flag 0, in cand and not in iso), at least
  0.80 join two C2H2 zinc-finger genes. Holds: the rise is one domain superfamily that the truth does not list.
- Z2, stated beside it: unrelated pairs with the C2H2-with-C2H2 pairs set aside, cand against iso, on all four mouse
  samples (is the rest within 1.10 x).
Limits: a motif count is not a phylogeny; sharing the zinc-finger domain makes two genes members of one superfamily,
it does not show they are close relatives.

Result (`r2321_frames_confirm/zf.py`, self-check on a known finger sequence; 648 of 22,468 mouse genes with a protein
are C2H2 zinc-finger genes by the motif count):
| sample | new unrelated pairs | both genes C2H2 | one gene | neither | unrelated without C2H2-with-C2H2 pairs, iso > cand |
|---|---|---|---|---|---|
| testis | 4,088 | 2,852 (0.698) | 955 | 281 | 6,327 > 7,508 (1.187 x) |
| adrenal | 1,566 | 970 (0.619) | 315 | 281 | 9,421 > 10,004 (1.062 x) |
| cortex | 1,581 | 1,119 (0.708) | 47 | 415 | 11,452 > 11,869 (1.036 x) |
| heart | 1,844 | 1,451 (0.787) | 80 | 313 | 9,157 > 9,523 (1.040 x) |
- Z1 FAILS: 0.698 of the new unrelated pairs on mouse testis join two C2H2 zinc-finger genes, under the 0.80 stated.
- Z2: with those pairs set aside mouse testis is still at 1.187 x, over 1.10; the other three are within it.
So the zinc-finger superfamily explains most of the rise, not all of it: 955 new pairs tie a zinc-finger gene to a
gene with fewer than three motifs, and 281 tie two genes with none. The failed bar is NOT only a limit of the truth.
Not examined: what the 955 and the 281 are (the 955 may be zinc-finger genes with one or two motifs or short
predicted genes; that is a guess).

What the other pairs are (user 2026-12-10; description only, `r2321_frames_confirm/zf2.py`, no criterion, no verdict):
- The 955 pairs with one C2H2 gene run through only ELEVEN other genes, all annotated protein-coding, proteins of 64
  to 405 amino acids (median 104). Eight of them (692 pairs: 1700020N01Rik, Gm10037, Gm14288, Gm14327, Gm14440,
  Zfp968-ps, B230307C23Rik, Zfp993) carry the KRAB box at the start of the protein (read by eye: `DV...F[TS].EEW`
  followed by `LY..VM.E.Y`), with no finger or two: they are KRAB zinc-finger genes cut short, most in the
  zinc-finger cluster at chr2:175-177 Mb. Each ties to 65-118 full zinc-finger genes through the shared KRAB box.
  The other three (263 pairs: 2210418O10Rik, Gm14296, D130040H23Rik; the first two in the same chr2 cluster) have a
  repeated sequence without the canonical motif; what they are is not established.
- The 281 pairs with no C2H2 gene run through 194 genes and are mixed: predicted gene with predicted gene 95 (among
  them two chrY copies, Gm28079 / Gm33815, 48 pairs each), serine proteases (Klk / Tmprss / F10) 24, thymosin beta
  8, beta-defensins 7, Rab7 in 29 pairs.
- So of the 4,088 new unrelated pairs on mouse testis, 2,852 + 692 = 3,544 (0.87) are inside the KRAB zinc-finger
  superfamily by a domain read (fingers or the KRAB box); 263 more are in the same chromosome cluster, unexplained;
  281 are a mix of small real families the truth does not list and pairs not examined. This is a reading after the
  fact: the registered criterion (Z1, fingers only) failed, and nothing here changes a verdict.
