# Protein and RNA: the reading frame of a copy, a protein per transcript, and the two family rules compared

## Current state
(2026-12-05) Closed for now; nothing here is a default. One session, 2026-12-04 to 12-05, four register rows
(2117, 2120, 2123, 2125) and three descriptions. What stands:
- **Continuity works as bookkeeping.** `tools/transcript_proteins.py` (driver stage `proteins`, opt-in) writes the
  coding region of every transcript as CDS lines under its own id, the protein under the same id, and
  `frame_source` (annotated / sibling / open_frame / none). About a minute per species.
- **It is not a label and not a family rule.** An open frame does not separate coding copies from pseudogenes
  (row 2120); a full-length protein per protein-supported copy is not delivered for a long gene (row 2123).
- **The protein family rule and the RNA family rule find different families, and the difference is age**
  (row 2125): pairs joined only by the protein rule do not align as DNA (0.935); RNA families the protein rule
  cannot see are copies without a coding gene (0.83 of their protein-less loci).
- Page for the advisor: artifact "Protein rule or RNA rule", https://claude.ai/artifact/BKjWGN4jc7ua5Gzue1sLsW
  (private to the user; source `bench/pan_graph/protein_rna_page.html`).

## The question
The advisor doubts that most groups find multi-copy families with proteins and asked how CAT works; the user then
asked whether proteins could be one more layer of Rustle, proposed a codon graph with the 64 x 21 translation
matrix, asked for an easy continuity between RNA and protein, and last for a page that argues the RNA-based
definition from numbers. The earlier protein layers stay closed: rows 1589, 1590 (protein edges), 1480 (protein
merge), miniprot member recovery, 1442 (CDS seeds).

## What others do (checked 2026-12-04; CAT README, Yoo 2025 Supplementary Note VIII pp. 65-70, Makova 2024 Methods)
- CAT places genes by DNA: transMap through the Cactus alignment, a paralog filter on alignment score, Liftoff for
  genes placed in another neighbourhood. Protein is optional inside CAT (exonerate hints, a miniprot mode). The
  T2T ape run: `--augustus --augustus-pb --liftoff --miniprot`, projecting GENCODEv35 from CHM13.
- The multi-copy FAMILIES of the same papers are defined on protein: all-against-all blastp of the longest
  protein per gene, 50 % identity (Makova: over 35 % of the length), transitive closure.
- Not checked: the CAT source of the Liftoff and miniprot modes; the Nature main-text Methods.

## Tools (all in the repository)
| file | does | needs |
|---|---|---|
| `bench/pan_graph/codon_graph.py` | reading frame of each member of a family graph in the frame of its nearest coding member; classes through T; `--pairwise` takes the shared positions from minimap2 locus against locus; `score TAG` pools one species | a graph of `family_splicing.py`, `copy_age.py` output |
| `tools/transcript_proteins.py` | CDS lines + protein + `frame_source` per transcript | orfanage, miniprot, gffread, pysam |
| `tools/rustle_pipeline.sh proteins` | the same as a driver stage -> `PREFIX.proteins.{gtf,faa,tsv}` | `--bam --fasta --gff`, `PREFIX.fam.clusters.tsv` |
| `bench/pan_graph/yoo_proteins.py` | best protein per copy of Yoo Table VIII.38 | the tool's output for PTR, PPA, GGO |
| `bench/pan_graph/protein_families.py` | Yoo's blastp rule on our proteins, against the RNA families | blastp |
| `bench/pan_graph/rule_ages.py` | DNA identity of member pairs by group | minimap2, pysam |

ORFanage 1.2.0 is not in `pixi.toml`: `pixi global install -c conda-forge -c bioconda orfanage` puts it in
`~/.pixi/bin`. blastp is in the `bench` environment, miniprot and gffread in `default`, minimap2 in `graph`.
pysam is in `default` only: put `default/bin` FIRST on PATH (the first job of row 2125 died on this).

```
export PATH=$HOME/.pixi/bin:$HOME/Rustle/.pixi/envs/default/bin:$HOME/Rustle/.pixi/envs/bench/bin:$PATH
python3 tools/transcript_proteins.py --gtf RUN.gtf --clusters RUN.fam.clusters.tsv --genome G.fa \
        --annotation ANNOT.gff3[.gz] --out OUT --threads 72            # OUT.gtf OUT.faa OUT.tsv
python3 bench/pan_graph/protein_families.py OUT PF 72                  # PF.{all,no_open}.tsv PF.units.tsv PF.blastp.tsv
python3 bench/pan_graph/rule_ages.py OUT PF.no_open.tsv G.fa ANNOT.gff3[.gz] AGES 72     # AGES.pairs.tsv
```
`frame_source`, first that applies: `annotated` = ORFanage carries the CDS of an overlapping annotated gene;
`sibling` (family transcripts only) = miniprot `-S` of the family's annotated proteins on the transcript, first
ATG to the stop of the stop-to-stop window that holds most of the hit; `open_frame` = longest ATG-to-stop of at
least 100 aa; `none`. A transcript is in a family when it overlaps a locus of the clusters table by half of the
shorter of the two.

## Results in order

### 1. Reading frame on the family graph (step 0, then rows 2117 and 2120)
Step 0, seven families of row 2087 (seen, the rule was set on them): coding copies 178 intact / 21 broken,
pseudogenes 6 / 28, Gnomon "low quality protein" 14 / 33. Three corrections made while looking: the reference is
the nearest other coding member, not one human frame; bases out of phase, not the count of frameshift events;
half a base charged for an indel inside an exon (a tandem repeat folded by the graph gave a false insertion).

**Row 2117** (`PREREG_codon_frame_2026-12-04.md`; unseen GOLGA8, GOLGA6L, NPIP): FAILS as not runnable. The
graphs were built (25 / 38 / 48 min), the frame step finished for none in the remaining time. The graph folds the
repeats: most visits of one node by one path, median / maximum: NPIP 222 / 4,524, GOLGA6L 305 / 1,716, GOLGA8
135 / 360, against TBC1D3 36 / 104. I had predicted an accuracy failure, not a cost failure.

**Row 2120** (`PREREG_codon_pairwise_2026-12-04.md`; `--pairwise`, same claims, 67 s). Human members, RefSeq label:
| claim | bar | result | | predicted |
|---|---|---|---|---|
| H1 coding copies intact | >= 0.80 | 37 of 52 = 0.71 | FAILS | fails: right |
| H2 pseudogenes broken | >= 0.70 | 6 of 14 = 0.43 | FAILS | holds: wrong |
| H3 not comparable | <= 0.20 | 2 of 68 | holds | holds: right |
NPIP carries H1 (9 intact / 10 broken). Eight curated pseudogenes keep the full frame of their nearest coding
copy open (GOLGA6FP, GOLGA8CP / DP / EP, PKD1P1, PKD1P3-NPIPA1, PKD1P4-NPIPA8, PKD1P5-LOC105376752). On the seven
seen families the pairwise mode gives the graph mode's call for 286 of 293 members. A first pairwise version
(coding sequence alone, `-x splice`) slid exon ends by a base or two and was dropped before registering.

### 2. A protein on every transcript (row 2123, `PREREG_transcript_proteins_2026-12-04.md`)
Human testis run of row 2087 (development; RefSeq projected on CHM13): ORFanage alone gives a CDS to 0.67 of the
transcripts outside a family and 0.30 of the 20,504 inside one. Of the 14,324 without: 2,808 share a locus with
a transcript that has one, 4,519 sit in a family with a coding locus elsewhere, 6,997 in a family with none.
With the tool: annotated 6,180, sibling 3,104 (median 0.77 of the sibling's protein length), open frame 5,241
(median 139 aa: many will be chance frames), none 5,979. Apes (own RefSeq annotation), family transcripts GGO /
PPA / PTR: annotated 3,737 / 2,455 / 2,374, sibling 496 / 337 / 349, open frame 405 / 363 / 281, none 470 / 440 / 480.

Truth: Yoo Table VIII.38, chimpanzee, bonobo, gorilla; 27 copies marked `***` or `XXX`; `full` = at least 0.90
of the longest human RefSeq protein of the row's gene.
| claim | bar | result | | predicted |
|---|---|---|---|---|
| P1 marked copies with a full protein | >= 0.50 | 7 of 27 = 0.26 | FAILS | fails at 0.30-0.50: below my range |
| P2 unmarked at most half as often | | 2 of 74 = 0.03 | holds | holds: right |
| P3 marked copies with a transcript | >= 0.60 | 7 of 25 = 0.28 | FAILS | holds: wrong |
LRPAP1 (357 aa) 7 of 9; JMJD7-PLA2G4B / PLA2G4B 0 of 18. **Why** (looked at afterwards, 17 copies with a
transcript): at 14 the longest annotated protein of the copy is itself under 0.90 of the 1,012 aa human
read-through protein (86 to 891 aa; most PLA2G4B-like, 706 to 789), so the bar could not be met there. Against
the copy's own annotated protein 7 of 17 of ours reach 0.90; of the other 10, 6 transcripts do not span the
annotated one and 4 span it but end the frame early. The sibling route added one full copy (LRPAP1-3).

### 3. The two family rules compared (description, then row 2125, `PREREG_rule_ages_2026-12-04.md`)
Protein rule as run here: one protein per unit (without `open_frame`), blastp e <= 1e-5, edge = at least 50 %
identity with the alignment over at least 35 % of the longer protein, single linkage.

**A flaw and its correction.** The first unit was "a locus of an RNA family, or a gene_id outside them". The
assembly holds many genes under several gene_ids, so a gene made a family with itself: 8 of 20 sampled
"protein-only families" (ZMYM2, RLN2, MRAP2, FOXO1, AKAP3, ANKRD17, ZNHIT6, TTYH2). Units are now transcripts
that share coding bases on one strand. **The first figures (2,672 protein families outside the RNA families, pair
agreement 0.76; addendum of the row 2123 document) are superseded by the table below.** The correction was
written into row 2125 as amendment 1 before its result was read.

| | human | gorilla |
|---|---|---|
| RNA families with two or more transcribed loci | 843 | 422 |
| ... fewer than two loci with a protein (the protein rule cannot see them) | 603 | 219 |
| ... comparable: all protein loci linked / some / none | 154 / 36 / 50 | 117 / 33 / 53 |
| pairs of one RNA family, both with a protein, in one protein family | 1,646 of 2,098 = 0.78 | 558 of 774 = 0.72 |
| protein families | 1,632 | 1,236 |
| ... wholly outside the RNA families | 1,412 | 1,035 |
| ... inside one RNA family / one plus outside genes / joining several | 103 / 86 / 31 | 85 / 105 / 11 |
| largest protein family (units) | 370 | 336 |

**Row 2125**, human, up to 20 random pairs per family (seed 0), identity of the two spliced transcripts
(minimap2 asm20, at least 200 columns):
| group | pairs | no alignment | below 0.90 | 0.90 to 0.95 | 0.95 and above |
|---|---|---|---|---|---|
| both rules join them | 715 | 29 | 199 | 94 | 393 |
| protein rule only | 3,553 | 3,321 | 93 | 55 | 84 |
| RNA rule only, two proteins that do not link | 195 | 88 | 23 | 22 | 62 |
| RNA rule only, a locus without a protein | 2,926 | 755 | 450 | 351 | 1,370 |
| claim | bar | result | | predicted |
|---|---|---|---|---|
| A1 protein-only pairs at 0.90 or more | <= 0.25 | 0.039 | holds | holds (~0.10): right |
| A2 pairs of both rules at 0.90 or more | >= 0.75 | 0.68 | FAILS | holds: wrong |
| A3 protein-less RNA-family loci off any coding gene | >= 0.50 | 0.83 | holds | 0.6-0.8: slightly above |

**Forty families read by hand** (seed 0, drawn on the first units; names, protein lengths, blastp hits;
`sample.txt`). Protein-only: 12 real old paralogs (CA10 / CA11, RAD23A / B, PLPP1 / 2 / 3, HNF4A / G, CPXM1 /
CPXM2 / AEBP1, RCBTB1 / 2, TST / MPST, THRA / THRB, VAV1 / 2 / 3, ALAS1 / 2, TRA2A / B, MEX3B / C; 52 to 81 %
protein identity), 8 the unit flaw; 12 of 20 agrees with 1,412 of 2,672. RNA families whose proteins do not link:
14 hold a truncated copy whose protein is too short for the 35 % rule (8 named pseudogenes: DNAJB1P1, PMS2CL,
CDRT15P1 / P2, CCDC121P1, CD177P1, SUZ12P1, the CT55 and GLUD1 pseudogenes; 76 to 100 % identity over 21 to 279
aa), 6 show no protein similarity (the RNA link is outside the coding sequence, or the two transcripts took the
frames of different genes).

## What may be said, and what may not
- May: on the same assembled transcripts the protein rule and the RNA rule agree on about three quarters of the
  pairs both can judge; the protein rule adds old paralog families (19 of 20 pairs beyond a DNA aligner); the RNA
  rule adds copies without a coding gene, which a protein rule cannot see by construction.
- May not: "RNA families are near-identical copies" (A2 failed: 0.28 of the pairs both rules join are below
  0.90); "the frame tells coding from pseudogene" (row 2120); "every protein-supported copy gets its protein"
  (row 2123); anything about families silent in testis.
- The age argument is partly circular for the RNA-only groups (the RNA rule is built on DNA similarity); A1 is
  the claim that carries information. "No alignment" means below roughly 0.75 to 0.80 identity, not a measured age.

## Not checked
- One tissue, two species. One HSP per protein pair (no chaining of HSPs).
- A copy truncated in the genome was not separated from a transcript that is partial.
- Why 0.45 of the unlinked and 0.26 of the protein-less RNA pairs do not align as spliced transcripts although
  they share an RNA family (link through another transcript, another part of the locus, or a chain of members).
- The 15 broken coding copies and 8 open-frame pseudogenes of row 2120 against their annotated proteins.
- The hand reading is one reader's classification; the 20 + 20 were not redrawn on the corrected units.
- The driver's test suite was not run after adding stage `proteins` (syntax check and one real run on bonobo).
- The page was published without a rendered check.

## CORRECTION 2026-12-07 (row 2199): single-transcript genes had no unit
`protein_families.py` gave a unit only to transcripts overlapping another transcript's coding pieces (since 56cf8e72).
Every protein-tier number in this document dated 2026-12-05 to 2026-12-07 was computed without genes that have one
coding transcript. Fixed: old-pair recall of the blastp tier 0.243 / 0.406 -> 0.757 / 0.747 (WTC11 r2 / r3), of the
isoform-only layer 0.198 / 0.359 -> 0.709 / 0.702, related share 0.97-0.99. The strict table (row 2170) is to be rerun.

## Isoform-only protein layer (rows 2195 / 2196, 2026-12-07; `docs/PREREG_isoform_protein_layer_2026-12-06.md`)
`transcript_proteins.py --open-all` (longest open frame of every transcript, no annotation) + `PF_ALIGN=sw` (exact
Smith-Waterman of every pair, no blastp) give the protein families at 0.045 less old-pair recall, 0.99 of pairs related.
`protein_graph.py` writes a graph per protein family with every node tied to its codon. A 30 % identity floor, counting
conservative changes as agreement, BLOSUM45 and PAM250 do not reach older members without unrelated pairs.
Reading outside proteins against a family's graph (row 2198) gains no old pair and recruits domain sharers.

## Do not redo
Protein similarity as a family edge or merge (rows 1589, 1590, 1480); the frame call as a per-copy label in
repeat-rich families (row 2120); the frame on the folded family graph with only a faster chain (row 2117: the
anchors are ambiguous, not just many); a gene_id as the unit of a protein family.

## Open, if taken up again
A column "frame open / not" in the unit table of rows 2107 / 2110 (description only). The same comparison on a
second tissue. The 603 RNA families without two proteins split into "no coding gene in the family" and
"coding parent with protein-less copies".

## Where things are (workspace `/anvme/workspace/v138da13-rustle`, index `RUNS_INDEX.md`)
| directory | holds |
|---|---|
| `codon_graph_step0_2026-12-04/` | step 0 tables of the seven seen families |
| `r2117_codon_frame/` | the three six-ape graphs `g_{GOLGA8,GOLGA6L,NPIP}/` (reusable), no frame tables |
| `r2120_codon_pairwise/` | `{GOLGA8,GOLGA6L,NPIP}.tsv`, `seen/` |
| `orfanage_step0_2026-12-04/` | ORFanage alone on human |
| `transcript_proteins_dev_2026-12-04/` | `HSA.{gtf,faa,tsv}` (development run) |
| `r2123_transcript_proteins/` | `{PTR,PPA,GGO}.{gtf,faa,tsv}`, `yoo_copies.tsv`, `stage_test/` (driver stage on bonobo) |
| `protein_families_step4_2026-12-04/` | `HSA2.*`, `GGO2.*` = corrected units (USE THESE); `HSA.*`, `GGO.*` = first units, superseded; `sample.txt` |
| `r2125_rule_ages/` | `HSA.pairs.tsv`, `HSA.paf` |
Inputs: the six uniform testis runs of row 2087 (`r2087_pan_family_splicing/TAG/evidence.gtf`,
`g.fam.clusters.tsv`, `species.tsv`); Yoo's table `yoo_2025_supp/table_VIII.38.tsv`.
Commits: 9000efca, 069871b8 (2117); d635f3bf, b2dcec24 (2120); 351e8b55, faca3e8b, f690bfba (2123, stage);
38bdd37a, a4bbf207, 8c7bec34, 56cf8e72 (2125, corrected units).

## The protein layer in vg (row 2200, 2026-12-07)
On the fixed units, all 374 codon graphs of WTC11 r2 are valid in vg. 55 of 144 stage families gain older relatives as
paths. vg places a held-out recent copy on its family's graph (30 of 32) but not a held-out old member (41 of 268):
the graph holds old members, the protein alignment finds them. Graph recruiting adds 0.03-0.04 old-pair recall and
loses 0.07-0.10 of related share; not adopted. Details: `docs/PREREG_isoform_protein_layer_2026-12-06.md`.

## Default without an annotation (user 2026-12-07)
Stage `proteins` without `--gff` now runs the isoform-only layer: the longest open frame of every transcript
(`RUSTLE_PROTEINS_OPEN_ALL=0` = family transcripts only, the form of row 2173) and, when the pipeline's Python has
parasail, exact Smith-Waterman in place of blastp (`PF_ALIGN=blastp` or `sw` forces one). With `--gff` nothing
changes (annotated frames, blastp). The unit fix of row 2199 applies to both.
