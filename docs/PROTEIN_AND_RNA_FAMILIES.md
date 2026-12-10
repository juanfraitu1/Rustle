# Protein and RNA: the reading frame of a copy, a protein per transcript, and the two family rules compared

## Current state
(2026-12-05) Closed for now; nothing here is a default. One session, 2026-12-04 to 12-05, four register rows
(2117, 2120, 2123, 2125) and three descriptions. What stands:
- **Continuity works as bookkeeping.** `tools/transcript_proteins.py` (driver stage `proteins`, opt-in) writes the
  coding region of every transcript as CDS lines under its own id, the protein under the same id, and
  `frame_source` (annotated / sibling / open_frame / none). About a minute per species.
- **It is not a label and not a family rule.** An open frame does not separate coding copies from pseudogenes
  (row 2120); a full-length protein per protein-supported copy is not delivered for a long gene (row 2123).
- **The protein family rule and the RNA family rule differ in what they can see, not only in age** (wording of
  2026-12-07, last section): the protein rule finds coding relatives of every age, the RNA rule recent copies, coding or
  not. Families that only one rule finds do differ by age
  (row 2125): pairs joined only by the protein rule do not align as DNA (0.911); RNA families the protein rule
  cannot see are copies without a coding gene (0.89 of their protein-less loci). Numbers of section 3 are those on the
  fixed units (row 2201, 2026-12-07); the pre-fix ones are in the SUPERSEDED sections of the two PREREG documents.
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

On the fixed units (row 2201; a second unit flaw, row 2199, is corrected too; `r2201_protein_tier_fixed/{HSA,GGO}.b.pf.log`):

| | human | gorilla |
|---|---|---|
| RNA families with two or more transcribed loci | 843 | 422 |
| ... fewer than two loci with a protein (the protein rule cannot see them) | 521 | 89 |
| ... comparable: all protein loci linked / some / none | 210 / 50 / 62 | 201 / 47 / 85 |
| pairs of one RNA family, both with a protein, in one protein family | 2,030 of 2,682 = 0.76 | 1,015 of 1,393 = 0.73 |
| protein families | 2,027 | 1,892 |
| ... wholly outside the RNA families | 1,740 | 1,595 |
| ... inside one RNA family / one plus outside genes / joining several | 135 / 115 / 37 | 125 / 156 / 16 |
| largest protein family (units) | 402 | 384 |

**Row 2125 on the fixed units** (row 2201 amendment 1), human, up to 20 random pairs per family (seed 0), identity of the two spliced transcripts (minimap2 asm20, at least 200 columns):
| group | pairs | aligned at all | at 0.90 or more |
|---|---|---|---|
| both rules | 1,031 | 0.952 | 0.694 |
| protein only | 5,043 | 0.089 | 0.053 |
| RNA only, two proteins that do not link | 282 | 0.571 | 0.394 |
| RNA only, a locus without a protein | 2,568 | 0.738 | 0.591 |

A1 holds (0.053, bar <= 0.25; 0.911 of the protein-only pairs do not align at all). A2 FAILS (0.694, bar >= 0.75).
A3 holds (0.886 of the protein-less RNA-family loci overlap no annotated protein-coding gene). All three verdicts
as recorded, as predicted.

**Forty families read by hand.** Forty families redrawn on the fixed units (row 2201, amendment 3; `sample.py`, seed 0, `r2201_protein_tier_fixed/sample/sample.txt`;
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

## What may be said, and what may not
- May: on the same assembled transcripts the protein rule and the RNA rule agree on about three quarters of the
  pairs both can judge; the protein rule adds old paralog families (9 of 10 pairs beyond a DNA aligner; 20 of 20 families read by hand); the RNA
  rule adds copies without a coding gene, which a protein rule cannot see by construction.
- May not: "RNA families are near-identical copies" (A2 failed: 0.26 of the pairs both rules join are below
  0.90); "the frame tells coding from pseudogene" (row 2120); "every protein-supported copy gets its protein"
  (row 2123); anything about families silent in testis.
- The age argument is partly circular for the RNA-only groups (the RNA rule is built on DNA similarity); A1 is
  the claim that carries information. "No alignment" means below roughly 0.75 to 0.80 identity, not a measured age.

## Not checked
- One tissue, two species. One HSP per protein pair (no chaining of HSPs).
- A copy truncated in the genome was not separated from a transcript that is partial.
- Why 0.43 of the unlinked and 0.26 of the protein-less RNA pairs do not align as spliced transcripts although
  they share an RNA family (link through another transcript, another part of the locus, or a chain of members).
- The 15 broken coding copies and 8 open-frame pseudogenes of row 2120 against their annotated proteins.
- The hand reading is one reader's classification (redrawn on the fixed units 2026-12-07).
- The driver's test suite was not run after adding stage `proteins` (syntax check and one real run on bonobo).
- The page was published without a rendered check.

## CORRECTION 2026-12-07 (row 2199): single-transcript genes had no unit
`protein_families.py` gave a unit only to transcripts overlapping another transcript's coding pieces (since 56cf8e72).
Every protein-tier number first written here between 2026-12-05 and 2026-12-07 was computed without genes that have one
coding transcript; all are replaced by the fixed-unit numbers (row 2201). Fixed: old-pair recall of the blastp tier 0.243 / 0.406 -> 0.757 / 0.747 (WTC11 r2 / r3), of the
isoform-only layer 0.198 / 0.359 -> 0.709 / 0.702, related share 0.97-0.99. The strict table (row 2170) was rerun in row 2201 (below).

## Isoform-only protein layer (rows 2195 / 2196, 2026-12-07; `docs/PREREG_isoform_protein_layer_2026-12-06.md`)
`transcript_proteins.py --open-all` (longest open frame of every transcript, no annotation) + `PF_ALIGN=sw` (exact
Smith-Waterman of every pair, no blastp) give the protein families at 0.02-0.06 less old-pair recall than annotated frames + blastp (fixed units, thirteen samples); related share 0.90-0.98 on ten samples, 0.36 on the three deepest (one LINE-1 driven family, row 2201).
`protein_graph.py` writes a graph per protein family with every node tied to its codon. A 30 % identity floor, counting
conservative changes as agreement, BLOSUM45 and PAM250 do not reach older members without unrelated pairs.
Reading outside proteins against a family's graph (row 2198) gains no old pair and recruits domain sharers.

## Do not redo
Protein similarity as a family edge or merge (rows 1589, 1590, 1480); the frame call as a per-copy label in
repeat-rich families (row 2120); the frame on the folded family graph with only a faster chain (row 2117: the
anchors are ambiguous, not just many); a gene_id as the unit of a protein family.

## Open, if taken up again
A column "frame open / not" in the unit table of rows 2107 / 2110 (description only). The same comparison on a
second tissue. The 521 RNA families without two proteins split into "no coding gene in the family" and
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

## Row 2201 (2026-12-07): every protein-tier number rebuilt on the fixed units
Full table of old against new and the per-claim verdicts: `docs/PREREG_protein_tier_fixed_units_2026-12-07.md`. In short:
old-pair recall of the protein tier is 0.53-0.84 on human and gorilla with annotated frames (0.24-0.61 before the fix), and
the isoform-only layer is 0.02-0.06 below. Six rulings change: K3 of row 2165 now holds; K4 of row 2165, N1 of row 2173,
F1 / F4 of row 2171 and U4 of row 2174 now fail (the strict table flags about twice as many loci and costs more recall).
New limit of the isoform-only default: on deep samples (A119b, HG002, human testis) open frames inside LINE-1 copies chain
1,530-4,180 units into one family (related share 0.36); with family transcripts only this does not happen, at an old-pair
recall of 0.04-0.21. No default was changed; the decisions are listed in the PREREG.

## Wording of the two tiers (2026-12-07, after K4 of row 2165 failed on the fixed units; user: "let's improve the old wording")
Old wording, no longer used: "stage = the recent tier, protein tier = the old tier".
New wording:
- **Multi-copy family** (stage; DNA similarity of the transcripts): recent copies, coding or not. It does not reach old
  relatives.
- **Gene family** (protein rule): coding relatives of every age. It finds recent coding copies nearly as often as the
  stage and old paralogs that the stage cannot; it does not see a copy without a protein.
- The two differ in what they can see (DNA of any transcript against protein), not only in age. What only the protein
  rule joins is old; what only the stage joins is mostly copies without a protein.
Measured on six human samples (fixed units, annotated frames + blastp; `r2201_protein_tier_fixed/*.{ape,old}.txt`):
| pairs | stage | protein rule | either |
|---|---|---|---|
| recent (duplicated within the apes) | 0.57-0.93 | 0.53-0.85 | 0.83-0.96 |
| old (simiiform to Eutheria) | 0.03-0.11 | 0.53-0.76 | 0.59-0.81 |
Do not say: "the protein tier is the old tier", "the stage is the young half of the gene family".

## Row 2293 / 2294 (2026-12-10): how far nucleotides reach, and smaller seeds for the stage
The stage's all-against-all was rerun with smaller minimap2 seeds (k 15 w 10, k 13 w 7, k 11 w 5 in place of asm20's
k 19 w 10), everything else unchanged. At level A recall stays at 0.52 for every seed; on the thirteen samples the
candidate k 15 w 10 moves recall by -0.007 to +0.011 at about twice the time, and 0.89 of the pairs it gains are
already in the gene family; all four bars fail and seed size is closed (`docs/PREREG_stage_seed_2026-12-10.md`).
The measured line: nucleotide alignment finds copies down to about 78 % identity over the exons (0.95 of recent
paralogues, 0.6 of pseudogene and parent pairs, under 0.01 of older paralogues); below roughly 75 to 80 % the protein
rule has to take over, whatever the seed.

## Rows 2295-2297 (2026-12-10): a translated search from the gene family to loci without a protein
Of the 825 truth pairs both tiers miss at level A, 318 have a protein on one gene only, and 353 pseudogene and parent
pairs share no family (`docs/PREREG_missed_bridge_2026-12-10.md`). A bridge was tested: every protein of the gene
family, and its reverse as a decoy, aligned with miniprot to the transcripts of loci that have no protein unit and no
stage family; a locus joins the family of its best protein above the best reversed score
(`bench/denovo_eval/protein_bridge.py`, `docs/PREREG_protein_bridge_2026-12-10.md`). On thirteen samples it attaches
32-406 loci, 134 of 139 judged ones to their listed parent's family, with unrelated pairs and the largest family
within 1.06 x; recall of coding pairs rises by 0.005 on three samples only. It is an opt-in bench tool for frameless
loci, not part of either tier and not a default.

## Rows 2299 / 2300 (2026-12-10): whole frameless multi-copy families and the gene family
The bridge skips loci that sit in a stage family. A rule for whole families was tested: a stage family in which no
locus has a protein joins a gene family when two or more of its loci attach and 0.80 of them point to the same one
(`docs/PREREG_family_bridge_2026-12-10.md`). On thirteen samples 26 of 767 such families join; recall, unrelated
pairs and the largest family stay within the bars, but too few join to measure how often the tie is right, and the
rule is not wired. Most frameless multi-copy families have no protein relative. What still separates the two tiers
at level A (815 of 5,412 pairs) is mainly proteins under 100 amino acids (367), a frame taken from a neighbour (128)
or lying in repeats (72), and the protein rules themselves (244).

## Row 2303 (2026-12-10): how far each tier reaches, by divergence
Level A, 5,412 truth pairs, each with a nucleotide identity (longest curated transcripts) and a protein identity
(longest annotated proteins) taken from outside the pipeline (`docs/PREREG_spectrum_2026-12-10.md`).
| nucleotide identity | >= 0.95 | 0.90-0.95 | 0.85-0.90 | 0.80-0.85 | 0.75-0.80 | 0.70-0.75 | 0.60-0.70 | < 0.60 |
|---|---|---|---|---|---|---|---|---|
| found by the stage | 0.94 | 0.71 | 0.67 | 0.34 | 0.26 | 0.25 | 0.08 | 0.04 |
| found by the two tiers | 0.96 | 0.98 | 0.94 | 0.84 | 0.89 | 0.92 | 0.81 | 0.64 |

| protein identity | >= 0.90 | 0.80-0.90 | 0.70-0.80 | 0.60-0.70 | 0.50-0.60 | 0.40-0.50 | 0.30-0.40 | < 0.30 |
|---|---|---|---|---|---|---|---|---|
| found by the two tiers | 0.97 | 0.91 | 0.94 | 0.93 | 0.96 | 0.82 | 0.56 | 0.09 |

The stage falls with nucleotide identity in every step; the gene family holds above 0.90 down to 0.50 protein
identity and is lost under 0.30. Of the pairs missed at 0.60 protein identity or more, 86 % are missed for the frame
call (a protein under 100 amino acids, a neighbour's frame), not for divergence.

## Rows 2301 / 2302 (2026-12-10): annotated reading frames in the protein tier
Frames from the annotation (ORFanage) plus open frames, against open frames alone
(`docs/PREREG_annotated_frames_2026-12-10.md`). As registered the candidate FAILS its recall bar on six human
samples, because the driver's `--gff` path links proteins by blastp and the rule before 2026-12-09; the pairs it
loses (GAGE, PAGE, TAS2R, SIGLEC) are lost at that link, not at the frame. Post hoc, with today's link rule, the same
frames find more on every sample (recall +0.009 to +0.039; level A 4,587 to 4,712 of 5,412 pairs, 121 of the gain
are proteins under 100 amino acids) with unrelated pairs and the largest family unchanged. A candidate awaiting a
registered confirmation on unseen samples; no default changed.

## Status 2026-12-10: how far each tier reaches and what bridges them (rows 2293-2303)
One day's rows in one place; each has its own pre-registration with the full outcome.

| row | question | answer | state |
|---|---|---|---|
| 2293 / 2294 | smaller minimap2 seeds for the family stage | no gain (2,827 pairs at k19, 2,811-2,822 below) | CLOSED, switch removed |
| 2295 | is there a gap between the tiers | yes: 825 missed pairs, 248 with a protein on both genes | measure |
| 2296 / 2297 | translated search (miniprot) for loci without a frame | precise (134 of 139 in the parent's family), adds few pairs; recall bar fails | opt-in stage `bridge` |
| 2299 / 2300 | whole frameless multi-copy families through the bridge | 26 of 767 families join; adds almost nothing | not wired |
| 2301 / 2302 | annotated reading frames | fail as registered; post hoc under today's link rule +0.009 to +0.039 recall on six human samples at no cost | candidate, unconfirmed |
| 2303 | is recognition a predictable function of divergence | yes on both axes; misses at low divergence are the frame call | measure, thesis tables |

What can be said (level A, sample = reference):
- Spliced nucleotides find a related pair at 0.94 when 95 % identical, about two in three from 85 to 95 %, one in
  three to four from 70 to 85 %, hardly ever below 70 %.
- The gene family (protein) holds above 0.90 down to 50 % protein identity, 0.82 at 40-50 %, 0.56 at 30-40 %, lost
  under 30 %.
- What is not predictable from divergence is the frame call: proteins under 100 amino acids (367 missed pairs) and
  frames taken from a neighbouring gene (128).

Defaults: none changed by these rows. Known inconsistency found on the way: with `--gff` the stage `proteins` links
by blastp and the rule before 2026-12-09 (`pf_align` in `tools/rustle_pipeline.sh`), not by the default of
2026-12-09 (exact alignment, similar positions 50, MCL 2.0, score floor 80); `PF_ALIGN=sw` with `--gff` gives
today's rule. The one candidate for a default is that path linking by today's rule (then annotated frames are a
gain); it rests on a post hoc result on human samples and needs a registered confirmation on gorilla and mouse.
Two traps for anyone repeating this: `annot_dl/refseq.gff3.gz` is an older RefSeq than level A's models (NCBI's own
file is in `r2303_spectrum/ncbi/`), and the committed `bench/pan_graph/protein_families.py` lags the working copy
(repeat filter uncommitted by another session), so protein-tier runs must snapshot the working copy.

## Row 2321 (2026-12-10): annotated frames under today's link rule on gorilla and mouse
The post hoc candidate of rows 2301 / 2302 (`--gff` + `RUSTLE_PROTEINS_OPEN_ALL=1` + `PF_ALIGN=sw`) on the seven
samples those rows did not use (`docs/PREREG_frames_confirm_2026-12-10.md`). Recall rises on all seven (+0.015 to
+0.059; 586 pairs gained, 431 of them through proteins under 100 amino acids; 14 lost), the largest family holds,
but the unrelated false pairs rise 1.47 x on mouse testis (zinc-finger genes), which fails the registered bar.
CLOSED as registered: no driver patch, `--gff` keeps its behaviour, the setting stays opt-in. No default changed.

## Row 2326 (2026-12-10): are the "unrelated" pairs superfamily pairs?
Measure, registered before the domain search (`docs/PREREG_superfamily_pairs_2026-12-10.md`,
`bench/denovo_eval/superfamily_pairs.py`): two genes sharing a Pfam domain (clan where one exists, Pfam 39.0,
`hmmsearch --cut_ga` on the longest annotated protein) are a superfamily pair. Controls hold: truth pairs share a
domain 0.999-1.000 of the time, random pairs 0.015-0.022. On mouse testis 3,668 of 4,088 unrelated pairs added by
annotated frames (row 2321) are superfamily pairs (0.897; C2H2 zinc finger 2,926, KRAB 2,619): U1 HOLDS. With
superfamily pairs set aside the unrelated count is small everywhere (mouse testis 349 of 8,401), and the bar of
1.10 x still FAILS on mouse testis (349 > 761) and human HSA (9,009 > 9,974): U2 FAILS. On human and gorilla
testis only a third of the new unrelated pairs are superfamily pairs. Row 2321 stays closed; no default changed.
