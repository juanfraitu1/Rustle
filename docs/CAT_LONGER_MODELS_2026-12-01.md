# Are CAT models longer than RefSeq's, and why? (gorilla, 2026-12-01; length comparison descriptive, read check with a reading rule fixed before the run)

User questions (2026-12-01): "why do cat annotations tend to be longer?", then "lets check for that" (read support). No register row: no lever, no default at stake.

## Answer in five points

1. **Not on the typical model.** In gorilla the median CAT model is about half as long as RefSeq's, and the longest model per gene has the same median length (ratio 1.00). With the same intron chain, RefSeq reaches further at the 5' end in 78% of pairs.
2. **CAT looks longer because of a tail.** In 10% of genes (1,650 of 16,614) CAT's longest model is more than twice RefSeq's longest. The reverse holds in 5.5% (918).
3. **That tail has two main sources.** First, coding models with a much longer 3' end: 785 genes, and in 738 of them the extra length is at the 3' end. Second, models covering RefSeq introns: 709 genes, 86% without a CDS, half single-exon, 93% with fewer exons than RefSeq's longest. A smaller share (140) runs into a neighbouring gene, and 16 sit at another copy.
4. **The mechanism is in CAT's design.** CAT projects whole human GENCODE transcripts, including their longest UTRs and their retained-intron / processed-transcript models, through the Cactus alignment. Projected models are kept on "RNA-seq and annotation support". Neither the paper nor its supplement describes any trimming of ends to the target species' reads. RefSeq's ape models are built from ape transcripts and stop where those end. This mechanism is my inference from the method description; nothing here tests it directly.
5. **Gorilla reads (same day, below):**
   - About half of the long CAT 3' ends are seen in reads (OR6737 testis 49%, KB3781 fibroblast 56% of evaluable genes), and only as minor ends: a median 10-16% of reads go past the proximal end. The other half are not seen in these two tissues. They may be used in other tissues, or they may be projected human ends; this check cannot tell which.
   - The introns CAT's longer models cover are retained more than other introns of the same genes (most reads retain them at 21-29% of genes against 6-10%), but the spliced form still dominates at most genes.
   - Neither pre-registered claim was reached: the two samples disagree.

The human version (CHM13 CAT/Liftoff vs native RefSeq, gene spans, `docs/archive/2026-11/ANNOT_CAT_VS_REFSEQ_2026-11-02.md`) agrees. Longer CAT genes there were mostly long introns from extra isoforms (711) and isoform extent (271), with only 35 merges, and RefSeq was the longer one in 499 pairs: "length differences go both ways".

## Data

- **CAT:** `mGorGor1_v2.0_CatRefConsensus_v3.bb` (T2T primates, GenomeArk; row 1738), bigBedToBed → workspace `r1735_ggo_cat/dl/cat.bed`. Column 13 is the gene name; thickStart/End is the CDS. **This file is the CAT + RefSeq consensus** of Yoo et al. 2025 (Supp. Note VIII, "consensus gene annotation between the two pipelines"). It takes RefSeq as an input, so it is not independent of RefSeq. Only 848 of 156,649 models (0.5%) are RefSeq exon lists verbatim, and 16.6% of multi-exon models share a RefSeq intron chain.
- **RefSeq:** NCBI gorilla `~/data/denovo_eval/GGO_genomic.gff`, same assembly (GenBank → RefSeq names via `r1735_ggo_cat/dl/map.tsv`; every CAT contig mapped).
- **Matching:** by gene name. Shared names: 16,614 (CAT 20,122 names, RefSeq 40,727, most of the excess being LOC models).

## Results (`ggo.summary.txt`)

Per gene, medians over the 16,614 shared names:

| measure | CAT | RefSeq | median ratio | CAT > RefSeq | CAT > 2x | RefSeq > 2x |
|---|---|---|---|---|---|---|
| models per gene | 6 | 2 | 2.00 | 0.73 | 0.47 | 0.03 |
| exons, median model | 5 | 8 | 0.77 | 0.06 | 0.00 | 0.25 |
| length, median model (bp) | 1,238 | 2,868 | 0.55 | 0.13 | 0.04 | 0.45 |
| length, longest model (bp) | 3,410 | 3,253 | 1.00 | 0.44 | 0.10 | 0.06 |
| 5' UTR, median coding model (bp) | 129 | 234 | 0.57 | 0.20 | 0.08 | 0.43 |
| 3' UTR, median coding model (bp) | 450 | 832 | 0.89 | 0.27 | 0.11 | 0.33 |

Same intron chain: 25,326 CAT models, each paired with the LONGEST RefSeq model of that chain. That choice is biased towards "RefSeq longer" on purpose, because the question is whether CAT is longer.

| end | CAT longer | equal | RefSeq longer | CAT longer by > 1 kb | RefSeq longer by > 1 kb |
|---|---|---|---|---|---|
| 5' | 0.167 (median 58 bp) | 0.052 | 0.781 (median 87 bp) | 0.002 | 0.042 |
| 3' | 0.322 (median 256 bp) | 0.296 | 0.382 (median 277 bp) | 0.092 | 0.124 |

The tail is genes whose longest model is more than twice the other annotation's longest. Classes, assigned in this order:

- **other locus:** the model overlaps no model of that name in the other annotation.
- **overlaps other gene:** its exons overlap another-named gene's exons on the same strand.
- **past the ends:** most of the extra length lies outside the other's longest same-locus model.
- **inside:** everything else.

| direction | class | genes | coding | single-exon | fewer exons than the other |
|---|---|---|---|---|---|
| CAT longer (1,650) | past the ends (3' mostly: 738) | 785 | 0.91 | 0.06 | 0.21 |
| | inside | 709 | 0.14 | 0.50 | 0.93 |
| | overlaps other gene | 140 | 0.43 | 0.49 | 0.63 |
| | other locus | 16 | 0.44 | 0.19 | 0.62 |
| RefSeq longer (918) | past the ends (3' mostly: 396) | 597 | 0.96 | 0.07 | 0.11 |
| | inside | 178 | 0.93 | 0.01 | 0.56 |
| | overlaps other gene | 131 | 0.96 | 0.05 | 0.11 |
| | other locus | 12 | 0.75 | 0.00 | 0.08 |

The two directions differ in kind. CAT's surplus inside a gene is mostly models without a CDS (86%), half of them single-exon; RefSeq's is coding (93%). Both annotations have long ends, but CAT's long ends sit almost only at the 3' end (94%), while RefSeq's split 2:1 between the 3' and 5' ends.

## Models checked by eye (longest model of each annotation)

| gene | class | what the models show |
|---|---|---|
| A1CF | CAT, past the ends | RefSeq's exons plus three extra exons inside the span. The last exon ends at 64,869,843 against RefSeq's 64,864,029: 5,814 bp outside RefSeq's model at the 3' end, 26 bp at the 5' end |
| ALG11 | CAT, overlaps other gene | Same four exons. The last exon runs to 66,547,727 against RefSeq's 66,542,766 (+5 kb 3' UTR) and over the exons of the neighbouring RefSeq gene UTP14C (in the tail table). **Not a readthrough**, hence the class name |
| AKT1 | CAT, inside | A three-exon NON-CODING model whose middle exon (121,773,994-121,775,846) spans RefSeq exons 2-3 and the intron between them: a retained intron. RefSeq's longest is the 16-exon coding model |
| ARL17A | CAT, overlaps other gene | One 52,166 bp exon over the whole locus with a 120 bp CDS at its end (RefSeq: 4 exons, 2,314 bp), overlapping RefSeq LOC115934628: an unspliced whole-locus model |
| AASDH | RefSeq, past the ends | RefSeq's first exon starts 4.8 kb further 5' (69,934,236 vs 69,939,082) and has one extra internal exon |
| GSTM1 | RefSeq, other locus | CAT's only GSTM1 is a 559 bp single-exon model about 15 kb from RefSeq's 8-exon gene: the name sits on another GSTM copy |

## What this means for Rustle

- Scoring against CAT: a CAT model much longer than RefSeq's is usually a long 3' end or an intron-covering model. Where reads see it at all, it is a minor isoform, so an assembler that reports the major isoform will look "short" against CAT without being wrong. This joins the existing truth caveats (CAT merges shared-exon genes; computed models reward chains longer than any read).
- Gene SPANS by name are not comparable across copies. CAT reuses a name at several loci (first pass of 2026-12-01: up to 141 Mb "spans" for one name), so compare loci, not names.

## Not checked

- Pure CAT (before the consensus with RefSeq). The UCSC hub of Makova et al. 2024 has CAT tracks; this file is the consensus.
- Biotype labels: the BED has none, so "non-coding" means no CDS (thickStart = thickEnd).
- The cause of each tail gene beyond the six above. The classes come from simple overlap rules.
- Read support for the classes "overlaps other gene" (140) and "other locus" (16), and for 5' ends (next sections).

## Read support for the tail (written 2026-12-01 BEFORE the run)

User: "lets check for that". Samples: OR6737 testis (`~/reads/GGO/GGO_mm.bam`) and KB3781 fibroblast (`~/reads/GGO/GGO_KB3781_fib_mm.bam`). Both are oriented FLNC aligned with `minimap2 -ax splice:hq -uf`, so the alignment strand is the transcript strand. Primary alignments only. Script `bench/annot_compare/cat_length_reads.py`, workspace `cat_length_2026-12-01/reads.*`.

**E (3' ends)** covers the "past the ends" genes whose extra length is mostly at the 3' end, in both directions (CAT longer 738, RefSeq longer 396; the second is the control). Definitions:
- long model = the longer annotation's longest model; short model = the other annotation's longest model at the same locus.
- Skipped: genes whose two 3' ends are less than 500 bp apart.
- Reads counted: same-strand primary reads overlapping the short model's last exon or the stretch out to the long end.
- A read's 3' end is its alignment end on the transcript strand.
- Evaluable gene: >= 5 such reads.
- An end is **supported** if >= 2 reads end within 200 bp of it.

Per direction and sample I report: the share of evaluable genes with the long end supported, with the short end supported, and the median share of reads ending more than 200 bp past the short end.

**I (inside)** covers the CAT-longer "inside" genes (709).
- R = the bases of the long CAT model's exons that lie inside introns of RefSeq's longest same-locus model.
- A read RETAINS if it has >= 50 aligned bases in R, and SPLICES if a skip (N) covers >= 50% of R's bases within its span.
- Evaluable gene: >= 5 reads that retain or splice.
- Per gene, retained share = retain / (retain + splice). Supported = >= 2 retaining reads.

**Prediction (mine, before looking):**
- E: CAT's long 3' end is supported in about 30% of evaluable CAT-longer genes, and RefSeq's long end in about 50% of the control genes.
- I: median retained share about 0.05, with >= 2 retaining reads in about half of evaluable genes. Iso-Seq always carries some retention.

**Reading rule (fixed now):**
- "CAT's long 3' ends are mostly projected annotation, not gorilla 3' ends" is stated only if, in BOTH samples, the CAT long end is supported in < 50% of evaluable CAT-longer genes AND in a smaller share than RefSeq's long end in the control.
- "CAT's intron-covering models are mostly not gorilla transcripts" is stated only if, in BOTH samples, the median retained share is < 0.10.
- If the samples disagree, I report each separately and draw no claim.
- Limits stated in advance:
  - Testis and fibroblast are two tissues. A 3' end absent here may exist in another tissue, so "not supported" means "not seen in these two samples", not "wrong".
  - Iso-Seq ends are good polyA sites, but 5' and 3' truncation is common. Only the 3' end is tested.

## Read support: result (2026-12-01, job 4531209; the rerun 4531213 added only the post-hoc control, and the pre-registered lines were byte-identical)

The pre-run copy of this doc is in workspace `cat_length_2026-12-01/prereg_doc_before_run.md` (md5 cc89d538…, 18:18). The doc was not committed before the run.

**E, 3' ends** (evaluable = >= 5 reads; supported = >= 2 reads ending within 200 bp; median gap between the two ends about 4.4 kb):

| sample | direction | evaluable | long end supported | short end supported | both | median share of reads ending past the short end |
|---|---|---|---|---|---|---|
| OR6737 testis | CAT longer | 621 | **0.490** | 0.908 | 0.436 | 0.162 |
| | RefSeq longer (control) | 271 | 0.524 | 0.683 | 0.321 | 0.386 |
| KB3781 fibroblast | CAT longer | 548 | **0.562** | 0.943 | 0.529 | 0.100 |
| | RefSeq longer (control) | 234 | 0.594 | 0.748 | 0.432 | 0.335 |

**I, intron sequence covered by CAT's longer models** (retained share = retaining / (retaining + splicing) reads):

| sample | evaluable genes | median retained share | >= 2 retaining reads | retained share >= 0.5 |
|---|---|---|---|---|
| OR6737 | 500 | **0.173** | 0.822 | 0.286 |
| KB3781 | 405 | **0.082** | 0.901 | 0.207 |
| *control, POST HOC (not pre-registered): same genes, RefSeq introns the CAT model does not touch* | | | | |
| OR6737 | 337 | 0.098 | 0.798 | 0.098 |
| KB3781 | 305 | 0.062 | 0.895 | 0.062 |

**Verdict under the fixed reading rule: no claim on either statement; the samples disagree.**
- E: OR6737 meets both conditions (0.490 < 0.5 and below the control's 0.524). KB3781 does not (0.562).
- I: KB3781 is below 0.10 (0.082). OR6737 is not (0.173).

**My predictions were wrong for CAT** (RefSeq's long end, predicted about 50%, was 52-59%).
- I predicted CAT's long 3' end would be supported in about 30% of genes. It was supported in 49-56%, close to RefSeq's long ends (52-59%).
- I predicted a median retained share of about 0.05 with >= 2 retaining reads in about half the genes. The medians were 0.08-0.17, with retaining reads in 82-90% of genes.

**What the numbers do show (description, not a claim under the rule):**
- **3' ends:** in about half of the evaluable genes, gorilla reads end at CAT's distal 3' end as well as at the proximal one. There the far end is a real 3' end in these tissues, but few molecules use it: a median 10-16% of reads go past the short end. In the control genes, where RefSeq is the longer model, 34-39% do. These are different gene sets, so this says that RefSeq's long ends, where RefSeq has them, tend to be more used. It is not a same-gene comparison.
- **Retained introns:** the intron sequence covered by CAT's longer models is kept by reads somewhat more often than other introns of the same genes (median 0.08 / 0.17 against 0.06 / 0.10). It is kept by most reads at about three times as many genes (21-29% against 6-10%). The ">= 2 retaining reads" column does not separate the two (82-90% against 80-90%): any intron of an expressed gene passes it. These models sit on introns with more retention than usual, but at most genes the spliced form still dominates.
- **Overall:** at least half of CAT's extra length is seen in gorilla reads, as MINOR isoforms (far 3' ends, introns retained more than usual), which CAT keeps as full models. For the rest, these two samples cannot tell another tissue's isoform from a projected human model.

**Limits:**
- ">= 2 reads" is a low bar that deep genes pass easily. The read shares, not the support rates, carry the description above.
- Only primary alignments were used, and only the 3' end was tested.
- The control is post hoc.
- The two tissues are not a tissue panel.
- The classes "overlaps other gene" (140) and "other locus" (16) were not tested.

## Reproduce

```
W=/anvme/workspace/v138da13-rustle
~/.pixi/detached-envs/rustle-7434162673922408322/envs/default/bin/python3 bench/annot_compare/test_cat_length.py   # self-check (pysam env)
python3 bench/annot_compare/cat_length.py $W/r1735_ggo_cat/dl/cat.bed ~/data/denovo_eval/GGO_genomic.gff \
    $W/r1735_ggo_cat/dl/map.tsv $W/cat_length_2026-12-01/ggo        # ~3 min, login node is fine (one process)
```
Read support: `sbatch $W/cat_length_2026-12-01/reads.sbatch` (about 2 min, both BAMs; it snapshots the scripts it runs into the same folder) -> `reads.{or6737,kb3781}.{summary.txt,ends.tsv,inside.tsv}`.
Outputs in workspace `cat_length_2026-12-01/`: `ggo.summary.txt` (md5 5746005776238012a2f05a610ade409f), `ggo.tail.tsv` (one row per tail gene: class, locus, lengths, exon counts, coding, the 5'/3' outside bp or the overlapped genes), `ggo.chain_ends.tsv` (per same-chain pair: 5' and 3' differences, CAT minus RefSeq).

Literature: Fiddes et al. 2018 (CAT), vault `Papers/Fiddes_2018_CAT.md`. The paralog / collapse logic is in its supplement, "transMap filtering, paralogous alignment and gene family collapse resolution". The consensus procedure is in Yoo et al. 2025, Supp. Note VIII.
