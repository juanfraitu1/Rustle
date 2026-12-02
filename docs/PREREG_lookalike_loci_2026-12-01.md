# PREREG: assembled loci that look alike are gene families (register 2021, 2026-12-01)

## Current state
Registered before any result. Script `bench/o2_truth/lookalike.py`, workspace `r2021_lookalike`.
RUN 2026-12-01 (job 4528060, 6 min): C3 holds; C1, C4 fail on both samples; C2 fails on A119b. Result in the register row; tables `r2021_lookalike/{a1,wtc1}.{m,u}.txt`, post hoc `posthoc.txt`, `posthoc_coding.txt` (written after the result), page builder `build_page.py`.

## Question (user, for the advisor)
After assembly, compare spliced and unspliced loci with each other by a minimap2 self-alignment: are two loci that look alike
members of one gene family? This is the premise of the `families` stage (it feeds the family variation graph), tested here
directly and without MCL, the exon-sharing gate or SD damping.

## Method
- One sequence per assembled locus (`PREFIX.families.gtf`): unspliced locus = its longest single exon; spliced locus = the exons
  of its most-reads spliced transcript joined. Interspersed repeats written as N (`chm13v2.0.fa.repeats.bed`).
- minimap2 `-c -X -x asm20 -k15 -w10 -N 200 -p 0.05`, all against all.
- ALIKE (definition of row 1957, not tuned here): aligned bases >= 30% of the shorter sequence's non-repeat bases and >= 200.
- Truth: `annot_related/chm13.related` (Compara paralogues, pseudogene parents, copies of one source gene, related groups).
  Pairs overlapping on the genome or on one annotated gene are set aside; pairs with an unannotated locus are not judged.
- Samples: A119b (`r1920_mono_from_primaries/real_a1/g`; the families stage was tuned on it, this test uses none of its
  settings) and WTC11 r1 (`r2015_editing_fold_v2/wtc1/g`). Both human on CHM13: no other species has this truth.

## Claims, each on both samples
- C1 alike => family: of judged alike pairs, annotated relatives >= 0.80.
- C2 dose: the relatives' share does not fall (tolerance 0.02) from one bin of "share of the shorter sequence aligned" to the
  next (bins 0-0.1, 0.1-0.3, 0.3-0.5, 0.5-0.8, 0.8-1; bins with >= 100 judged pairs).
- C3 control: of 20,000 random pairs of annotated loci, relatives < 0.01 and alike < 0.01.
- C4 family => alike: of annotated pairs of the recent classes (recent paralogue, pseudogene of, copies of one source) with both
  genes assembled, alike >= 0.80. Older paralogues are reported, not judged.

## Predictions
C3 holds. C2 holds. C1 holds for spliced-spliced pairs but FAILS pooled (about 0.7) because pseudogenes without a parent in the
truth count as unrelated; without those it holds. C4 holds narrowly (row 1957 measured 0.86 on a selected set); older
paralogues under 0.3.

## Described, not judged
The same test without repeat masking; pair kinds (spliced-spliced, spliced-unspliced, unspliced-unspliced) separately.
