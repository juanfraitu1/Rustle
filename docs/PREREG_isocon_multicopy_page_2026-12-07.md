# PREREG row 2197: IsoCon as a sixth tool on the multi-copy comparison page (pilot on one sample)

Written 2026-12-07 before any IsoCon run on these genes. Advisor: IsoCon should be on the graphs of the page
"Assembler comparison at multi-copy genes" (row 1941), at least where no guide is used (IsoCon has no guided mode).
User: pilot on one sample first, keep the results cached.

## Current state
Registered, job submitted for the chimpanzee testis sample (`PTR_mm`). No result yet.

## Why a new run
IsoCon was run only on a 34-gene panel per sample (row 1872). The page scores every multi-copy gene (2,330 in chimpanzee).
IsoCon takes one read pool per gene, not a library.

## Procedure
Workspace `isocon_multicopy/` (`run.sbatch`, `iso_score.py`). Per gene of row 1941's set (`r1941_multicopy_pages/sets/PTR_mm.genes.tsv`,
tier 0.90; 0.98 is a subset): pool = every read with a primary or secondary record on the gene's span (`isocon_targets.py pool`,
as row 1872); IsoCon 0.3.3 `pipeline` at its defaults, 60 minutes per gene at most; all final candidates aligned to the genome
(minimap2 splice:hq, primary only) and scored exactly as the other tools on the page (gffcompare gene, whole intron chain
against RefSeq, `score.py`'s rule). Sensitivity with IsoCon shown is over the transcripts found by any tool, IsoCon included.
Cache: a pool and a finished gene folder are never redone.

## Descriptive, no bar. Prediction
IsoCon writes more distinct intron chains at these genes than Rustle (1,232), fewer of them match RefSeq than Rustle's
primary-only 480, precision below 0.20.

## Limits known beforehand
- IsoCon is told where each gene is (the pool comes from the RefSeq gene span); the assemblers are not.
- A read on two genes' spans is in both pools, so a sequence can be reported twice; chains are counted once.
- Genes that fail or run out of time are counted and listed, not hidden.
- One sample. The other eleven are the user's call after the cost is known.

## Result of the pilot (job 4556634, 36 minutes on one node; IsoCon itself 24 minutes for 2,246 genes, 423,565 reads, none failed)
Chimpanzee testis, multi-copy genes, tier 0.90 (0.98): IsoCon 1,097 (548) distinct chains, 336 (161) match RefSeq, precision 0.306
(0.294). Rustle primary only: 1,232 chains, 480 correct, 0.390. The union of correct chains grows 594 -> 604 (tab 1).
Prediction: right on "fewer correct than Rustle"; WRONG on "more chains than Rustle" and on "precision below 0.20".
Kept as `PTR_mm/iso.mc.json`, `score.mc.txt`, `isocon.mc.gtf`.

## Extension written before it ran (2026-12-07): the genome-wide page
The user named the page afterwards: the genome-wide comparison (public slug 5392b613), tabs 1, 3, 4, 5 (no guide).
Same sample, same procedure on EVERY RefSeq gene with at least 2 reads on its span (`run.sbatch`, set `all`; the finished
multi-copy genes are reused). Two additions: a pool above 5,000 reads is cut to 5,000 (the reads with the smallest MD5 of
their name; listed in `capped.tsv`); scoring is the page's own `artifact_refresh_2026-12-01/score.py` with IsoCon as a sixth
set, once per tab (sensitivity over the union with IsoCon in it).
Prediction: IsoCon has fewer correct chains than bambu (13,835) and a precision between 0.25 and 0.40.
Limit added: IsoCon sees no read outside a RefSeq gene span, so it cannot report an unannotated locus; a deep gene is seen at 5,000 reads.

## Result of the genome-wide run (2026-12-07, jobs 4556851 + 4556861, chimpanzee testis)
- Fix during the run: RefSeq gene-level records carry `gene_id ""`; such genes are named by their transcript_id
  (42,213 genes instead of 34,055). The first job lacked about 8,000 of them; the second job added them from the cache.
- 38,372 genes with candidates, 0 failed, 4 pools cut to 5,000 reads. Cost: 6.6 node-hours for the two jobs
  (329,378 IsoCon slot-seconds); all four tabs are scored from the same IsoCon set.
- IsoCon: 32,221 distinct multi-exon chains, 12,550 match RefSeq, precision 0.3895. Sensitivity 0.4655 (tab 1, union 26,962).
  Unions with IsoCon: pri 26,962 (26,878 without), sec 27,042, tie 26,992, near 27,020.
- Prediction: fewer correct chains than bambu (13,835): HOLDS (12,550). Precision 0.25-0.40: HOLDS (0.39).
- **May be said:** given the RefSeq gene spans, IsoCon finds fewer RefSeq chains than every other tool on this sample
  at a precision between FLAIR's and Rustle's.
- **May not be said:** that this is IsoCon without annotation (it gets the gene spans, and sees no read outside them);
  anything about the other eleven samples.
- On the page (version 1796627477-675f): point + checkbox on tabs 1, 3, 4, 5, chimpanzee only. Cache: workspace
  `isocon_multicopy/PTR_mm/`; rerun = `sbatch -J PTR_mm run.sbatch all` (finished genes are skipped).
