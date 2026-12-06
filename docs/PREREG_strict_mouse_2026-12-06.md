# Pre-registration, row 2174: the strict family table on mouse, a species and samples no family row has used (2026-12-06)

Goal of 2026-12-05, false-pair half: the reduction rests on one fresh human sample that missed its precision bar by
0.001 (row 2171); every human sample is used and the gorilla truth cannot judge the rule. Written before the mouse
paralogue table was downloaded and before any mouse family run existed. Workspace `r2174_strict_mouse`.

## Material
- Reads already mapped on disk: mouse adrenal, cortex, heart (`reads/MMU/MMU_{adrenal,cortex,heart}_mm.bam`), genome
  `genomes/MMU/MMU.fa`, annotation `gencode.vM27.gtf`. No family stage has been run on any of them.
- Truth: Ensembl Compara within-species paralogues of mouse (BioMart `mmusculus_gene_ensembl`, the query of
  `fetch_paralogs.sh` with the species changed), genes by their own Ensembl ids (`pairscore.py --ids own`).
- Run: `tools/rustle_pipeline.sh all --gff gencode.vM27.gtf` as committed (fbaa5117), nothing set by hand.
  So this is also the missing run of `all` from reads to the strict table on a new sample.
Rule, numbers and scripts frozen as committed.

## Levels (fixed here, by rule, before the table is seen)
"Rodent level" = every last-common-ancestor taxon of the table from Mus musculus up to and including Rodentia (the
counterpart of the simiiform level). "Mouse level" = Mus musculus up to and including Murinae (counterpart of the ape
level). Wide = rodent level plus Glires, Euarchontoglires, Boreoeutheria, Eutheria.

## Claims (three samples; stage family -> strict table; a claim holds on at least 2 of 3)
- U1 recall at the rodent level falls by at most 0.02.
- U2 the share of pairs related by no source falls to at most 0.75 of the stage's.
- U3 precision at the rodent level rises by at least 0.02.
- U4 recall at the mouse level falls by at most 0.01.
A sample whose stage family has fewer than 30 predicted coding pairs or fewer than 10 unrelated pairs cannot judge U2
/ U3 and is reported as such (counted as not holding).

## Predicted
U1 and U4 hold. U2 holds on two. U3 fails: somatic mouse tissues have few multi-copy families and few fusion
partners, so there is little to remove.

## Reading
U1 to U4 hold: the false-pair reduction is confirmed on an independent species and the goal's last half is met.
U1 or U4 fails: the strict step loses members outside human and its default is put back to the user.
U1 / U4 hold, U2 or U3 fails: harmless on mouse, gain not shown; stated as such.
