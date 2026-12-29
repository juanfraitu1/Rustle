# Do deeper (targeted) libraries represent the Y ampliconic gene families better? (2026-12-29, user /goal)
Written before any count below. Descriptive work for a tab, no default changes, so no register row.
Seen before writing: molecule counts per targeted sample (asm/MOLECULES.txt: 27,965 unique reads = 10,600 molecules), 29 of 33 copies without a model in the
untargeted run gain one, r2596 family counts of the untargeted libraries.

## Libraries
Targeted: PRJNA911852, 8 individuals x 2 technical replicates (asm/SAMPLE/x.bam). Untargeted: PRJNA902025.
SAME ANIMAL in both: chimpanzee 8720-2, bonobo 5013, Sumatran orangutan 1991-51, Bornean orangutan 3405 -> the paired test uses only these four.
For chimpanzee and bonobo the whole deposited run (SRR22306524 / SRR22306523), the deepest untargeted library there is.
Different individuals (shown, not in the paired test): gorilla 2006-91 v OR6737, human A119c / A014a v A119b, chimpanzee 9423-1.
## Units
Copy = annotated Y ampliconic gene (yag_check.py, score.py merge). Unique read = primary, MAPQ > 0. Molecule = asm/molecules.py (same copy, same introns, both ends within
3 bases). SEEN = >= 5 unique molecules. Twin distance of a copy = bases of its longest annotated transcript that do not match at the best OTHER place in the genome
(minimap2 splice:hq): 0 = no full-length read can tell the two apart.
## Questions, measures, predictions
Q1 Is the targeted library deeper on these genes, in molecules and not only in reads? Prediction: 10-50 x in reads, much less in molecules.
Q2 Copies seen, targeted v untargeted, same animal. Prediction: more in 4 of 4.
Q3 Is it depth or the capture? Reads of the targeted library drawn down to the untargeted number of Y ampliconic molecules (20 draws): copies seen within 2 of the untargeted library.
Q4 Does depth help identical copies? Copies seen by twin distance (0 | 1-10 | 11-100 | > 100). Prediction: the gain is all at distance > 0; at 0 none. Share of tied reads does not move with depth.
Q5 Has it saturated? Copies seen and introns chains with >= 2 molecules against reads drawn (1/64 ... 1). Prediction: copies flatten, isoforms do not.
Q6 Assembly: copies with a transcript and chains equal to RefSeq, same draws, Rustle and StringTie (as a check that the answer is not one tool's).
Q7 Open look, no prediction, labelled as such: which copies carry the family's expression (replicates, individuals), pseudogenes, isoforms per copy, DAZ repeat exons, share per family
targeted v untargeted (does the capture keep proportions?), where off-target reads go.
## Limits known now
One tissue piece per library, PCR copies in the capture, annotation incomplete, ape RefSeq models partly made from the same animals' untargeted reads.

## Amendment 1 (after Q1-Q5 and a look at read lengths; the measure below was not computed before it was written)
Gene list changed: yag_check.py's lacked the ape pseudogenes and ape BPY2; the list of row 2596 fills the gap (all counts redone, first set was on the short list).
Seen: targeted reads are short (chimpanzee TSPY median 291 aligned bases v 1,100 untargeted, RBMY 492 v 1,887): 5' ends missing, 3' ends present.
Added question Q8: NEARLY FULL-LENGTH molecule = its exons cover >= 0.8 of the exon bases of an annotated transcript of its copy (pseudogene without transcript: of its exons).
Copies with >= 3 unique nearly full-length molecules, both libraries, same animal; tied share by read length within each library.
Prediction: the targeted library still shows more such copies in 4 of 4, by a smaller factor; tied share falls with length.

## Amendment 2 (after CHECK.txt): the main counts use SPLICED molecules only
Unspliced reads at pseudogenes mostly end at a run of A in the genome (human A119c 293 of 387): priming inside unspliced RNA or DNA, not a transcript of the copy.
All-reads counts are kept in Q.txt and given on the page as the second number.
