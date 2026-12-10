# Two uses of Rustle beyond assembly: unannotated family members, splicing differences between species (2026-12-10)

Rows 2316 and 2317. Plans written before the data were looked at: `PREREG_unannotated_members_2026-12-10.md`,
`PREREG_splice_depth_2026-12-10.md`. Six testis libraries (human A119b on CHM13, gorilla, chimpanzee, bonobo, Sumatran
and Bornean orangutan), rerun with one recipe at today's defaults (`all` + `proteins`) in workspace
`r2316_unannotated_members/TAG/g.*`. No default was changed. Everything that passes is a candidate that awaits the user.

## Summary

| Use | Claim | Verdict |
|---|---|---|
| 1. Unannotated family members | a transcribed locus without a gene, placed in a named family, is a real gene copy with that family name | The name is right in 0.80 of the cases that can be judged and far better than plain alignment, but only about one held-out member in five (apes) to three (human) is returned, and one call in three is repeat sequence. A report, not a gene finder. |
| 2. Splicing differences between species | a junction one species lacks can be told from low depth | Holds. With the depth rule, single-copy orthologs agree in 0.959 of the judged cases (0.350 below the rule), and sister species agree more than other pairs. 49 junctions pass that are not explained by which copies a species has. |

## Part 1: expressed unannotated family members (row 2316)

Call = transcribed locus with no annotated gene on either strand that the families stage (multi-copy family) or the
protein stage (gene family) puts in a family with at least one named member. Tool:
`bench/pan_graph/unannotated_members.py` (a report over the existing stage tables; no new stage).

### Step (a): counts with the RefSeq annotation (description)

| Species | Transcribed loci | No annotated gene | Calls | Spliced | Multi-copy family | Gene family (protein) | Repeat-dominated |
|---|---|---|---|---|---|---|---|
| Gorilla | 20,824 | 1,159 | 50 | 48 | 35 | 15 | 12 |
| Chimpanzee | 19,749 | 961 | 28 | 28 | 18 | 10 | 6 |
| Bonobo | 19,041 | 1,565 | 41 | 39 | 32 | 9 | 19 |
| Sumatran orangutan | 33,156 | 5,765 | 291 | 238 | 225 | 66 | 80 |
| Bornean orangutan | 29,117 | 3,200 | 80 | 62 | 68 | 12 | 31 |
| Human (CHM13 RefSeq) | 65,390 | 10,008 | 296 | 247 | 172 | 124 | 113 |

Repeat-dominated = half or more of the exon bases inside RepeatMasker repeats. Repeat tables: UCSC for CHM13,
GenomeArk RepeatMasker for the four apes with a table; gorilla used the table already in the workspace.

### Step (b): how independent the two ape annotations are

Ape RefSeq is NCBI Gnomon (RNA and protein evidence on the ape genome itself). CAT is a projection of human GENCODE
(transMap, Liftoff) plus AUGUSTUS. The methods differ, but both lean on human genes, so a gene missing in human tends
to be missing in both. On CHM13 both available annotations are projections of the same human gene set, so they are not
independent there; the human test is leave-one-gene-out on A119b instead (each expressed gene's own annotation hidden
in turn). HG002 was not run.

### Step (c): the registered bars

| Bar | Result | Verdict | Prediction |
|---|---|---|---|
| U1 precision of the family name >= 0.80 (five apes, both directions pooled) | 205 of 260 = 0.788. CAT visible, RefSeq as judge: 193 of 241 = 0.801. RefSeq visible, CAT as judge: 12 of 19 (below 30 calls, reported only) | FAILS pooled by 0.012; holds in the one direction with enough calls | wrong (said holds, about 0.85) |
| U2 held-out expressed members returned with the right name >= 0.50 | 205 of 1,127 = 0.182 (CAT visible 193 of 822 = 0.235; RefSeq visible 12 of 305 = 0.039) | FAILS | right (said fails, about 0.35; lower than that) |
| U3 repeat-dominated calls of step (a) <= 0.20 | 261 of 786 = 0.332 (apes alone 148 of 490 = 0.302) | FAILS | wrong (said holds) |
| U4 not below plain alignment | precision 0.788 against 0.500 (81 of 162); returned right 0.182 against 0.072 (81 of 1,127) | HOLDS on both | half wrong (said the returned share would fail) |
| L1 human leave-one-out, precision >= 0.80 | 10,032 of 12,393 = 0.809 | HOLDS | right (said about 0.90; lower) |
| L2 human, returned with the right name >= 0.50 | 10,032 of 27,439 = 0.366 | FAILS | wrong (said holds) |
| L3 human, not below plain alignment | precision 0.809 against 0.405 (1,466 of 3,619); returned right 0.366 against 0.053 | HOLDS | half wrong, as U4 |

Right = the held-out gene symbol is related (HGNC group or Ensembl paralogue) to at least half of the family's named
members. Counting a relation to any named member, precision is 0.858 (apes) and 0.880 (human).
Baseline = the locus transcript aligned to the annotated transcripts of the same genome (minimap2 `asm20`, best gene
wins); Amendment 1 of the plan (found on an outside sample before the test data): secondaries kept down to 0.1 of the
best, genes overlapping the locus do not count.

### What may be said

- "For an expressed locus without a gene, the family tables name its family, right four times in five, where plain
  DNA alignment to the annotation is right half the time and returns far fewer." Supported on apes and human.
- Most of the reach comes from the protein stage in human (10,541 of 12,393 leave-one-out calls).

### What may not be said

- Not "finds the unannotated members of a family": two thirds to four fifths of held-out expressed members are not
  returned.
- Not "the calls are genes": one call in three is repeat-dominated, and the 786 real calls (step a) have no truth.
  With RefSeq visible only 19 ape calls could be judged at all.
- The baseline is DNA alignment, as the goal specified. A protein-level search (miniprot or blastx against annotated
  proteins) is the stronger rival and was not run.

### Product (d)

One table per sample: `r2316_unannotated_members/out/TAG.refseq.tsv` (locus, place, strand, spliced, reads, repeat
share, family, tier, named members, nearest named member, identity, call). Made by
`unannotated_members.py run PREFIX GENOME.fa OUT --annot GFF --hgnc ... --paralogs ... [--repeats BED]`; opt-in, not a
pipeline stage. Limit: "nearest named member" is filled only when the transcript aligns to a named member at the DNA
level, so most protein-tier calls have the family names but no nearest member.

## Part 2: splicing differences between species told from depth (row 2317)

Tool: `bench/pan_graph/splice_depth.py` on graphs built by `gene_graph.py`, junctions by position
(`graph_compare.Graph`). A junction of copy A carried to copy B is judged in B only when the splice site is in B's DNA
(GT / GC .. AG) and the expected reads E (A's share of the junction x B's reads spanning the intron) reach E0. Judged
and absent = B lacks the junction.

### Calibration on single-copy orthologs (212 controls of row 2270, split by name hash)

| Step | Result | Verdict | Prediction |
|---|---|---|---|
| E0 on the calibration half (117 genes) | 8 expected reads (agreement 0.958; 0.949 at 5) | registered rule | wrong (said 5) |
| D1 agreement on the test half (83 genes) >= 0.95 | 13,189 of 13,750 = 0.959 | HOLDS | right |
| D2 judged share of units with the site >= 0.25 | 13,750 of 21,517 = 0.639 | HOLDS | right (said about 0.35) |
| D3 agreement below E0 lower by >= 0.10 | 2,715 of 7,767 = 0.350 | HOLDS | right |

So at enough depth an ortholog uses the other species' junction 96 times in 100; below the rule, 35 in 100. A missing
junction below the rule says nothing about splicing.

### Families

Fresh, in the registered hash order (first six with 4 to 100 members): VCX, PMS2, RGPD, SSX, ANKRD36, PAGE. Seen
(row 2087): CT47A, XAGE, LRPAP1, MAPKBP1, SPTBN5, SPATA31, TBC1D3.

| Family | Copies | Junctions | Pass | Pass, not explained by copy content | Raw differences | Judged as lacking |
|---|---|---|---|---|---|---|
| VCX | 40 | 4 | 0 | 0 | 0 | 0 |
| PMS2 | 73 | 160 | 6 | 4 | 246 | 49 |
| RGPD | 68 | 270 | 32 | 13 | 479 | 236 |
| SSX | 81 | 81 | 14 | 11 | 178 | 62 |
| ANKRD36 | 45 | 197 | 12 | 3 | 264 | 73 |
| PAGE | 22 | 29 | 1 | 1 | 42 | 5 |
| CT47A (seen) | 25 | 4 | 0 | 0 | 9 | 0 |
| XAGE (seen) | 19 | 12 | 0 | 0 | 17 | 0 |
| LRPAP1 (seen) | 23 | 35 | 3 | 3 | 82 | 45 |
| MAPKBP1 (seen) | 30 | 62 | 4 | 4 | 104 | 25 |
| SPTBN5 (seen) | 36 | 70 | 1 | 1 | 225 | 8 |
| SPATA31 (seen) | 73 | 83 | 12 | 3 | 218 | 56 |
| TBC1D3 (seen) | 89 | 239 | 29 | 6 | 588 | 166 |

Pass = at least one species uses the junction and at least one lacks it by the rule. "Explained by copy content" = a
species that uses the junction also has a judged copy without it, so the difference may be which copies a species has.
In the fresh families 784 of 1,209 raw differences (0.65) are not judged (predicted about two thirds).

| Bar (fresh families) | Result | Verdict | Prediction |
|---|---|---|---|
| F1 sister species in the same state >= 0.80 | 373 of 417 = 0.894 (chimpanzee / bonobo 200 of 218 = 0.917; the two orangutans 173 of 199 = 0.869) | HOLDS | right |
| F2 sisters above other pairs by >= 0.05 | 0.894 against 533 of 701 = 0.760 | HOLDS | right, and for the orangutans too (said Pan) |

Seen families (description): sisters 305 of 363 = 0.840, other pairs 0.831. Human against the orangutans is the lowest
pair everywhere (0.68 to 0.74); the human library is by far the deepest, a possible depth effect the rule does not
remove.

### Junctions that pass and are not explained by copy content (49)

Full tables with the intron of every species: `r2317_lineage_splicing/{fresh,seen}.junctions.tsv`.

| Family | Junction | Uses | Lacks (site present, expressed) | Not judged | Intron in one species that uses it |
|---|---|---|---|---|---|
| PMS2 | j59 | GGO PTR | HSA PPA | PPY PAB | `gene-PMS2@NC_073230.2:14168623-14170076:+` |
| PMS2 | j66 | HSA PPA PPY | GGO | PTR PAB | `PMS2@chr7:6116995-6120221:-` |
| PMS2 | j77 | PPA PAB | HSA GGO | PTR PPY | `gene-LOC117978413@NC_073255.2:82590293-82592533:-` |
| PMS2 | j123 | HSA PPA PPY | GGO | PTR PAB | `PMS2@chr7:6095557-6096361:-` |
| RGPD | j18 | PTR PPA | HSA | GGO PPY PAB | `gene-LOC112208197@NC_072410.2:20632798-20633467:-` |
| RGPD | j24 | PPY PAB | HSA | GGO PTR PPA | `gene-LOC129030225@NC_072385.2:40368696-40370160:+` |
| RGPD | j28 | PPY PAB | HSA | GGO PTR PPA | `gene-LOC129030225@NC_072385.2:40370279-40370813:+` |
| RGPD | j71 | PTR PPA PAB | HSA | GGO PPY | `gene-LOC129135439@NC_072410.2:16439813-16441208:+` |
| RGPD | j95 | HSA GGO PTR PPA | PPY | PAB | `RGPD2@chr2:87787066-87794105:-` |
| RGPD | j111 | PPY PAB | HSA GGO PTR PPA |  | `gene-LOC129021018@NC_072393.2:2686583-2688087:+` |
| RGPD | j151 | PTR PPY | HSA GGO | PPA PAB | `gene-LOC736102@NC_072410.2:16021556-16023071:+` |
| RGPD | j153 | PTR PPY | HSA GGO | PPA PAB | `gene-LOC736102@NC_072410.2:16023192-16025600:+` |
| RGPD | j255 | PTR PPA | HSA | GGO PPY PAB | `gene-LOC129135413@NC_072410.2:15156731-15157843:+` |
| RGPD | j257 | PPA PPY PAB | HSA | GGO PTR | `gene-LOC129397113@NC_073261.2:17918421-17919310:-` |
| RGPD | j259 | PTR PPA | HSA | GGO PPY PAB | `gene-LOC129135413@NC_072410.2:15157887-15158314:+` |
| RGPD | j261 | PPY PAB | HSA | GGO PTR PPA | `gene-LOC129030494@NC_072385.2:26641874-26642804:-` |
| RGPD | j264 | PPY PAB | HSA | GGO PTR PPA | `gene-LOC129030494@NC_072385.2:26638746-26641697:-` |
| SSX | j23 | PTR PPA | HSA GGO PPY | PAB | `gene-SSX2IP@NC_072398.2:146386734-146392985:+` |
| SSX | j24 | PPA PAB | HSA PTR | GGO PPY | `gene-SSX2IP@NC_073249.2:142251867-142260044:+` |
| SSX | j25 | HSA PTR PPA PPY PAB | GGO |  | `SSX2IP@chr1:84520790-84530554:-` |
| SSX | j27 | HSA PPY PAB | GGO PTR PPA |  | `SSX2IP@chr1:84511210-84530554:-` |
| SSX | j32 | PTR PPA | GGO PPY | HSA PAB | `gene-SSX2IP@NC_072398.2:146393256-146396500:+` |
| SSX | j33 | PPA PAB | HSA PTR PPY | GGO | `gene-SSX2IP@NC_073249.2:142260202-142261640:+` |
| SSX | j35 | HSA PAB | PTR PPA | GGO PPY | `SSX2IP@chr1:84511210-84520739:-` |
| SSX | j36 | GGO PTR PPA PAB | HSA | PPY | `gene-SSX2IP@NC_073224.2:155322416-155322795:+` |
| SSX | j54 | HSA PPY PAB | GGO PTR PPA |  | `SSX2IP@chr1:84495986-84496228:-` |
| SSX | j56 | GGO PPY PAB | HSA | PTR PPA | `gene-SSX2IP@NC_073224.2:155337791-155343109:+` |
| SSX | j57 | HSA PPY PAB | GGO PTR PPA |  | `SSX2IP@chr1:84492392-84495857:-` |
| ANKRD36 | j108 | GGO PPY PAB | HSA | PTR PPA | `gene-ANKRD36C@NC_073236.2:33732693-33744093:-` |
| ANKRD36 | j116 | PPA PPY | HSA | GGO PTR PAB | `gene-LOC103785882@NC_073261.2:30871224-30877182:+` |
| ANKRD36 | j133 | GGO PTR PPA | PAB | HSA PPY | `gene-ANKRD36C@NC_073236.2:33706967-33707058:-` |
| PAGE | j21 | HSA PAB | PPY | GGO PTR PPA | `PAGE3@chrX:54557059-54557692:-` |
| LRPAP1 | j2 | PPY PAB | GGO PPA | HSA PTR | `gene-XRCC2@NC_072379.2:151725133-151733401:-` |
| LRPAP1 | j6 | PPY PAB | GGO PPA | HSA PTR | `gene-XRCC2@NC_072379.2:151721755-151724871:-` |
| LRPAP1 | j17 | PTR PPA | HSA GGO PPY PAB |  | `gene-LRPAP1@NC_072401.2:3913479-3915256:-` |
| MAPKBP1 | j10 | PTR PPY | HSA PAB | GGO PPA | `gene-LOC112207651@NC_072416.2:88329708-88329822:+` |
| MAPKBP1 | j13 | HSA PTR | GGO PPA PPY PAB |  | `MAPKBP1@chr15:39628333-39628516:+` |
| MAPKBP1 | j41 | PPA PPY | HSA | GGO PTR PAB | `gene-MAPKBP1@NC_073265.2:31054694-31056170:+` |
| MAPKBP1 | j49 | HSA PTR | GGO PPA PPY | PAB | `MAPKBP1@chr15:39625992-39626741:+` |
| SPTBN5 | j64 | PTR PPA | PAB | HSA GGO PPY | `gene-LOC107969093@NC_072408.2:7028995-7029372:+` |
| SPATA31 | j7 | PTR PPA | HSA | GGO PPY PAB | `gene-LOC749550@NC_072409.2:76899459-76899827:-` |
| SPATA31 | j60 | PPY PAB | HSA | GGO PTR PPA | `gene-LOC129043567@NC_072386.2:71578534-71579079:+` |
| SPATA31 | j82 | HSA PPY | PTR PPA | GGO PAB | `SPATA31A1@chr9:39369364-39370216:+` |
| TBC1D3 | j6 | HSA PTR | PPY PAB | GGO PPA | `USP6@chr17:5031644-5034794:+` |
| TBC1D3 | j46 | HSA PTR | PPY PAB | GGO PPA | `TBC1D3E@chr17:39052666-39053765:-` |
| TBC1D3 | j117 | PPY PAB | HSA | GGO PTR PPA | `gene-LOC129017774@NC_072392.2:22212650-22219322:+` |
| TBC1D3 | j135 | PPA PPY PAB | HSA | GGO PTR | `gene-USP6@NC_073268.2:12773234-12773526:+` |
| TBC1D3 | j147 | PPY PAB | HSA | GGO PTR PPA | `gene-USP6@NC_072392.2:4989312-4989879:+` |
| TBC1D3 | j195 | PPY PAB | HSA | GGO PTR PPA | `gene-LOC129017774@NC_072392.2:22196618-22197508:+` |

### Two examples (pictures in `r2317_lineage_splicing/fig/`, drawn with `locus_view.py`)

1. LRPAP1 j17, single-copy gene. Chimpanzee and bonobo use a second acceptor about 65 bases inside the exon
   (chimpanzee intron NC_072401.2:3913479-3915256, a clear share of 326 reads). Human (1,660 reads), gorilla and both
   orangutans have the site and none use it.
2. RGPD j111. Both orangutans splice NC_072393.2:2686583-2688087; human, gorilla, chimpanzee and bonobo have the site
   and reads on the upstream exon but skip to an exon further on. Weaker picture: most human reads there are secondary
   alignments (multi-copy region).

### What the comparison cannot do (d)

It compares species through a family, not copy with copy: which ape copy corresponds to which human copy inside a
multi-copy family is not known (row 2193 failed; copy grouping across apes is not re-offered). A pass therefore says
"this species has the site, expresses a copy carrying it, and does not use it", not "the ortholog of copy X lost the
junction". One testis library per species: a difference between individuals or cell mix cannot be told from a species
difference. Passing junctions were not checked in a second individual.
