# Differential isoform usage: Rustle and other tools (written 2026-12-29 before any run of this folder)
Comparison for a page. No default of Rustle is judged or changed. Every result below goes on the page whichever way it falls.
Two choices make up a differential-usage analysis: (1) transcripts and counts: FLAIR, IsoQuant, Rustle, StringTie, each without annotation, from the same alignments, own multimapper switch on, own count per library;
(2) the test: DEXSeq, DRIMSeq, edgeR diffSplice, satuRn, `rustle usage`. Full grid 4 x 5. `rustle usage` is satuRn's model written in Rust, not a new method: said on the page.
Same filter for all tables (`rustle usage prep`: >= 5 reads in >= 2 libraries, gene with >= 2 such transcripts, >= 10 reads per library). Call = FDR <= 0.05 and usage difference >= 0.1.
Reported for satuRn and `rustle usage`: the FDR after the empirical-null step (their default) and the plain BH FDR.
StringTie counts = coverage x transcript length / mean read length (prepDE's formula).

A. Planted switches. Real library -> pages/comparison/jobs/quant/sim.py (molecule structure, errors and noise of the real reads; isoforms = annotation + chains seen in >= 5 whole reads, no tool's output), 6,000,000 molecules, two pools:
 cells = the 12 pooled LRGASP human libraries (GRCh38, GENCODE v38), testis = A119b (CHM13, RefSeq). Molecules dealt to 3 v 3 libraries, three deals per pool: 0, 10, 30 % of the eligible genes switch.
 Eligible: two spliced isoforms with >= 60 molecules each (10 per library). Switch: expected usage change of the pair 0.15-0.6. Every deal: gene amount differs between conditions for half of the genes (log2 sd 1), replicate noise 0.25 (gene) and 0.2 (isoform), natural log sd.
 One assembly per tool and pool (the pool is the same in all deals), counts per library.
 Scores per gene: found = switched genes with a call / all switched genes (same denominator for all tools); false share = genes called without a switch / genes called. Called transcript -> truth gene by identical intron chain, else most shared introns, else none (= false).
B. Real, H1 stem cells v endoderm, LRGASP cDNA-PacBio 3 v 3 (existing pooled runs of the four tools). Independent measurement: Illumina 2 x 100 of the same six biosamples (ENCSR588EJX, ENCSR266XAJ), STAR + rMATS-turbo 4.4.0 with GENCODE v38, junction counts.
 B1 per rMATS event (SE, A5SS, A3SS, MXE, RI): PSI from each tool's transcript counts (transcripts with the junctions of one form / both forms; >= 10 reads in >= 2 replicates of each condition). At events that change in short reads (FDR <= 0.05, |dPSI| >= 0.1): evaluable events, same direction, Pearson r. At events that do not (FDR > 0.5, |dPSI| < 0.05, >= 20 short reads per replicate): share with |dPSI| >= 0.1 in the tool.
 B2 per gene with a call: the event with the tool's largest |dPSI| whose two forms are both in the tested transcripts: short reads significant and same direction / significant and opposite / not significant; genes without such an event counted apart.
C. Real spike-ins with known mixes: sequins, nanopore cDNA GSE172421 (H1975 v HCC827, 3 v 3), PacBio Kinnex LongBench PRJNA1171488 (5 lines mix A v 3 lines mix B). Reads of chrIS + chr20 + chr21 + chr22 only (changed from chr17 + chr19 before any run: 4.6 M reads a library there), so that all four tools can be run. Truth: 28 switched, 38 unchanged genes. Found, false, and how many had a tested transcript.
D. No difference expected: replicates of one condition split 2 v 1 (WTC11, H1, endoderm, three splits each): genes called per test.
Known before: the empirical step returns no call when many genes truly differ (rows 2338, 2345, 2349); on whole nanopore libraries it found 0 of 9 testable switched sequin genes, plain FDR 6 of 9 (row 2345).
Expected: A at 10 %: Rustle and IsoQuant counts lead on false share; tests differ less than counts. A at 30 %: satuRn / rustle default lose calls. B1: direction agrees at > 0.9 of the changed events for all tools.
Example genes (rule set before looking): genes with a call by `rustle usage` (plain FDR) whose event changes the same way in short reads, both forms carried by a tested Rustle transcript whose intron chain is a GENCODE v38 transcript of one protein-coding gene;
the three with the largest min(|usage change|, |short-read dPSI|), one gene per name.
