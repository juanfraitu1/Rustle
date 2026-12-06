# Pre-registration, row 2175 (exploratory): a member leaves when its protein AND its own exons both say it is a partner (2026-12-06)

User, 2026-12-06 (question dialog, after the mouse result of row 2174): keep trying for a general rule. Written before
any table of this rule was made. Workspace `r2175_veto_and_share`; `bench/denovo_eval/veto_and_share.py`,
`bench/o2_truth/member_share.py` (row 2137 form, cut 0.5), veto tables of rows 2168 / 2171 / 2174.

## What the three species showed
The stage's unrelated pairs are of two kinds. (a) A family gene joined with a fusion partner or neighbour (human:
GOLGA with MTPAP, NPIP with PKD1, NBPF with NOTCH2NL): the partner shares only the fused part. (b) Family members
the truth does not pair (gorilla LOC genes, mouse Gm and zinc-finger genes): they share the whole gene. A general
rule must remove (a) and leave (b) alone. Row 2170's guard (0.97 identity) does not tell them apart: an old real
member (mouse Zfp931, 21 true pairs lost) has no 0.97 tie either.

## Rule
A locus leaves its stage family only when BOTH hold:
1. its protein lies in another protein family than most protein-carrying loci of the family (veto of row 2168);
2. under half of its own exons are aligned to any other member of the family (`member_share.py`, cut 0.5, the
   stage's own bar; a member without any exon alignment is not judged, as in row 2137).
Each line alone is closed (rows 2136 / 2137: exon share alone removes half the judged members and fails recall;
rows 2168 / 2169: the veto alone loses real members). The conjunction is new; no number is new.

## Standing of this row
Exploratory: every sample has been seen under one of the two lines, and no unseen sample exists. Nothing becomes a
default on this row; a rule that passes here still needs a fresh sample before any claim of confirmation.

## Claims
Human (A119b, HG002, WTC11 r1 to r3, testis; stage -> rule, simiiform level; each on at least 5 of 6):
- X1 recall falls by at most 0.01 (the bar row 2170 failed).
- X2 the share of pairs related by no source falls to at most 0.75 of the stage's.
- X3 precision rises by at least 0.02.
Other species (gorilla OR6737, KB3781, testis; mouse adrenal, cortex, heart; all six):
- X4 recall at the young level (ape / mouse) falls by at most 0.01 and at the wider level (simiiform / rodent) by at
  most 0.01: the rule does no harm where there is nothing to remove.

## Predicted
X1 holds (fewer loci leave than under row 2170). X4 holds (Zfp931 shares its exons with its cluster). X2 holds on 4
or 5. X3 fails: the conjunction removes fewer false pairs than row 2170, gain +0.01 to +0.02.

## Reading
X1 to X4 hold: a general candidate; goes to the user with the exploratory standing, to be tested on a fresh sample.
X1 and X4 hold, X2 or X3 fail: safe everywhere but too small a gain; closed as a default, kept as a description of
which false pairs are partners. X1 or X4 fails: even two lines lose real members; I stop on removal rules.
