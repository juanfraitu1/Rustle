# PREREG row 2123: a protein on every transcript of a family, checked on Yoo's protein-supported copies (2026-12-04)

User goal (2026-12-04): "every assembled transcript of a multi-copy family carries its coding region and protein
under the same ID, with a column saying where the frame came from", so the RNA families can be compared copy by
copy with the protein-based families of Yoo and Makova; step 3 of it: "test it on a truth before trusting it".
Written before the tool has run on any ape. Workspace `r2123_transcript_proteins`; `tools/transcript_proteins.py`
and `bench/pan_graph/yoo_proteins.py` at the commit of this document.

## Seen (human only, not evidence)
ORFanage alone on the human testis run of row 2087: a CDS on 0.67 of the transcripts outside a family, 0.30 of
the 20,504 inside one. Of the 14,324 without: 2,808 share a locus with a transcript that has one, 4,519 sit in a
family with a coding locus elsewhere (611 loci), 6,997 in a family with none. The tool was written on this run:
family transcripts annotated 6,180, sibling 3,104 (median 0.77 of the sibling's protein length), open frame
5,241 (median 139 aa: many will be chance frames of non-coding RNA), none 5,979. 129 s.

## Rule (frozen; the header of the tool is the full statement)
`frame_source` per transcript: `annotated` (ORFanage, the species' own RefSeq annotation as template) else, for
family transcripts, `sibling` (miniprot of the family's annotated proteins on the transcript, first ATG to the
stop of the window holding the hit) else `open_frame` (longest ATG-to-stop, at least 100 aa) else `none`.

## Truth
Yoo 2025 Table VIII.38, chimpanzee, bonobo, gorilla (the testis runs of row 2087, never given to this tool).
A copy = one gene row. Marked = `***` (over 80 % homologous to the human copy) or `XXX` (ancestral): 27 copies
(JMJD7-PLA2G4B / PLA2G4B 18, LRPAP1 9). Unmarked gene rows = the contrast (MAPKBP1, SPTBN5, DOK7, HGFAC, some
JMJD7-PLA2G4B, LRPAP1-9; about 74). A copy's transcripts overlap its interval by half of the shorter; its protein
is the longest among them; `full` = at least 0.90 of the longest human RefSeq protein of the row's gene.

## Claims
- **P1:** at least 0.50 of the 27 marked copies yield a full protein. Predicted: FAILS, 0.30 to 0.50 (a copy needs
  a full-length transcript in testis; the readthrough gene is long).
- **P2:** the unmarked copies yield a full protein at most half as often as the marked ones (shares over all
  copies of each kind). Predicted: holds.
- **P3:** of the marked copies with at least one transcript, at least 0.60 yield a full protein. Predicted: holds
  narrowly (0.55 to 0.75).
Description, not judged: by species and gene; the frame source of the full proteins, and the copies that are full
only through `sibling` or `open_frame` (what the tool adds over the annotation); the counts of each source per
species; run time.

## Cost
Three species in one job, limit 40 min (human: 129 s). Reaching it = FAILS as not runnable.

## Limits stated beforehand
Length against the human protein is not identity: a long chance frame would count (unlikely at these lengths, not
excluded). 27 marked copies, two families, one tissue. The ape annotation already holds most of these copies, so
the test mostly checks that the frame is carried over, less the sibling route. The half-overlap rule lets a
readthrough transcript count for a neighbouring gene row. `***` was assigned by Yoo against the human copy; an
unmarked copy can still code for a shorter protein.
