# GOAL: one method the advisor can read and the pipeline can run (written 2026-12-03 for `/goal`)

## Current state
Not started. What exists, all from 2026-12-02 / 03 (rows 2074-2091):
- Results: a close assembly places 97-99.5% of a human's family reads where the own genome does (rows 2079, 2085, 2086);
  per-read re-assignment loses to the primary on both truths (rows 2088-2090); copy label `supported` holds on planted
  data (rows 2074, 2075).
- Pipeline, opt-in, default unchanged: `RUSTLE_O2_PSV=1` (row 2075), `RUSTLE_O2_READ_CLASS=1` (row 2091).
- Pages: "Extra copy expression" and "Reads on two gene copies" (private artifacts), a page draft on the close assembly
  (`r2085_one_rule/page_draft`). None seen rendered by me; none in `advisor_share`.
- Documents: N22 of `docs/ADVISOR_QUESTIONS.md` (rows 2088-2091 not in it yet), two HANDCHECK documents,
  `docs/GOAL_close_assembly_2026-12-03.md`.
- Uncommitted: rows 2080-2091 and everything above since commit cc92d067.

## Goal
Turn this into one method, written once, that runs through the pipeline on real samples and that the advisor can follow
from a single page. No new experiment except the three checks named below.

**Step 1. Commit what exists.** Own files by explicit path, the shared files checked for other sessions' lines.
Done when the working tree holds none of this line's files.

**Step 2. The two switches through the driver on deep real samples.** Run stage `o2` with `RUSTLE_O2_PSV=1` and
`RUSTLE_O2_READ_CLASS=1` on HG002 and on gorilla KB3781 (so far: planted sets through the driver, HG002 only by calling
the tools directly). Pre-registered: the stage finishes, the files and columns exist, the run with the switches off is
byte-identical to the stored run, time and memory are written down. Also: on a BAM without `=`/`X` in the CIGAR both
tools must refuse with a message (today that case is untested and could label everything `identical` / `shared`).
Done when both samples pass and the refusal is tested.

**Step 3. Two loose ends, one verdict each.**
- The SMN pattern on the graph page (217 reads: SMN1 base at the first difference, SMN2 after): is that sequence on
  HG002's own haplotypes? Yes -> the page says so; no -> the page is corrected.
- The pages: render each one (a headless browser if the cluster has one, otherwise the user looks) and fix what is
  broken. Done when each page has been seen at desktop and phone width.

**Step 4. The method, written once.** `docs/METHOD_read_assignment.md`: the procedure in order (align with alternatives;
clear reads to the primary; reads with no difference to every identical place; contested reads kept and marked; copy
labels; family columns; array level inside arrays; recurrent sequences the reference lacks), each step with the row that
supports it, the number, the sample, and what is left out. One table of what was tried and closed. N22 updated with rows
2088-2091 and pointing to this document; every older document that quotes a superseded figure carries its correction
note. Done when a reader can find the source row of every number in it.

**Step 5. One page for the advisor, then the share.** One visual page: the method as a flow, the close-assembly result,
the families where it fails, the SMN graph as the worked example. Then copy the page, the method document and the
result tables to `advisor_share` with a neutral README, and STOP: the sync is run by hand only when the user says so.
Done when the folder is ready and the user has been asked.

## Rules
- No new method, rule or family set. The three checks of steps 2 and 3 are pre-registered rows; a failure is reported
  and fixed as a defect of the tool, not tuned away.
- Closed lines stay closed: per-read re-ranking (PSV, own alleles, difference counting, clustering), a family-wide error
  background, a contradiction label, the family-wise layer, graph alignment as a method.
- Every figure names the individual, the reference and the share of reads left out; inside arrays "right" is the array.
- No pipeline default changes. `docs/ADVISOR_QUESTIONS.md` never goes to `advisor_share`.
- Commit at the end of each step, own files by explicit path; push once at the end of step 4 (see the open points).
- Stop and ask if a step needs more than one node for 6 hours, a download, or a decision listed below.

## Finished when
The tree is committed and pushed, both switches have run through the driver on HG002 and KB3781, the method document
and N22 agree with each other, the page has been seen rendered, and `advisor_share` is prepared and waiting for the
user's word to sync.

## Open before starting (the user's call)
- Commit at the end of each step and push at the end of step 4, without asking each time? (Until now: only when asked.)
- Should either switch become a default once step 2 passes, or stay opt-in?
- HLA class I: in the family set or reported apart (it is two thirds of the chimpanzee's family reads).
- Which samples the advisor page should name beside HG002.
