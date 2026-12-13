"""Figure 4 — what happens to the simulated reads the aligner cannot place (MAPQ 0), one bar per sample; the full
UpSet of every sample is the supplementary Figure 4s.

Reads are simulated from every catalog copy with a spliced sequence of >= 300 bp in a family of >= 2 copies (the copy's
own spliced sequence; the read name records the source copy), mapped to the whole genome with the shipped minimap2
settings, and assigned by `copy_assign --families` (default output: one result per read and family) and
`--union-certificate` (the union test). Genome-wide on every sample (docs/archive/2026-09/PREREG_genome_wide_copy_assignment_2026-09-25.md;
cfg `copies_scope genome`), or the development tables (`copies_scope dev`: human A119b chr16 catalog, gorilla OR6737 chr20
(NC_073244.2) catalog). Samples and species are never pooled.

Main figure (fig4_assignability): per sample, the MAPQ-0 reads split into five fates (_copies.FATES, fixed in the
pre-registration), scored within the read's source family, which only the simulation knows; beside the bar, the
counts a user can apply (default output, union test) and the NM-identical twins.

Supplement (fig4s_assignability_upset): one UpSet per sample over ALL simulated reads; each read sits in exactly one
column (its exact combination of sets); bars are stacked by the identity band of the read's source copy to its most
similar directly aligned copy (figlib.IDENTITY_BANDS; the top band, "100%*", is identity over the aligned segment,
which covers >= 50% of the shorter copy, not full-length identity). Sets (_copies.SET_LABEL; verdicts from
`bench/score.py reads --per-read`):
  unique      the aligner's primary has MAPQ > 0 (copy_assign's gate leaves these to the aligner)
  mapq0       the primary has MAPQ 0: the aligner could not choose a placement
  not_scored  MAPQ 0 but no result for the read in the default output
  identical   0 decisive sites over every placement the read has (the union run's result for its source family)
  family_psv  >= 1 decisive site (a PSV or splice junction where the candidate copies differ) in its source family
  assigned    assigned in its source family's result (not origin-rejected); the simulation selects that result
  correct     ... to the source copy (or a catalog copy at the same locus: score.py reads' locus rule)
"""
from __future__ import annotations

import collections
from pathlib import Path

import figlib
import _copies

META = {
    "id": "fig4",
    "title": "Fate of the simulated reads the aligner cannot place, per sample",
    "claim": ("Development tables (human A119b chr16 catalog; gorilla OR6737 chr20 catalog): scored within the "
              "read's source family (known only in simulation), the copy-assignment test made no wrong call where it "
              "assigned: 163 of the 1,263 human MAPQ-0 reads, all to the source copy (21 source copies; 153 through a "
              "decisive site, 10 with a single candidate copy). 858 of the 1,263 come from copies identical to a "
              "sibling over the aligned segment, and 1 of them is assigned. The outputs a user can apply do not "
              "reproduce this: the default output is correct for 60 of the 648 MAPQ-0 reads it assigns, and the "
              "union test assigns none, because 1,255 of the 1,263 have an NM-identical twin at another locus. "
              "Gorilla chr20: 30 MAPQ-0 reads from three copies, none assigned. The genome-wide tables of all six "
              "samples replace these numbers (docs/archive/2026-09/PREREG_genome_wide_copy_assignment_2026-09-25.md)."),
    "tables": ["fig4_assignability_upset"],
}
TABLE = "fig4_assignability_upset"
PROVISIONAL = ("provisional: from the recorded 2026-09-23/24 run (copies_sim h16*/g44*, hash-seeded simulation); "
               "make.py data regenerates with the stable seed and current defaults")

# ================================================================ data
def build(cfg: dict, data_dir: Path, force: bool = False, recorded: bool = False):
    """Regenerate `fig4_assignability_upset` (HEAVY unless cached: _copies.collect; genome scope = every sample's
    genome-wide simulation and sharded copy_assign runs, bounded per call — re-run until it finishes).

    recorded=True tabulates the recorded runs in cfg['copies_sim_dir'] instead (development / provisional tables)."""
    rows, notes, inputs = [], [], {}
    for runs, logs, reads in _copies.collect(cfg, force=force, recorded=recorded):
        sid, scope = runs["sample"], runs["catalog_scope"]
        notes += _copies.run_notes(runs, reads, logs)
        notes += _summary_notes(runs, reads)
        rows += _copies.upset_rows(reads, scope)
        inputs.update({f"{sid}_sim_bam": f"{runs['sim']}.bam", f"{sid}_catalog": runs["catalog"],
                       f"{sid}_assignments_default": f"{runs['copies']}.assignments.tsv",
                       f"{sid}_assignments_union": f"{runs['u2']}.assignments.tsv",
                       f"{sid}_score_reads_copies": logs["copies"], f"{sid}_score_reads_u2": logs["u2"],
                       f"{sid}_per_read_copies": logs["copies_per_read"], f"{sid}_per_read_u2": logs["u2_per_read"]})
    notes += [
        "one row per (sample, exact set combination, outcomes, twin state, aligner outcome, identity band); n_reads "
        "counts simulated reads; catalog_scope = genome (the sample's genome-wide copy catalog) or the one contig of "
        "a development catalog",
        "sets: unique = primary MAPQ > 0; mapq0 = primary MAPQ 0; not_scored = MAPQ 0 and no result for the read in "
        "the default output; identical = the union run's result for the read's source family has 0 decisive sites; "
        "family_psv = the default run's result for the source family has >= 1 decisive site (a PSV or splice junction "
        "covered by the read at which the candidate copies differ); assigned = that result is 'assigned' and not "
        "origin-rejected (scored within the source family, which only the simulation knows); correct = assigned to "
        "the source copy or a catalog copy at the same locus (overlap >= 50% of the shorter span, score.py reads' "
        "rule); own_row = the default output has a result for the read in its source family; the test sets are 0 "
        "for MAPQ > 0 reads (the gate does not score them); all from score.py reads --per-read",
        "foreign_claim = an assigned result of the default output names a locus other than the source's (score.py "
        "reads --per-read wrong_locus_rows > 0; the union test removes these)",
        "any_outcome / union_outcome (MAPQ-0 reads; 'na' otherwise) = the verdict a user can apply: any assigned "
        "result of the default output / of the union run (score.py reads ANY: correct, wrong, conflict = two loci "
        "claimed, abstain, not_scored = no result)",
        "twin (MAPQ-0 reads; 'na' otherwise) = _copies.twin_state over every alignment of the read (-F 2052): nm_twin = an "
        "alignment not overlapping the source copy has the best alignment score and the NM of the source-copy "
        "alignment; as_tie_nm_differs = alignments elsewhere reach the best score, none with that NM; "
        "no_equal_as_elsewhere = the source copy holds the best score alone; true_below_best = the best score is "
        "elsewhere; no_true_placement = no alignment overlaps the source copy",
        "aligner_primary = the catalog copy with the largest raw overlap of the primary alignment's reference span: "
        "true_copy (the source copy's locus) / other_copy / outside_catalog / unmapped",
        "identity_band = figlib.identity_band(max_family_identity of the source copy): its identity to the most "
        "similar directly aligned copy of its family; the top band 'identical' = 100% over the aligned segment, "
        "which covers >= 50% of the shorter copy, not full-length identity",
    ]
    if recorded:
        notes.insert(0, PROVISIONAL)
    return figlib.write_table(TABLE, _copies.UPSET_HEADER, rows, generator="figures/fig_assignability.py build()",
                              inputs=inputs, notes=notes, data_dir=data_dir)


def _summary_notes(runs: dict, reads: list[dict]) -> list[str]:
    """Counts the caption quotes that are not a sum of table rows: copies simulated / passed to copy_assign, the
    source copies behind the assigned reads, and the twin_state tally."""
    def rows(path):
        with open(path) as fh:
            return [l.rstrip("\n").split("\t") for l in list(fh)[1:] if l.strip()]
    sid = runs["sample"]
    used, cat = rows(f"{runs['sim']}.copies_used.tsv"), rows(runs["catalog"])
    s = (f"{sid}: simulated {len(used)} copies ({sum(int(r[6]) for r in used)} reads; spliced sequence >= 300 bp in "
         f"a family of >= 2 copies); catalog passed to copy_assign {len(cat)} copies in {len({r[0] for r in cat})} "
         f"families")
    if runs.get("source_catalog"):
        src = rows(runs["source_catalog"])
        s += (f"; source catalog {runs['source_catalog']}: {len(src)} copies in {len({r[0] for r in src})} families, "
              f"{len(src) - len(cat)} dropped (_copies.derive_catalog: not simulated and no simulated primary over the "
              f"span)")
    z = [r for r in reads if r["mapq"] == 0]
    asg = [r for r in z if r["assigned"]]
    sole = [r for r in asg if not r["family_psv"]]
    sole_copies = sorted({f"{r['family']}|{r['copy']}" for r in sole})
    tw = collections.Counter(r["twin"] for r in z)
    return [s,
            f"{sid}: assigned within the source family: {len(asg)} MAPQ-0 reads from "
            f"{len({(r['family'], r['copy']) for r in asg})} source copies; of them without a decisive site (a single "
            f"candidate copy): {len(sole)} reads from {len(sole_copies)} source "
            f"{'copy' if len(sole_copies) == 1 else 'copies'} ({', '.join(sole_copies[:20]) or 'none'}"
            f"{' ...' if len(sole_copies) > 20 else ''})",
            f"{sid}: twin state of the {len(z)} MAPQ-0 reads: " + "; ".join(f"{k} {tw[k]}" for k in _copies.TWIN_STATES)]


# ================================================================ per-sample tallies (both figures)
# ================================================================ main figure: fates
# ================================================================ supplement: one UpSet per sample
