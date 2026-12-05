"""fig2 — are the assembled transcripts real and complete? SQANTI3 structural categories and rules filter per method.

Tables (figures/data/):

  fig2_sqanti_categories  species, scope, tool, structural_category, category, n, n_total, frac
                          SQANTI3 QC structural_category counts per method; `category` folds them into
                          figlib.SQANTI_ORDER (FSM / ISM / NIC / NNC / Other = antisense, intergenic, genic,
                          genic_intron, fusion, moreJunctions); frac = n / n_total (all isoforms of the method).
  fig2_sqanti_filter      species, scope, tool, n_total, n_pass, pass_frac, n_fsm, fsm_frac, n_fsm_pass,
                          n_multiexon, n_fsm_multiexon, fsm_multiexon_frac
                          SQANTI3 rules filter (default JSON): PASS = filter_result "Isoform"; the multi-exon
                          columns count isoforms with > 1 exon (FSM share without mono-exon emission).
  fig2_sqanti_subcategories  species, scope, tool, structural_category, subcategory, n, n_multiexon, n_total,
                          n_total_multiexon, frac
                          SQANTI3 subcategories (completeness: FSM reference_match = both ends within 50 bp;
                          ISM 3prime_fragment = missing the reference's 5' exons); cited by the caption, not drawn.
  fig2_samples_categories, fig2_samples_filter   (supplementary; drawn as fig2s_samples) the same two tables with
                          `sample` (registry id), `label` and `tissue` first, for Rustle's two configurations on EVERY
                          sample of the registry, each against its own annotation (chimpanzee and orangutan: the RefSeq
                          GFF3 converted by gff_to_gtf, assembly.annotation_gtf).

  fig2_guided_categories, fig2_guided_filter   (supplementary; ONLY when a sample has an annotation-guided StringTie /
                          FLAIR GTF registered, samples.tsv stringtie_guided_gtf / flair_guided_gtf; drawn as
                          fig2g_guided) the samples tables' columns plus `mode` (annotation-guided), guided tools only.
                          Never in a panel with the annotation-free methods; no Rustle row (Rustle has no
                          annotation-guided transcript assembly; docs/archive/2026-09/PREREG_guided_transcript_comparison_2026-09-25.md).

Mode: every method of the main and samples tables is ANNOTATION-FREE (de novo): Rustle assemble (reads + genome),
StringTie -L without -G, FLAIR collapse without annotation (flair correct skipped), IsoSeq collapse; the figure says so
and prints "guided comparison: not available (guided StringTie/FLAIR GTFs not supplied)" until fig2_guided_* exist.

Methods: the SAME transcript GTFs as fig1 (assembly.ensure_arm), restricted to the same GENOME-WIDE scope (every
contig the sample's annotation covers; _sqanti.sqanti_contigs). The main tables hold every sample with the three lab
baselines (assembly.benchmark_samples: gorilla_OR6737, human_A119b), five methods each (cfg['fig2_arms'] narrows);
`species` there is the panel key (gorilla, human).

Heavy steps build() runs (foreground, serial, cached per contig under ${work}/fig2/<sample>/<contig>/; the genome and
annotation cuts are shared by samples on the same genome and annotation, _sqanti.reference_home):
  * the methods' GTFs (assembly.ensure_arm; never re-assembles: a stale assembly raises, run `make.py runs` first)
  * SQANTI3 QC + rules filter per sample x method x contig (x part of <= fig2_chunk_tx transcripts), in this order:
    Rustle's two configurations on every sample, then StringTie, FLAIR and IsoSeq collapse on the benchmark samples;
    an interrupted build resumes at the first uncached call. Every cached product carries a `.key` sidecar (source
    path, size, mtime; the SQANTI3 install and version) and is redone when it changes.
Options: `fig2_part` = all (default) | samples (only the supplementary tables: Rustle on every sample) | main |
guided (only the annotation-guided tables; `all` includes them when a guided GTF is registered);
`figs_budget_s` / `fig2_budget_s` bound one call (exit 75 = run again); `figs_plan=1` prints every SQANTI3 call still
to run with an estimated wall time, and runs nothing.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import figlib
import _sqanti as S

META = {
    "id": "fig2",
    "title": "SQANTI3 structural categories and rules filter per method (the same GTFs as Figure 1, all "
             "annotation-free)",
    "claim": "Annotation-free (de novo) comparison: Rustle assemble (reads + genome), StringTie -L without -G, FLAIR "
             "collapse without annotation (flair correct skipped), IsoSeq collapse; guided comparison: not available "
             "(guided StringTie/FLAIR GTFs not supplied). "
             "SQANTI3 5.5.4 against the RefSeq annotation, on the Figure 1 GTFs (current tables: gorilla chr20, chr22 "
             "and chrY, i.e. NC_073244.2, NC_073246.2 and NC_073248.2, and human chr20-22; genome-wide after the "
             "rebuild): Rustle's two configurations have the highest full-splice-match (FSM) share and rules-filter "
             "PASS share of the five methods in both species (point estimates; gorilla FSM 39.8% default / 39.9% "
             "primary alignments only vs StringTie 36.6%, FLAIR 21.8%, IsoSeq collapse 12.1%; PASS 79.3 / 79.5% vs "
             "75.0, 59.8, 49.4%; human FSM 17.0 / 17.5% vs 13.5, 4.7, 3.2%; PASS 59.9 / 63.5% vs 48.3, 29.0, 27.8%), "
             "and the FSM order holds among multi-exon transcripts only (gorilla 39.9 / 39.9% vs 36.8, 22.6, 13.5%; "
             "human 17.3 / 18.7% vs 14.8, 6.4, 3.8%). IsoSeq collapse has the most FSM transcripts in both species "
             "(3,414 and 5,376 vs Rustle's 1,931 and 2,531) and FLAIR slightly more than Rustle in human (2,572). "
             "Completeness is mixed: more of Rustle's FSMs than StringTie's match both reference ends within 50 bp "
             "(gorilla 42.1 vs 35.0%, human 26.8 vs 22.5%; FLAIR 37.9% in human), but Rustle has more 3'-fragment "
             "ISMs, transcripts missing the reference's 5' exons (7.2 vs 3.7% of transcripts in gorilla, 5.8 vs 1.5% "
             "in human). Human FSM shares are low for every method; on multi-exon transcripts FSM counts the same "
             "thing as Figure 1's intron-chain precision, so the independent evidence is the intergenic share "
             "(9.6-20.9% of every human method vs 1.2-5.7% in gorilla): the gap lies in the library-annotation pair, "
             "not in one method. Supplementary (fig2s_samples, after the rebuild): Rustle's two configurations on all "
             "six samples.",
    "tables": ["fig2_sqanti_categories", "fig2_sqanti_filter", "fig2_sqanti_subcategories"],
    # drawn as fig2s_samples / fig2g_guided when present (built by the same `make.py data fig2`; the guided tables
    # only when an annotation-guided GTF is registered)
    "supplementary_tables": ["fig2_samples_categories", "fig2_samples_filter", "fig2_guided_categories",
                             "fig2_guided_filter"],
}


# SQANTI3 cost model for the plan (fit to the 36 recorded per-contig QC calls of 2026-09-25: 170-21,462 isoforms,
# 5.7-274 s; "SQANTI3 complete in X sec" of the qc logs): QC low/high = 5 s + 6 / 13 ms per isoform; the rules
# filter 3 s + 0.7 ms per isoform
QC_S = ((5.0, 0.006), (8.0, 0.013))
FILTER_S = (3.0, 0.0007)


class _Plan:
    def __init__(self):
        self.rows, self.lo, self.hi, self.n = [], 0.0, 0.0, 0

    def add(self, key, tool, contig, part, n_iso, what):
        lo = QC_S[0][0] + QC_S[0][1] * n_iso + FILTER_S[0] + FILTER_S[1] * n_iso
        hi = QC_S[1][0] + QC_S[1][1] * n_iso + FILTER_S[0] + FILTER_S[1] * n_iso
        self.rows.append((key, tool, contig, part, n_iso, what, lo, hi))
        self.lo, self.hi, self.n = self.lo + lo, self.hi + hi, self.n + n_iso


_TID_LINE = re.compile(r'transcript_id "([^"]*)"')


def count_by_contig(gtf, contigs) -> dict:
    """{contig: distinct transcript ids} of a GTF on `contigs` (plan mode; reads the file once)."""
    import gzip
    want = set(contigs)
    ids: dict = {c: set() for c in contigs}
    opener = gzip.open if str(gtf).endswith(".gz") else open
    with opener(gtf, "rt") as fh:
        for line in fh:
            c = line.split("\t", 1)[0]
            if c in want:
                m = _TID_LINE.search(line)
                if m:
                    ids[c].add(m.group(1))
    return {c: len(v) for c, v in ids.items()}


def build_sample(cfg: dict, key: str, tools: list[str], *, force=False, budget=None, plan=None):
    """SQANTI3 QC + rules filter of `tools` for one sample, one contig at a time -> {tool: merged tally}, inputs.
    With `plan` (a _Plan) nothing runs: the calls still to run are recorded with their isoform counts."""
    import assembly
    import samples

    contigs = S.sqanti_contigs(cfg, key)
    home = S.reference_home(cfg, key)
    root = figlib.work_dir(cfg, "fig2") / key
    href = figlib.work_dir(cfg, "fig2") / home
    cdir = {c: root / c for c in contigs}  # per-contig cache: valid for any contig set that contains the contig
    hdir = {c: href / c for c in contigs}
    row = samples.get(cfg, key)
    inputs, tallies_of = {}, {}
    if plan is None:
        for d in list(cdir.values()) + list(hdir.values()):
            d.mkdir(parents=True, exist_ok=True)
        genome = {c: S.subset_genome(row["fasta"], [c], hdir[c] / "genome.fa", force=force) for c in contigs}
        ref = S.sqanti_references(assembly.annotation_gtf(cfg, key), {c: hdir[c] / "ref.gtf" for c in contigs},
                                  force=force)
    else:
        genome = {c: hdir[c] / "genome.fa" for c in contigs}
        ref = {c: hdir[c] / "ref.gtf" for c in contigs}
    inputs[f"{key} genome"] = row["fasta"]
    inputs[f"{key} annotation"] = assembly.annotation_gtf(cfg, key, plan_only=plan is not None) or row["annotation_gff"]
    chunk = int(cfg.get("fig2_chunk_tx", "25000"))
    for tool in tools:
        if plan is not None:
            src = assembly.arm_source(cfg, key, tool, check=False)
            if not Path(src).exists():
                plan.rows.append((key, tool, "-", "-", 0, f"no GTF yet: {src}", 0.0, 0.0))
                continue
            counts = None
            for c in contigs:
                d = cdir[c]
                iso = d / f"{tool}.gtf"
                cached = iso.exists() and all(
                    S.qc_cached(cfg, part, ref[c], genome[c], d / f"qc_{tool}{sfx}", tool)
                    and S.filter_cached(cfg, d / f"qc_{tool}{sfx}" / f"{tool}_classification.txt",
                                        d / f"filt_{tool}{sfx}", tool)
                    for part, sfx in _parts_of(iso, chunk))
                if cached:
                    continue
                if counts is None:
                    counts = count_by_contig(src, contigs)
                n = counts.get(c, 0)
                if n:
                    k = -(-n // chunk)
                    per = -(-n // k)   # chunk_gtf's part size
                    for i in range(k):
                        plan.add(key, tool, c, i if k > 1 else "", min(per, n - i * per), "SQANTI3 QC + filter")
            continue
        # the methods are shared provisioning (fig1/fig3): --force recomputes SQANTI3, never the assemblies
        src = assembly.ensure_arm(cfg, key, tool, force=False)
        iso = S.split_gtf(src, {c: cdir[c] / f"{tool}.gtf" for c in contigs}, force=force)
        inputs[f"{key} {tool} gtf"] = src
        tallies = []
        for c in contigs:
            if S.n_transcripts(iso[c]) == 0:
                tallies.append(dict(S.EMPTY_TALLY))
                continue
            # large methods run in parts of <= fig2_chunk_tx transcripts (per-isoform results; parts sum exactly)
            parts = S.chunk_gtf(iso[c], chunk, force=force)
            for k, part in enumerate(parts):
                sfx = "" if len(parts) == 1 else f".part{k}"
                qdir, fdir = cdir[c] / f"qc_{tool}{sfx}", cdir[c] / f"filt_{tool}{sfx}"
                if budget is not None and (force or not S.qc_cached(cfg, part, ref[c], genome[c], qdir, tool)):
                    budget.check(f"SQANTI3 QC of {key} {tool} {c}{sfx}")
                qc = S.run_qc(cfg, part, ref[c], genome[c], qdir, tool, force=force)  # heavy
                if budget is not None and (force or not S.filter_cached(cfg, qc["classification"], fdir, tool)):
                    budget.check(f"SQANTI3 rules filter of {key} {tool} {c}{sfx}")
                filt = S.run_filter(cfg, qc, fdir, tool, force=force)
                tallies.append(S.tally(qc["classification"], filt))
                inputs[f"{key} {c} {tool}{sfx} classification"] = qc["classification"]
                inputs[f"{key} {c} {tool}{sfx} rules filter"] = filt
        tallies_of[tool] = S.merge_tallies(tallies)
    return tallies_of, inputs


def _parts_of(iso: Path, chunk: int):
    """[(part path, suffix)] of a per-contig GTF as chunk_gtf would cut it (plan mode: nothing is written)."""
    n = S.n_transcripts(iso)
    if n <= chunk:
        return [(iso, "")]
    k = -(-n // chunk)
    return [(iso.with_name(f"{iso.stem}.part{i}.gtf"), f".part{i}") for i in range(k)]


def scope_text(cfg: dict, key: str) -> str:
    return "genome-wide" if S.is_genome_wide(cfg, key) else ",".join(S.sqanti_contigs(cfg, key))


def work_order(cfg: dict, part: str) -> list[tuple[str, str]]:
    """(sample key, method) in the order the SQANTI3 calls run: Rustle's two configurations on every sample first
    (cheap; the supplementary figure), then the lab baselines of the benchmark samples."""
    import assembly
    main, everyone = assembly.benchmark_samples(cfg), assembly.all_samples(cfg)
    if part == "guided":
        return guided_order(cfg)
    first = [(k, t) for t in S.RUSTLE_ARMS for k in (everyone if part in ("all", "samples") else main)
             if t in S.arms(cfg, k)]
    rest = [(k, t) for t in S.DEFAULT_ARMS if t not in S.RUSTLE_ARMS for k in main if t in S.arms(cfg, k)] \
        if part in ("all", "main") else []
    return first + rest + (guided_order(cfg) if part == "all" else [])


def guided_order(cfg: dict) -> list[tuple[str, str]]:
    """(sample key, guided tool) of the annotation-guided path; [] until the user registers a guided GTF."""
    import assembly
    return [(k, t) for k in assembly.guided_samples(cfg) for t in assembly.guided_tools(cfg, k)]


def build(cfg: dict, data_dir: Path, force: bool = False):
    import assembly
    import samples

    part = (cfg.get("fig2_part") or "all").strip().lower()
    if part not in ("all", "samples", "main", "guided"):
        raise ValueError(f"fig2_part must be all, samples, main or guided, not {part!r}")
    print(f"[fig2] {assembly.guided_status(cfg)}", file=sys.stderr)
    order = work_order(cfg, part)
    if assembly.plan_only(cfg):
        plan = _Plan()
        for key in dict.fromkeys(k for k, _ in order):
            build_sample(cfg, key, [t for k, t in order if k == key], plan=plan)
        print("sample\tmethod\tcontig\tpart\tisoforms\tunit\test_s_low\test_s_high")
        for r in plan.rows:
            print("\t".join(f"{x:.0f}" if isinstance(x, float) else str(x) for x in r))
        print(f"TOTAL\t{len(plan.rows)} call(s)\t\t\t{plan.n}\t\t{plan.lo:.0f}\t{plan.hi:.0f}  "
              f"(= {plan.lo / 3600:.1f}-{plan.hi / 3600:.1f} h)")
        return
    budget = assembly.Budget(cfg, "fig2", force)
    tallies, inputs = {}, {}
    for key, tool in order:
        t, i = build_sample(cfg, key, [tool], force=force, budget=budget)
        tallies[(key, tool)] = t[tool]
        inputs.update(i)
    if part in ("all", "main"):
        cat_rows, filt_rows, sub_rows = [], [], []
        for key in assembly.benchmark_samples(cfg):
            scope = scope_text(cfg, key)
            for tool in S.arms(cfg, key):
                t = tallies[(key, tool)]
                cat_rows += S.category_rows(key, scope, tool, t)
                filt_rows.append(S.filter_row(key, scope, tool, t))
                sub_rows += S.subcategory_rows(key, scope, tool, t)
        write_tables(cfg, data_dir, cat_rows, filt_rows, sub_rows,
                     {k: v for k, v in inputs.items() if k.split(" ")[0] in assembly.benchmark_samples(cfg)})
    if part in ("all", "samples"):
        scat, sfilt = [], []
        for key in assembly.all_samples(cfg):
            row = samples.get(cfg, key)
            lead = [row["id"], assembly.sample_label(cfg, key), row["tissue"]]
            for tool in [a for a in S.RUSTLE_ARMS if (key, a) in tallies]:   # fig2_arms may leave an arm out
                t = tallies[(key, tool)]
                scat += [lead + r for r in S.category_rows(row["species"], scope_text(cfg, key), tool, t)]
                sfilt.append(lead + S.filter_row(row["species"], scope_text(cfg, key), tool, t))
        write_samples_tables(cfg, data_dir, scat, sfilt, inputs)
    gorder = guided_order(cfg) if part in ("all", "guided") else []
    if gorder:
        gcat, gfilt = [], []
        for key, tool in gorder:
            row = samples.get(cfg, key)
            lead = [row["id"], assembly.sample_label(cfg, key), row["tissue"], assembly.MODE_GUIDED]
            t = tallies[(key, tool)]
            gcat += [lead + r for r in S.category_rows(row["species"], scope_text(cfg, key), tool, t)]
            gfilt.append(lead + S.filter_row(row["species"], scope_text(cfg, key), tool, t))
        write_guided_tables(cfg, data_dir, gcat, gfilt,
                            {k: v for k, v in inputs.items()
                             if any(re.search(rf"(^| ){t}(\.part\d+)?( |$)", k) for _, t in gorder)})


SAMPLES_LEAD = ["sample", "label", "tissue"]


def write_samples_tables(cfg, data_dir, cat_rows, filt_rows, inputs):
    import assembly
    notes = [_sqanti_note(cfg), "supplementary: Rustle's two configurations on every registry sample, each against its "
             "own annotation (chimpanzee and orangutan: RefSeq GFF3 converted with gff_to_gtf); mode: "
             + assembly.MODE_DENOVO + " (Rustle assemble, reads + genome); scope genome-wide = "
             "every contig the annotation covers (human: all but chrM); never pooled across samples or species"] \
        + [f"{k}: {S.reference_home(cfg, k)}'s per-contig genome and annotation cuts" for k in assembly.all_samples(cfg)]
    gen = "figures/fig_sqanti.py build"
    figlib.write_table("fig2_samples_categories", SAMPLES_LEAD + S.CATEGORY_HEADER, cat_rows, generator=gen,
                       inputs=inputs, notes=notes, data_dir=data_dir)
    figlib.write_table("fig2_samples_filter", SAMPLES_LEAD + S.FILTER_HEADER, filt_rows, generator=gen, inputs=inputs,
                       notes=notes + ["n_multiexon / n_fsm_multiexon: isoforms (FSM isoforms) with more than one exon"],
                       data_dir=data_dir)


GUIDED_LEAD = ["sample", "label", "tissue", "mode"]


def write_guided_tables(cfg, data_dir, cat_rows, filt_rows, inputs):
    import assembly
    notes = [_sqanti_note(cfg), "mode: " + assembly.MODE_GUIDED + " (StringTie -G / FLAIR with the annotation, as "
             "supplied in samples.tsv); " + assembly.GUIDED_CAVEAT, assembly.RUSTLE_NO_GUIDED,
             "pre-registered: docs/archive/2026-09/PREREG_guided_transcript_comparison_2026-09-25.md; each sample against its own "
             "annotation, genome-wide; never pooled across samples or species"]
    gen = "figures/fig_sqanti.py build"
    figlib.write_table("fig2_guided_categories", GUIDED_LEAD + S.CATEGORY_HEADER, cat_rows, generator=gen,
                       inputs=inputs, notes=notes, data_dir=data_dir)
    figlib.write_table("fig2_guided_filter", GUIDED_LEAD + S.FILTER_HEADER, filt_rows, generator=gen, inputs=inputs,
                       notes=notes + ["n_multiexon / n_fsm_multiexon: isoforms (FSM isoforms) with more than one exon"],
                       data_dir=data_dir)


def _sqanti_note(cfg) -> str:
    return ("SQANTI3 " + S.sqanti_version(cfg) + ": per contig, sqanti3_qc.py --isoforms METHOD --refGTF REF "
            "--refFasta GENOME --report skip -t N; sqanti3_filter.py rules --sqanti_class ... --filter_gtf "
            "..._corrected.gtf --skip_report (default rules JSON); per-contig (and per-part) tallies summed")


def write_tables(cfg, data_dir, cat_rows, filt_rows, sub_rows, inputs, extra_notes=()):
    import assembly
    notes = [_sqanti_note(cfg),
             "reference: empty gene_id replaced by the record's transcript_id (gene-level RefSeq records)",
             "scope: " + "; ".join(f"{k} = {scope_text(cfg, k)}" + (f" (every annotated contig; left out for every "
                                                                    f"method: {', '.join(assembly.unannotated_contigs(cfg, k))})"
                                                                    if assembly.unannotated_contigs(cfg, k) else "")
                                   for k in assembly.benchmark_samples(cfg)),
             "methods: " + ", ".join(S.arms(cfg)) + " (the fig1 GTFs, assembly.ensure_arm)",
             "mode: " + assembly.MODE_DENOVO_METHODS + "; " + assembly.guided_status(cfg)] + list(extra_notes) \
        + [f"provisional: {k} restricted to {scope_text(cfg, k)} (development subset)"
           for k in assembly.benchmark_samples(cfg) if not S.is_genome_wide(cfg, k)]
    gen = "figures/fig_sqanti.py build"
    figlib.write_table("fig2_sqanti_categories", S.CATEGORY_HEADER, cat_rows, generator=gen, inputs=inputs,
                       notes=notes, data_dir=data_dir)
    figlib.write_table("fig2_sqanti_filter", S.FILTER_HEADER, filt_rows, generator=gen, inputs=inputs,
                       notes=notes + ["n_multiexon / n_fsm_multiexon: isoforms (FSM isoforms) with more than one exon "
                                      "(classification column `exons`); fsm_multiexon_frac = their ratio"],
                       data_dir=data_dir)
    figlib.write_table("fig2_sqanti_subcategories", S.SUBCATEGORY_HEADER, sub_rows, generator=gen, inputs=inputs,
                       notes=notes + ["SQANTI3 `subcategory` per structural category (FSM: reference_match = both "
                                      "ends within 50 bp of the reference transcript's; ISM: 3prime_fragment = "
                                      "missing the reference's 5' exons); n_multiexon = those with > 1 exon; "
                                      "frac = n / n_total (all isoforms of the arm)"],
                       data_dir=data_dir)


# ------------------------------------------------------------------------------------------------ caption numbers
def caption_numbers(data_dir=None) -> str:
    """Every number the caption quotes, read from the tables (`python3 figures/fig_sqanti.py summary`; light)."""
    data_dir = Path(data_dir or figlib.DATA_DIR)
    out = []
    cats = figlib.read_table("fig2_sqanti_categories", data_dir)
    filt = figlib.read_table("fig2_sqanti_filter", data_dir)
    try:
        subc = figlib.read_table("fig2_sqanti_subcategories", data_dir)
    except FileNotFoundError:
        subc = []

    def pct(a, b):
        return f"{100 * a / b:.1f}%" if b else "-"

    def block(tag, frows, crows, srows, key):
        for r in frows:
            k = r[key]
            n = int(r["n_total"])
            fold = {c: 0 for c in figlib.SQANTI_ORDER}
            fine = {}
            for c in crows:
                if c[key] == k and c["tool"] == r["tool"]:
                    fold[c["category"]] += int(c["n"])
                    fine[c["structural_category"]] = int(c["n"])
            sub = {(s["structural_category"], s["subcategory"]): int(s["n"]) for s in srows
                   if s[key] == k and s["tool"] == r["tool"]}
            n_fsm = int(r["n_fsm"])
            out.append(f"{tag} {k} ({r['scope']}) {r['tool']:>15}: n {n:,}  FSM {pct(n_fsm, n)} ({n_fsm:,})  PASS "
                       + (f"{100 * float(r['pass_frac']):.1f}%" if r["pass_frac"] else "-")
                       + f"  FSM multi-exon {100 * float(r['fsm_multiexon_frac']):.1f}%  "
                       + "  ".join(f"{c} {pct(v, n)}" for c, v in fold.items())
                       + f"  intergenic {pct(fine.get('intergenic', 0), n)}  genic_intron "
                         f"{pct(fine.get('genic_intron', 0), n)}"
                       + (f"  FSM reference_match {pct(sub.get(('full-splice_match', 'reference_match'), 0), n_fsm)}"
                          f" of FSM  ISM 3prime_fragment "
                          f"{pct(sub.get(('incomplete-splice_match', '3prime_fragment'), 0), n)}" if sub else ""))

    block("main", filt, cats, subc, "species")
    try:
        sf = figlib.read_table("fig2_samples_filter", data_dir)
        sc = figlib.read_table("fig2_samples_categories", data_dir)
        block("sample", sf, sc, [], "sample")
    except FileNotFoundError:
        pass
    try:
        gf = figlib.read_table("fig2_guided_filter", data_dir)
        gc = figlib.read_table("fig2_guided_categories", data_dir)
        block("guided (annotation-guided; given the annotation it is scored against; no Rustle counterpart)", gf, gc,
              [], "sample")
    except FileNotFoundError:
        out.append("guided: not available (guided StringTie/FLAIR GTFs not supplied)")
    return "\n".join(out)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="fig2: caption numbers from the tables (light)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sm = sub.add_parser("summary", help="print every number the caption quotes, from figures/data")
    sm.add_argument("--data", default=str(figlib.DATA_DIR))
    a = ap.parse_args(argv)
    if a.cmd == "summary":
        print(caption_numbers(Path(a.data)))


if __name__ == "__main__":
    main()
