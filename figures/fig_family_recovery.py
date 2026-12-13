"""Figure 7 — family recovery by Rustle's two modes, de novo and guided.

A Rustle-internal comparison: the two MODES of Rustle, both grouped by the same family rule (MCL with `--min-exonic-bp
1 --min-shared-exon-frac 0.60`). De novo IS Rustle's one default de novo family definition (user decision 2026-09-25:
reads -> seeded assembly loci -> one representative per locus, its "positional exon sum" -> families; the families
copy assignment consumes); guided = the same rule on the annotated gene and pseudogene bodies. It is not a comparison
with other tools. The project goal is to reduce the difference between the modes.

References are EXTERNAL (docs/archive/2026-09/PREREG_genome_wide_families_2026-09-25.md, Amendment 1): Ensembl Compara families
(duplications within primates; human; the headline), Soto et al. 2025 (human; not independent of the exon threshold),
the NPIP reference set (human chr16, an inset) and Liftoff copy pairs (the Fig. 8 self-lift; every species; the de
novo mode only, since Liftoff's extra copies are unannotated by construction). Protein-homology families are a
secondary reference of the supplementary figure fig7s_protein_homology only.

Genome-wide version (default): one genome-wide run per mode (de novo per sample, six samples; guided per species, it
reads no RNA), scored with `family_score --chrom ALL --per-family --pairwise`.
(a) Pairwise sensitivity and precision; (b) one-to-one bipartite sensitivity, precision and F (pooled), genome minus
    development contigs (open ring: minus every contig used for a family decision); (c) reference families exact /
    partial / missed, per mode (Liftoff rows: copy pairs in one family).
(d) The same genome-wide run broken down by contig (Compara families, human), development and reused contigs marked:
    no contig was picked.
(e-g) Per-family F, de novo vs guided: human A119b and human testis against Compara, human A119b against Soto 2025.

Development version (`fig7_scope dev`, or `make.py data fig7 --recorded`): per-chromosome runs on human chr16, chr2,
chr6, chr8, chr10 and gorilla NC_073244.2, NC_073234.2 (tables fig7_summary, fig7_per_family), drawn by the same
module when the genome-wide tables are absent: the main figure from the Compara / Soto / NPIP rows (human), the
supplement from the protein-homology rows (secondary; human and gorilla).
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import figlib
import _families_recovery as R

GW_TABLES = ["fig7_gw_summary", "fig7_gw_contigs", "fig7_gw_per_family"]
GW_SUPPLEMENTARY = ["fig7_gw_compara_levels", "fig7_gw_bridge"]
DEV_TABLES = ["fig7_summary", "fig7_per_family"]


def _gw_ready(data_dir: Path) -> bool:
    return all((Path(data_dir) / f"{t}.tsv").exists() for t in GW_TABLES)


DEV_CLAIM = (
    "Development tables (per-chromosome runs of both modes on human chr16, chr2, chr6, chr8, chr10; a Rustle-internal "
    "comparison of its two modes, not a tool comparison), scored against Ensembl Compara families (duplications "
    "within primates, restricted to each chromosome), Soto 2025 (not independent) and the NPIP reference set; the "
    "numbers are printed by `python3 figures/fig_family_recovery.py summary` and quoted in captions/fig7.md. The "
    "protein-homology rows (human and gorilla) are a secondary reference in the supplementary figure. The "
    "genome-wide version (every sample; Liftoff copy pairs for every species) replaces these tables when it is "
    "built.")
GW_CLAIM = (
    "Genome-wide, every sample; a Rustle-internal comparison of its two modes, not a tool comparison (pre-registered "
    "claims F7.1-F7.4, docs/archive/2026-09/PREREG_genome_wide_families_2026-09-25.md, Amendment 1; the numbers are printed by "
    "`python3 figures/fig_family_recovery.py summary` and quoted in captions/fig7.md): Rustle's default de novo "
    "families per sample vs guided families per species against Ensembl Compara families (primates), Soto 2025 and "
    "the NPIP reference set (human), and Liftoff copy pairs (every species; de novo only), on the genome minus "
    "development contigs, with a per-contig breakdown.")

META = {
    "id": "fig7",
    "title": "Family recovery by Rustle's two modes (de novo vs guided; Rustle-internal, not a tool comparison)",
    "claim": GW_CLAIM if _gw_ready(figlib.DATA_DIR) else DEV_CLAIM,
    "tables": GW_TABLES if _gw_ready(figlib.DATA_DIR) else DEV_TABLES,
    "supplementary_tables": GW_SUPPLEMENTARY,
}
GEN = "figures/fig_family_recovery.py"
PROVISIONAL = ("provisional: make.py data fig7 --recorded, scored from the recorded runs of registers 988-1019 and "
               "1100/1101 (2026-09-20/23), which include no de novo arm on a held-out human chromosome and no guided "
               "arm on a gorilla contig; make.py data fig7 builds every arm with the current binaries and driver "
               "defaults")

TRUTH_ORDER = ["compara", "soto", "npip_u2", "referee"]


# ================================================================ data
def build(cfg: dict, data_dir: Path, force: bool = False, recorded: bool = False):
    """Genome scope (default): the genome-wide tables (build_genome; HEAVY units resumable, exit 75 = call again).
    Dev scope (`--set fig7_scope=dev`) or recorded=True: the per-chromosome tables (build_dev)."""
    if recorded or R.scope(cfg) == "dev":
        return build_dev(cfg, data_dir, force, recorded)
    return build_genome(cfg, data_dir, force)


def build_dev(cfg: dict, data_dir: Path, force: bool = False, recorded: bool = False):
    """Write fig7_summary and fig7_per_family (per-chromosome development tables).

    recorded=False (make.py data fig7): regenerate both modes on every substrate (HEAVY; _families_recovery.ensure_sources,
    cached under ${work}/fig7/). recorded=True (make.py data fig7 --recorded): score the recorded runs (seconds)."""
    w = figlib.work_dir(cfg, R.FIG) / ("recorded" if recorded else "current")
    w.mkdir(parents=True, exist_ok=True)
    cached = str(cfg.get("fig7_dev_cached", "")).strip().lower() in ("1", "true", "yes")
    src = (R.recorded_sources(cfg, w) if recorded else R.cached_sources(cfg, w) if cached
           else R.ensure_sources(cfg, w, force=force))
    status = {(sp, c): st for sp, c, st in R.substrates(cfg)}
    notes = ([PROVISIONAL] if recorded else []) + [src["source"]]
    inputs, summary, per_family = dict(src.get("extra_inputs", {})), [], []
    for (sp, c, mode), (clusters, how) in sorted(src["arms"].items(), key=lambda kv: _order(cfg, kv[0])):
        genes = src["genes"][(sp, c)]
        inputs[f"clusters_{sp}_{c}_{mode}"] = clusters
        inputs[f"genes_{sp}_{c}"] = genes
        for (sp2, c2, truth), tpath in sorted(src["truths"].items()):
            if (sp2, c2) != (sp, c):
                continue
            inputs[f"truth_{sp}_{c}_{truth}"] = tpath
            label = f"{sp}_{c}_{mode}_{truth}"
            fs = R.family_score(cfg, clusters, genes, tpath, c, label, w / f"{label}.family_score.txt")
            mine = R.score_arm(clusters, str(genes), tpath, c)
            R.check_against_family_score(mine, fs, label)
            summary.append([sp, c, status[(sp, c)], truth, mode, how, mine["truth_families"], mine["truth_genes"],
                            mine["clusters_total"], mine["loci_total"], mine["clusters_scored"], mine["pair_tp"],
                            mine["truth_pairs"], mine["pred_pairs"], mine["pair_sens"], mine["pair_prec"],
                            mine["matched"], mine["truth_genes"], mine["pred_members"], mine["sens"], mine["prec"],
                            mine["f"], mine["exact"], mine["touched"], fs.get("collapsed"), fs.get("no_locus")])
            for r in mine["per_family"]:
                per_family.append([sp, c, status[(sp, c)], truth, mode, r["family"], r["label"], r["flagship"],
                                   r["n_truth"], r["cluster"], r["hit"], r["n_pred"], r["sens"], r["prec"], r["f"],
                                   r["jaccard"]])
    built = {(r[0], r[1]) for r in summary}
    pending = [f"{sp} {c}" for sp, c, _ in R.substrates(cfg) if (sp, c) not in built]
    missing = sorted({f"{sp} {c} {m}" for (sp, c) in built for m in R.MODES
                      if (sp, c, m) not in src["arms"]})
    status_notes = [f"{sp} {c}: {R.STATUS_NOTE.get((sp, c), st)}" for sp, c, st in R.substrates(cfg)]
    common = notes + status_notes + [
        "not built (no arm): " + (", ".join(pending) if pending else "none"),
        "mode missing on a built substrate: " + (", ".join(missing) if missing else "none"),
        "denovo = loci assembled from the IsoSeq reads (driver default: also built from secondary alignments "
        "within 2% of the read's best score) -> "
        "rustle_pipeline.sh families (mcl_families --from-gtf --min-exonic-bp 1 --min-shared-exon-frac 0.60); "
        "guided = annotated gene + pseudogene bodies -> minimap2 -x asm20 -c --eqx -P all-vs-all -> mcl_families "
        "--paf --gff --min-exonic-bp 1 --min-shared-exon-frac 0.60",
        "reference (column truth): compara = Ensembl Compara release 116 families at Primates (connected components "
        "of protein-coding paralogue pairs whose duplication node is at or below Primates; built genome-wide, "
        "restricted to the contig; the main figure's headline); soto = bench/soto/soto_famCN_S1C.tsv (first Family ID "
        "per gene; not independent of the 0.60 exon threshold); npip_u2 = the NPIP reference set of register 990 "
        "(built by bench/union_truth_npip.py, retired in 8db314c7); referee = the contig's protein-homology families "
        "(bench/truth.py protein-homology; SECONDARY, supplementary figure only); only reference families with >= 2 "
        "members on the contig are scored",
        "scored with family_score semantics: locus -> ONE gene by max overlap; predicted families intersected with "
        "the reference genes (an unlabelled member is not scored: precision is an upper bound, register 770/991)",
    ]
    if not recorded:
        common.append("guided all-vs-all: " + "; ".join(f"{sp} {c}: {v}" for (sp, c), v in src["paf_source"].items()))
    if "compara" not in {r[3] for r in summary}:
        common.append("compara: not scored (the genome-wide Compara table or the human annotation cache is absent)")
    figlib.write_table(
        "fig7_summary",
        ["species", "contig", "status", "truth", "mode", "source", "truth_families", "truth_genes", "clusters_total",
         "loci_in_clusters", "clusters_scored", "pair_tp", "truth_pairs", "pred_pairs", "pair_sens", "pair_prec",
         "bip_matched", "bip_truth_members", "bip_pred_members", "bip_recall", "bip_precision", "bip_f", "exact",
         "touched", "collapsed", "no_locus"],
        summary, generator=GEN, inputs=inputs, data_dir=data_dir,
        notes=common + [
            "pair_*: reference pairs (column truth_pairs) = within-family gene pairs of the reference; predicted pairs = "
            "within-family gene pairs over the reference genes; pair_sens = tp / truth_pairs, pair_prec = tp / pred_pairs",
            "bip_*: one-to-one assignment maximising total member overlap (scipy linear_sum_assignment = family_score);"
            " recall (sensitivity) = matched / reference members; precision = matched / members of the matched predicted "
            "families; asserted equal "
            "to family_score's printed sens / prec / F for every row",
            "exact = reference families with F = 1; touched = reference families whose matched family holds >= 1 member; "
            "collapsed / no_locus = family_score's columns (reference genes sharing a best-covering locus / with no locus "
            "in any cluster)",
        ])
    figlib.write_table(
        "fig7_per_family",
        ["species", "contig", "status", "truth", "mode", "family", "label", "flagship", "n_truth", "cluster", "hit",
         "n_pred", "sens", "prec", "f", "jaccard"],
        per_family, generator=GEN, inputs=inputs, data_dir=data_dir,
        notes=common + [
            "one row per reference family (with >= 2 members on the contig) per mode: its one-to-one matched predicted "
            "family, hit = members shared, n_pred = matched family size over the reference genes; sens = hit / n_truth, prec = "
            "hit / n_pred, f = harmonic mean, jaccard = hit / (n_truth + n_pred - hit); an unmatched family scores 0",
            f"label = longest common prefix of the named members (display only); flagship = first of {R.FLAGSHIP} "
            "that prefixes a member",
        ])


def _order(cfg, key):
    subs = [(sp, c) for sp, c, _ in R.substrates(cfg)]
    sp, c, mode = key
    return (subs.index((sp, c)) if (sp, c) in subs else 99, R.MODES.index(mode))
def _f(x):
    return None if x in ("", None) else float(x)


def _natural(c):
    m = re.match(r"([A-Za-z_]*)(\d+)(.*)", c)
    return (m.group(1), int(m.group(2)), m.group(3)) if m else (c, 0, "")


# ================================================================ genome-wide build
GW_UNIT_VERSION = "1"   # bump when a cached scoring unit's rows change
SUMMARY_COLS = ["arm", "mode", "sample", "sample_label", "species", "reference", "reference_label", "substrate",
                "truth_families", "truth_genes", "clusters_total", "loci_in_clusters", "clusters_scored", "bip_matched",
                "bip_pred_members", "bip_sens", "bip_prec", "bip_f", "pair_truth", "pair_pred", "pair_tp", "pair_sens",
                "pair_prec", "exact", "partial", "missed", "collapsed", "no_locus", "pair_covered", "status"]
CONTIG_COLS = ["arm", "mode", "sample", "sample_label", "species", "reference", "contig", "chromosome", "exposure",
               "truth_families", "truth_genes", "bip_sens", "bip_prec", "bip_f", "pair_sens", "pair_prec", "exact",
               "partial", "missed"]
PERFAM_COLS = ["arm", "mode", "sample", "species", "reference", "substrate", "family_id", "label", "flagship",
               "n_truth", "cluster", "hit", "n_pred", "sens", "prec", "f", "n_contigs"]


def _unit(w: Path, name: str, key, fn, budget, est_s: float):
    """A cached scoring unit (rows), recomputed only when `key` (input fingerprints) changes."""
    import json
    p = w / f"{name}.json"
    k = json.dumps([GW_UNIT_VERSION, key], sort_keys=True)
    if p.exists():
        j = json.loads(p.read_text())
        if j.get("key") == k:
            return j["value"]
    R._families.need(budget, est_s, name)
    v = fn()
    tmp = p.with_suffix(".json.tmp"); tmp.write_text(json.dumps({"key": k, "value": v})); tmp.replace(p)   # whole or absent
    return v


def _names(members: str) -> list:
    return [m.split(":", 1)[1] if ":" in m else m for m in members.split(",") if m and m != "-"]


def _arm_rows(cfg, arm, ref, tpath, w) -> dict:
    """Every scoring of one arm (de novo sample or guided species) against one reference: S0 / S1 / S2 (S1 with
    per-family rows), the per-contig breakdown, or the chr16 inset for the NPIP set."""
    families = R._families
    sp = arm["species"]
    genes_gff = families.annotation_cache(cfg, sp)["genes_gff"]
    n_cl, n_loci = R.clusters_profile(Path(arm["clusters"]))
    wd = w / arm["arm"].replace(":", "_") / ref
    base = [arm["arm"], arm["mode"], arm["sample"], arm["label"], sp, ref, R.GW_TRUTH_LABEL[ref]]

    def srow(sub, r):
        return base + [sub, r["truth_families"], r["truth_genes"], n_cl, n_loci, r["clusters_scored"], r["matched"],
                       r["pred_members"], r["sens"], r["prec"], r["f"], r["pair_truth"], r["pair_pred"], r["pair_tp"],
                       r["pair_sens"], r["pair_prec"], r["exact"], r["partial"], r["missed"], r["collapsed"],
                       r["no_locus"], "", "ok"]
    out = {"summary": [], "contigs": [], "per_family": []}
    if ref == "npip_u2":
        r = R.fs_score(cfg, arm["clusters"], genes_gff, tpath, f"{arm['arm']}_{ref}", wd, keep={"chr16"})
        out["summary"].append(srow("chr16_inset", r))
        subs = [("chr16_inset", r)]
    else:
        subs = []
        for sub in ("S0", "S1", "S2"):
            r = R.fs_score(cfg, arm["clusters"], genes_gff, tpath, f"{arm['arm']}_{ref}_{sub}", wd,
                           drop=families.substrate_drop(sp, sub))
            out["summary"].append(srow(sub, r))
            if sub == "S1":
                subs.append((sub, r))
        names = families.contig_names(cfg, sp)
        by_contig = _split_truth_contigs(tpath)
        for c in R.annotation_contigs(cfg, sp):
            if len(by_contig.get(c, ())) < 2:
                continue   # no reference family can have >= 2 members here
            r = R.fs_score(cfg, arm["clusters"], genes_gff, tpath, f"{arm['arm']}_{ref}_{c}", wd / "contigs",
                           keep={c})
            if not r["truth_families"]:
                continue
            out["contigs"].append([arm["arm"], arm["mode"], arm["sample"], arm["label"], sp, ref, c, names.get(c, c),
                                   families.exposure(sp, c), r["truth_families"], r["truth_genes"], r["sens"], r["prec"],
                                   r["f"], r["pair_sens"], r["pair_prec"], r["exact"], r["partial"], r["missed"]])
    for sub, r in subs:
        for p in r["per_family"]:
            nm = _names(p["members"])
            out["per_family"].append([arm["arm"], arm["mode"], arm["sample"], sp, ref, sub, p["family_id"],
                                      R.family_label(nm), R.flagship_of(nm), int(p["n_truth"]),
                                      "" if p["cluster"] == "-" else p["cluster"], int(p["hit"]), int(p["n_pred"]),
                                      float(p["sens"]), float(p["prec"]), float(p["f"]), int(p["n_contigs"])])
    return out


_TRUTH_CONTIGS: dict = {}


def _split_truth_contigs(tpath) -> dict:
    """{contig: set of gene names} of a contig-keyed reference table (memoised per file)."""
    key = str(tpath)
    if key not in _TRUTH_CONTIGS:
        d: dict = {}
        with open(tpath) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            ci = head.index("Contig")
            for ln in fh:
                f = ln.rstrip("\n").split("\t")
                d.setdefault(f[ci], set()).add(f[0])
        _TRUTH_CONTIGS[key] = d
    return _TRUTH_CONTIGS[key]


def _liftoff_rows(cfg, arm, n_cl, n_loci) -> list:
    """Liftoff copy pairs (prereg Amendment 1, item 4): the Fig. 8 self-lift's (record, extra copy) pairs, extra copy
    sequence_ID >= 0.95, both exon unions >= 200 bp, both loci read-supported in the sample; recovered when a copy of
    one DE NOVO family covers >= 50% of each locus's exon union (Liftoff's -a). Pairwise sensitivity only (the relation
    certifies pairs; it is not a partition). S0 / S1 / S2 of the de novo arm (the guided arm is not scored: its loci
    are the annotation, and an extra copy is unannotated by construction)."""
    import _liftoff as L
    families = R._families
    sp, sid = arm["species"], arm["sample"]
    base = [arm["arm"], arm["mode"], sid, arm["label"], sp, "liftoff", R.GW_TRUTH_LABEL["liftoff"]]
    loci, sup, why = L.support_if_ready(cfg, sid, sp)
    if loci is None or not arm.get("copies"):
        why = why or arm.get("copies_missing", "families copy table absent")
        return [base + ["S1"] + [""] * 21 + [why]]
    fam_loci = L.catalog_loci(Path(arm["copies"]))
    out = []
    for sub in ("S0", "S1", "S2"):
        drop = families.substrate_drop(sp, sub)
        res = L.pair_families(L.copy_pairs(loci, 0.95, sup, (lambda c: c not in drop) if drop else None), fam_loci)
        k, n = sum(1 for _, _, shared in res if shared), len(res)
        out.append(base + [sub, "", "", n_cl, n_loci, "", "", "", "", "", "", n, "", k, k / n if n else None, "",
                           "", "", "", "", "", sum(1 for _, both, _ in res if both), "ok"])
    return out


BRIDGE_CONTIGS = (("human", "chr16"), ("gorilla", "NC_073244.2"))   # the two development contigs (PREREG 2.2)


def _bridge_rows(cfg, budget, missing) -> list:
    """The pre-registered bridging measurement: per-chromosome guided families on the development contigs with the
    recorded flags (-x asm20 -c --eqx -P) vs the de novo flags, scored against the contig's own protein-homology
    families and (human) Soto 2025, per-chromosome family_score semantics. Reported; decides nothing."""
    wdir = figlib.work_dir(cfg, R.FIG) / "current"          # shares the dev tables' caches (gff slices, references)
    gdir = wdir / "gff"
    gdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for sp, contig in BRIDGE_CONTIGS:
        try:
            full = R._families.annotation_gff(cfg, sp)
            fasta_key = f"{sp}_fasta"
            if fasta_key not in cfg:
                raise R._families.NotBuilt(f"inputs key {fasta_key} absent")
        except R._families.NotBuilt as e:
            missing.append(f"bridge {sp}: {e}")
            continue
        genes = R.gff_slices(full, {contig: gdir / f"{sp}_{contig}.gff"})[contig]
        R._families.need(budget, 200, f"bridge {sp} {contig}")
        truths = {"referee": R.referee_build(cfg, sp, contig, genes, wdir)}
        if sp == "human":
            truths["soto"] = R.bench(cfg) / "soto" / "soto_famCN_S1C.tsv"
        for flags in ("recipe", "denovo"):
            R._families.need(budget, 200, f"bridge {sp} {contig} {flags}")
            clusters, how = R.guided_families(cfg, sp, contig, genes, full, wdir, flags=flags)
            n_cl, n_loci = R.clusters_profile(clusters)
            for ref, tpath in truths.items():
                lab = f"bridge_{sp}_{contig}_{flags}_{ref}"
                fs = R.family_score(cfg, clusters, genes, tpath, contig, lab, wdir / f"{lab}.family_score.txt")
                mine = R.score_arm(clusters, str(genes), tpath, contig)
                R.check_against_family_score(mine, fs, lab)
                rows.append([sp, contig, "protein_homology" if ref == "referee" else ref, flags,
                             R.GUIDED_MM2[flags], how, mine["truth_families"], mine["truth_genes"], mine["sens"],
                             mine["prec"], mine["f"], mine["pair_sens"], mine["pair_prec"], n_cl, n_loci])
    return rows


def build_genome(cfg: dict, data_dir: Path, force: bool = False):
    families = R._families
    budget = families.gw_budget(cfg, "fig7")
    w = figlib.work_dir(cfg, R.FIG) / "gw"
    w.mkdir(parents=True, exist_ok=True)
    by_sp = families.samples_by_species(cfg)
    missing: list = []
    fs_bin = Path(cfg["bin"]) / "family_score"

    def miss(e):
        if str(e) not in missing:
            missing.append(str(e))
            print(f"[fig7] not built: {e}", file=sys.stderr)

    # ---- arms: de novo per sample (run cache only), guided per species (HEAVY, resumable)
    arms = []
    for sp, sids in by_sp.items():
        for sid in sids:
            try:
                arm = {"arm": f"denovo:{sid}", "mode": "denovo", "sample": sid, "label": families.sample_label(cfg, sid),
                       "species": sp, "clusters": str(families.stage_product(cfg, sid, "families", "clusters"))}
            except families.NotBuilt as e:
                miss(e)
                continue
            try:
                arm["copies"] = str(families.families_copies(cfg, sid, "families"))   # the default families' copy table
            except families.NotBuilt as e:
                arm["copies_missing"] = str(e)
                miss(e)
            arms.append(arm)
        try:
            arms.append({"arm": f"guided:{sp}", "mode": "guided", "sample": "", "label": f"{sp} annotation (guided)",
                         "species": sp, "clusters": str(R.guided_gw(cfg, sp, budget))})
        except families.NotBuilt as e:
            miss(e)
    # ---- references
    truths = {}
    ph = str(cfg.get("fig7_protein_homology", "")).strip().lower() in ("1", "true", "yes")
    for sp in by_sp:
        for t in R.gw_truths(sp, ph) + (["npip_u2"] if sp == "human" else []):
            try:
                p = R.gw_truth_table(cfg, sp, t)
                if p:
                    truths[(sp, t)] = p
            except families.NotBuilt as e:
                miss(e)
    bridge_key = [figlib.file_fingerprint(p) for p in (fs_bin, Path(cfg["bin"]) / "mcl_families")]
    for sp in ("human", "gorilla"):
        try:
            bridge_key.append(figlib.file_fingerprint(families.annotation_gff(cfg, sp)))
        except families.NotBuilt:
            pass
        bridge_key.append(str(cfg.get(f"{sp}_fasta", "")))   # rows cached without this genome must not hide it later
    bridge = _unit(w, "bridge", bridge_key,
                   lambda: _bridge_rows(cfg, budget, missing), budget, 400)
    if not arms:
        raise families.NotBuilt("fig7 genome scope: nothing to score yet:\n  " + "\n  ".join(missing))

    # ---- scoring units (cached per arm x reference)
    summary, contigs, perfam, levels, inputs = [], [], [], [], {"family_score": fs_bin}
    for arm in arms:
        inputs[f"clusters_{arm['arm']}"] = arm["clusters"]
        if arm["mode"] == "denovo":
            import _liftoff as L
            n_cl, n_loci = R.clusters_profile(Path(arm["clusters"]))
            lp = L.loci_path(cfg, arm["species"])
            key = [figlib.file_fingerprint(p) for p in (arm.get("copies"), lp, L.support_path(cfg, arm["sample"]))
                   if p and Path(p).exists()]
            lrows = _unit(w, f"liftoff_{arm['arm'].replace(':', '_')}", key,
                          lambda arm=arm, n_cl=n_cl, n_loci=n_loci: _liftoff_rows(cfg, arm, n_cl, n_loci), budget, 60)
            if any(r[-1] != "ok" for r in lrows):
                miss(next(r[-1] for r in lrows if r[-1] != "ok"))
            else:
                inputs[f"copies_{arm['arm']}"] = arm["copies"]
                inputs[f"liftoff_loci_{arm['species']}"] = lp
                inputs[f"liftoff_support_{arm['sample']}"] = L.support_path(cfg, arm["sample"])
            summary += lrows
        for (sp, ref), tpath in truths.items():
            if sp != arm["species"]:
                continue
            inputs[f"reference_{sp}_{ref}"] = tpath
            genes_gff = families.annotation_cache(cfg, sp)["genes_gff"]
            rows = _unit(w, f"score_{arm['arm'].replace(':', '_')}_{ref}",
                         [figlib.file_fingerprint(p) for p in (arm["clusters"], tpath, genes_gff, fs_bin)],
                         lambda arm=arm, ref=ref, tpath=tpath: _arm_rows(cfg, arm, ref, tpath, w), budget, 150)
            summary += rows["summary"]
            contigs += rows["contigs"]
            perfam += rows["per_family"]
        if arm["species"] == "human" and ("human", "compara") in truths:
            def sweep(arm=arm):
                out = []
                for level in R.COMPARA_SWEEP:
                    tp, st = R.compara_families(cfg, level)
                    r = R.fs_score(cfg, arm["clusters"], families.annotation_cache(cfg, "human")["genes_gff"], tp,
                                   f"{arm['arm']}_compara_{level}", w / arm["arm"].replace(":", "_") / "levels",
                                   drop=families.substrate_drop("human", "S1"))
                    out.append([arm["arm"], arm["mode"], arm["sample"], arm["label"], level, "S1", st["families"],
                                st["genes"], r["truth_families"], r["truth_genes"], r["sens"], r["prec"], r["f"],
                                r["pair_sens"], r["pair_prec"], r["exact"], r["partial"], r["missed"]])
                return out
            levels += _unit(w, f"levels_{arm['arm'].replace(':', '_')}",
                            [figlib.file_fingerprint(p) for p in (arm["clusters"], families.compara_gw(cfg), fs_bin)],
                            sweep, budget, 120)
    # per-family rows: keep the families that at least one arm of their species recovers (F > 0) — the scatters;
    # the exact / partial / missed counts of every family are in fig7_gw_summary
    hit = {(r[3], r[4], r[6]) for r in perfam if r[15] > 0}
    if not summary:
        raise families.NotBuilt("fig7 genome scope: nothing scored yet:\n  " + "\n  ".join(missing))
    perfam = [r for r in perfam if (r[3], r[4], r[6]) in hit]

    notes = ["genome-wide, pre-registered in docs/archive/2026-09/PREREG_genome_wide_families_2026-09-25.md; a Rustle-internal "
             "comparison of its two modes (de novo, guided), not a comparison with other tools"]
    if missing:
        notes.append("provisional: not every sample, mode or reference is built yet — " + " | ".join(missing))
    common = notes + [
        "de novo (arm denovo:<sample>) = the run-cache families stage of the sample (tools/rustle_pipeline.sh families "
        "= mcl_families --from-gtf --min-exonic-bp 1 --min-shared-exon-frac 0.60 on the genome-wide default assembly; "
        "minimap2 -x asm20 -c -X -N 50 -p 0.1 --secondary=yes all-vs-all through tools/mm2_shard.sh); guided (arm "
        "guided:<species>) = every annotated gene and pseudogene body of the species -> the same all-vs-all flags "
        f"(fig7_guided_flags = {cfg.get('fig7_guided_flags', 'denovo')}) -> mcl_families --paf --gff "
        "--min-exonic-bp 1 --min-shared-exon-frac 0.60; guided reads no RNA (one run per species)",
        "references (external; prereg Amendment 1): Compara = Ensembl Compara release 116, connected components of "
        "protein-coding paralogue pairs whose duplication node is at or below Primates (the headline); Soto = Soto et "
        "al. 2025 S1C, first family per gene (NOT independent: the 0.60 exon threshold was chosen against it); npip_u2 "
        "= the NPIP reference set (register 990), human chr16 only (an inset); liftoff = Liftoff's self-lift (Fig. 8) "
        "(record, extra copy) pairs, extra copy sequence_ID >= 0.95, both exon unions >= 200 bp, both loci supported "
        "by >= 2 reads of the sample (primary alignment, aligned block on the exon union), recovered when one de novo "
        "family's copies (the families stage copy table, representative exons) cover >= 50% of each locus's exon "
        "union; de novo only (an extra copy is unannotated by construction, so the guided node set cannot hold it); "
        "pair_truth = pairs, pair_tp = recovered, pair_covered = pairs whose two loci are both covered; "
        "protein_homology = SECONDARY (supplementary figure only; bench/truth.py protein-homology --chrom ALL; only "
        "with fig7_protein_homology 1)",
        "substrates: S0 whole genome; S1 genome minus development contigs (human chr16, gorilla NC_073244.2; the "
        "headline); S2 genome minus every contig used for a family decision (human chr16, chr5, chr7, chr21, chr2, "
        "chr8, chr10; gorilla NC_073244.2); a restriction keeps each reference family's members and each predicted "
        "family's loci on the kept contigs (a family with < 2 members left is not scored)",
        "scored by family_score --chrom ALL --per-family --pairwise: a locus is labelled with ONE gene (max overlap); "
        "predicted families are intersected with the reference genes, so precision is an upper bound for both modes",
    ]
    figlib.write_table("fig7_gw_summary", SUMMARY_COLS, summary, generator=GEN, inputs=inputs, data_dir=data_dir,
                       notes=common + [
                           "bip_*: one-to-one assignment maximising shared members; bip_sens = matched / reference "
                           "members; bip_prec = matched / members of the matched predicted families; bip_f = harmonic "
                           "mean (pooled, not a mean of per-family F); recomputed exactly from the per-family rows and "
                           "checked against family_score's printed line",
                           "pair_*: within-family gene pairs of the reference (pair_truth), within-family gene pairs "
                           "of the predicted families over the reference genes (pair_pred), shared (pair_tp)",
                           "exact / partial / missed = reference families with F = 1 / 0 < F < 1 / no member in the "
                           "matched predicted family; collapsed / no_locus = family_score's columns"])
    figlib.write_table("fig7_gw_contigs", CONTIG_COLS, contigs, generator=GEN, inputs=inputs, data_dir=data_dir,
                       notes=common + [
                           "the GENOME-WIDE run restricted to one contig (not a per-chromosome run: a family built "
                           "genome-wide can have lost members on other contigs); every contig with >= 2 reference genes",
                           "exposure: development / threshold selection (chr5, chr7, chr21: the 0.60 exon threshold, "
                           "register 903) / reused verdict set (chr2, chr8, chr10: about 30 guided-mode tests) / scored "
                           "once, no decision (human chr6, gorilla NC_073234.2: the per-chromosome Fig. 7) / never used "
                           "for a family decision"])
    figlib.write_table("fig7_gw_per_family", PERFAM_COLS, perfam, generator=GEN, inputs=inputs, data_dir=data_dir,
                       notes=common + [
                           "substrate S1 (and the chr16 inset of the NPIP set); one row per reference family per arm, "
                           "kept only for families that at least one arm of their species recovers (F > 0): the "
                           "scatters; every family's class is counted in fig7_gw_summary",
                           "label = longest common prefix of the named members (display only); flagship = first of "
                           f"{R.FLAGSHIP} that prefixes a member"])
    if levels:
        figlib.write_table(
            "fig7_gw_compara_levels",
            ["arm", "mode", "sample", "sample_label", "level", "substrate", "families_genome", "genes_genome",
             "truth_families", "truth_genes", "bip_sens", "bip_prec", "bip_f", "pair_sens", "pair_prec", "exact",
             "partial", "missed"], levels, generator=GEN, inputs=inputs, data_dir=data_dir,
            notes=common + ["Compara families at cumulative duplication levels (a family = connected component of the "
                            "protein-coding pairs whose duplication node is at or below the level); Primates is the "
                            "pre-registered headline, the others are a sweep (table only)"])
    if bridge:
        figlib.write_table(
            "fig7_gw_bridge",
            ["species", "contig", "reference", "flags", "minimap2_flags", "paf_source", "truth_families", "truth_genes",
             "bip_sens", "bip_prec", "bip_f", "pair_sens", "pair_prec", "clusters_total", "loci_in_clusters"], bridge,
            generator=GEN, inputs=inputs, data_dir=data_dir,
            notes=notes + ["the pre-registered bridging measurement (reported, decides nothing): per-chromosome guided "
                           "families on the two development contigs with the recorded flags (recipe) and with the de "
                           "novo mode's flags, scored against the contig's own protein-homology families (bench/truth.py "
                           "protein-homology --chrom C) and Soto 2025 with per-chromosome family_score semantics"])


# ================================================================ caption numbers
def summary(data_dir: Path = figlib.DATA_DIR):
    """Print every number captions/fig7.md quotes (genome-wide tables when present, else the development tables),
    with the pre-registered claims."""
    data_dir = Path(data_dir)
    if not _gw_ready(data_dir):
        if all((data_dir / f"{t}.tsv").exists() for t in DEV_TABLES):
            _summary_dev(data_dir)
        else:
            print("genome-wide tables absent: build with `make.py data fig7` (repeat while it exits 75)")
        return
    rows = figlib.read_table("fig7_gw_summary", data_dir)
    for n in figlib.table_meta("fig7_gw_summary", data_dir).get("note", []):
        if n.lower().startswith("provisional"):
            print("PROVISIONAL:", n)
    idx = {(r["arm"], r["reference"], r["substrate"]): r for r in rows}
    print(f"{'sample':15s} {'reference':17s} {'sub':11s} {'fams·genes':>13s}  {'dn sens/prec/F':>20s}  "
          f"{'g sens/prec/F':>20s}  gap(g-dn)  dn e·p·m / g e·p·m")
    for r in rows:
        if r["mode"] != "denovo" or r["reference"] == "liftoff":
            continue
        g = idx.get((f"guided:{r['species']}", r["reference"], r["substrate"]))

        def t(x):
            return f"{_f(x['bip_sens']):.3f}/{_f(x['bip_prec']) or 0:.3f}/{_f(x['bip_f']):.3f}" if x else "-"
        gap = f"{_f(g['bip_f']) - _f(r['bip_f']):+.3f}" if g else "-"
        print(f"{r['sample']:15s} {r['reference']:17s} {r['substrate']:11s} {r['truth_families']:>5s}·"
              f"{r['truth_genes']:>6s}  {t(r):>20s}  {t(g):>20s}  {gap:>8s}  {r['exact']}·{r['partial']}·{r['missed']}"
              f" / {g['exact'] + '·' + g['partial'] + '·' + g['missed'] if g else '-'}")
    print("== Liftoff copy pairs (de novo only; F7.3, descriptive)")
    for r in rows:
        if r["reference"] == "liftoff":
            if r["status"] != "ok":
                print(f"  {r['sample']:15s} {r['status']}")
            else:
                print(f"  {r['sample']:15s} {r['substrate']} {r['pair_tp']}/{r['pair_truth']} = {r['pair_sens']} "
                      f"(both loci covered: {r['pair_covered']})")
    for t in ("fig7_gw_compara_levels", "fig7_gw_bridge"):
        if (Path(data_dir) / f"{t}.tsv").exists():
            print(f"== {t}")
            for r in figlib.read_table(t, data_dir):
                print("  " + " ".join(f"{k}={v}" for k, v in r.items() if k not in ("sample_label", "minimap2_flags")))


def _summary_dev(data_dir: Path):
    rows = figlib.read_table("fig7_summary", data_dir)
    idx = {(r["species"], r["contig"], r["truth"], r["mode"]): r for r in rows}
    print("== development tables (per-chromosome runs); main: compara / soto / npip_u2; supplement: referee")
    for (sp, c, t, m), r in sorted(idx.items(), key=lambda kv: (kv[0][0], kv[0][1], TRUTH_ORDER.index(kv[0][2])
                                                               if kv[0][2] in TRUTH_ORDER else 9, kv[0][3])):
        if m != "denovo":
            continue
        g = idx.get((sp, c, t, "guided"))
        gap = f"{float(g['bip_f']) - float(r['bip_f']):+.3f}" if g else "-"
        print(f"  {sp:7s} {c:12s} {r['status'][:28]:28s} {t:8s} {r['truth_families']:>3s} fam {r['truth_genes']:>4s} "
              f"genes | dn sens/prec/F {float(r['bip_recall']):.3f}/{float(r['bip_precision']):.3f}/"
              f"{float(r['bip_f']):.3f} | g "
              + (f"{float(g['bip_recall']):.3f}/{float(g['bip_precision']):.3f}/{float(g['bip_f']):.3f}" if g else "-")
              + f" | gap {gap} | pairs dn {r['pair_tp']}/{r['truth_pairs']} g "
              + (f"{g['pair_tp']}/{g['truth_pairs']}" if g else "-")
              + f" | exact dn {r['exact']} g {g['exact'] if g else '-'}")


if __name__ == "__main__":
    if sys.argv[1:2] == ["summary"]:
        summary(Path(sys.argv[2]) if len(sys.argv) > 2 else figlib.DATA_DIR)
    else:
        sys.exit("usage: python3 figures/fig_family_recovery.py summary [DATA_DIR]")
