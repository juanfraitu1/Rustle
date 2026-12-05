"""fig1 — intron-chain sensitivity and precision of Rustle's transcripts vs StringTie, FLAIR and IsoSeq collapse on
the SAME BAMs, and (supplementary) of Rustle's two configurations on every sample of the registry.

Scope: GENOME-WIDE for every sample (assembly.evaluation_contigs: every contig the sample's annotation covers; the
human CHM13 RefSeq annotation leaves out chrM, so chrM is left out for every method alike). The full comparison runs
on every registry sample with all three lab baselines (assembly.benchmark_samples: human_A119b, gorilla_OR6737); the
supplementary table covers every sample (assembly.all_samples), Rustle only, each against its own annotation.

Tables (figures/data/):

  fig1_gffcompare  species, scope, tool, level, sn, pr, matching, n_query, n_ref, n_query_multiexon, n_ref_multiexon,
                   sample
                   gffcompare of each method against the annotation, every method restricted to the same contigs.
                   `species` is the sample key the panels use (gorilla = gorilla_OR6737, human = human_A119b; `sample`
                   is the registry id). sn / pr are FRACTIONS (gffcompare prints percent); `matching` is gffcompare's
                   "Matching intron chains / transcripts / loci" for those three levels and blank for base / exon /
                   intron; n_query / n_ref = query / reference mRNAs, and the *_multiexon columns their multi-exon
                   subsets (the intron-chain denominators: sn = matching / n_ref_multiexon, pr = matching query
                   transcripts / n_query_multiexon).

  fig1_support     species, scope, tool, count_mode, min_reads, n_ref, n_matched, sn, sample
                   intron-chain sensitivity over the DISTINCT multi-exon reference intron chains (unit = contig +
                   intron chain; reference transcripts that differ only in their ends share one chain) supported by
                   >= min_reads primary alignments (samtools -F 2308) whose intron chain EQUALS the reference chain
                   (min_reads 0 = the whole annotation). A chain is matched by a method when gffcompare gives class
                   code '=' to any reference transcript carrying it. count_mode 'reads' counts alignments;
                   'distinct_ends' counts distinct (start, end) alignment spans carrying the chain (the assembler's
                   coordinate-duplicate key, `--keep-coordinate-duplicates` off). The read's strand is not used.

  fig1_paired      species, scope, count_mode, min_reads, n_ref, arm, other, n_both, n_arm_only, n_other_only,
                   n_neither, sn_arm, sn_other, diff, diff_lo, diff_hi, mcnemar_p, sample
                   PAIRED comparison of Rustle (`arm`) with each other method on the SAME reference chains of one
                   stratum (min_reads 1, 2, 5): the 2x2 table of matched-by-both / Rustle-only / other-only / neither,
                   diff = sn_arm - sn_other (a fraction), [diff_lo, diff_hi] = Tango's (1998) asymptotic score 95%
                   interval for a paired difference of proportions, mcnemar_p = exact two-sided McNemar p (binomial
                   test on the discordant chains; written as text so values below 1e-308 keep their exponent).
                   Unadjusted for the four comparisons per stratum; chains of one gene are not independent.

  Mode: every method here is ANNOTATION-FREE (de novo): Rustle assemble (reads + genome), StringTie -L without -G,
  FLAIR collapse without annotation (flair correct skipped), IsoSeq collapse (assembly.MODE_DENOVO_METHODS). The
  figure and every table note say so.

  fig1_guided      (supplementary; ONLY when a sample has an annotation-guided StringTie/FLAIR GTF registered,
                   samples.tsv stringtie_guided_gtf / flair_guided_gtf) the fig1_samples columns plus `mode`
                   (annotation-guided) and `guided_gtf`, for the guided tools only, drawn as fig1g_guided. Never in a
                   panel or table with the annotation-free methods; no Rustle row (Rustle has no annotation-guided
                   transcript assembly; docs/archive/2026-09/PREREG_guided_transcript_comparison_2026-09-25.md). Until then the
                   figure prints "guided comparison: not available (guided StringTie/FLAIR GTFs not supplied)".

  fig1_samples     (supplementary; every sample, Rustle's two configurations) sample, label, species, tissue, genome,
                   annotation, scope, tool, n_query, n_query_multiexon, n_ref_multiexon, matching, sn, pr, n_ref_ge2,
                   n_matched_ge2, sn_ge2
                   sn / pr / matching: gffcompare intron-chain level against the sample's own annotation (chimpanzee
                   and orangutan: the RefSeq GFF3 converted by gff_to_gtf, the converter of the human and gorilla GTFs);
                   *_ge2: the same sensitivity on the reference chains carried exactly by >= 2 primary alignments
                   (count_mode 'reads', the fig1_support rule). Drawn as figure fig1s_samples.

Heavy steps build() runs (foreground, serial, cached under ${work}; `figs_budget_s` / `fig1_budget_s` bound one call
and `figs_plan=1` lists the units without running them, see assembly.py):
  * assembly.gffcompare() per sample x method (restricted GTFs and gffcompare outputs live in assembly.eval_dir;
    Rustle's genome-wide assemblies come from the run cache and are made there only if missing)
  * one streaming pass over each sample's BAM (pysam, primary alignments of the evaluation contigs) counting the
    reads that carry each reference intron chain, ONE CONTIG AT A TIME (${work}/fig1/<sample>.<scope>.chain_support
    .tsv.parts/<contig>.tsv, each reused while newer than the BAM and the restricted annotation and written from the
    same BAM and annotation), assembled into ${work}/fig1/<sample>.<scope>.chain_support.tsv (the same rows and order
    as one pass over all contigs)
Development only: cfg['fig1_support_contigs_<species>'] (comma list) narrows the exact-chain stratum to those contigs;
the support and paired tables then carry a "provisional" note and the panels say "subset".
"""
from __future__ import annotations

import math
import re
import sys
from pathlib import Path

import figlib

try:  # the light commands must work without the heavy-side dependencies
    import assembly
    import samples
except Exception:  # noqa: BLE001
    assembly = samples = None

META = {
    "id": "fig1",
    "title": "Intron-chain sensitivity and precision against the annotation: Rustle, StringTie, FLAIR and IsoSeq "
             "collapse on the same alignments, all annotation-free (de novo)",
    "claim": "Annotation-free (de novo) comparison: Rustle assemble (reads + genome), StringTie -L without -G, FLAIR "
             "collapse without annotation (flair correct skipped), IsoSeq collapse; guided comparison: not available "
             "(guided StringTie/FLAIR GTFs not supplied). "
             "Against the RefSeq annotation, with every method's transcripts built from the same alignments and cut "
             "to the same contigs (gorilla OR6737 genome-wide; human A119b chr20-22 in the current tables, "
             "genome-wide after the rebuild), Rustle's intron-chain precision is slightly above StringTie's in "
             "gorilla (35.3% vs 34.6%) and above it in human (17.3% vs 14.8%), and 2.0-7.2 times that of FLAIR and "
             "IsoSeq collapse; its sensitivity is above StringTie's in both species, above FLAIR's in gorilla (27.1% "
             "vs 25.5%) and equal to it in human (23.0% vs 23.1%), and IsoSeq collapse has the highest sensitivity "
             "over the whole annotation (30.8%, 27.7%). On the reference intron chains that >= 2 primary reads carry "
             "exactly (Rustle's minimum read support: independent of every method's output, but matched to Rustle's "
             "design; gorilla 27,447 chains, human 2,677) Rustle's two configurations have the highest sensitivity "
             "point estimates (93.4%, 84.4%; equal in human). Paired on those chains (Tango 95% interval, exact "
             "McNemar test) Rustle's sensitivity is higher than StringTie's, FLAIR's and IsoSeq collapse's in gorilla "
             "and than StringTie's and FLAIR's in human, and not separable from IsoSeq collapse's in human (+1.5 "
             "points, 95% CI -0.4 to +3.5, p = 0.13). On chains carried by >= 1 read IsoSeq collapse has the higher "
             "sensitivity in both species (-10.1 and -13.6 points). Adding the secondary alignments that score within "
             "2% of the read's best alignment score adds 162 / 4 matched chains at a small precision cost (35.6% -> "
             "35.3%, 18.7% -> 17.3%). Supplementary (fig1s_samples, after the rebuild): Rustle's two configurations "
             "on all six samples, each against its own annotation.",
    "tables": ["fig1_gffcompare", "fig1_support", "fig1_paired"],
    # drawn as fig1s_samples / fig1g_guided when present (built by the same `make.py data fig1`; fig1_guided only
    # when an annotation-guided GTF is registered)
    "supplementary_tables": ["fig1_samples", "fig1_guided"],
}

LEVELS = ["base", "exon", "intron", "intron_chain", "transcript", "locus"]
MATCH_KEY = {"intron_chain": "matching_intron_chains", "transcript": "matching_transcripts",
             "locus": "matching_loci"}
SUPPORT_MIN = (0, 1, 2, 5)
PAIRED_MIN = (1, 2, 5)
COUNT_MODES = ("reads", "distinct_ends")
TOOLS = list(figlib.TOOL_ORDER)
BAM_EXCLUDE = 2308  # unmapped | secondary | supplementary  (the `-F 2308` invariant)
Z95 = 1.959963984540054


# ------------------------------------------------------------------------------------------------ helpers (build)
def _natural(s: str):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


def scope_label(cfg: dict, species: str) -> str:
    return assembly.scope_label(cfg, species)


def support_scope(cfg: dict, species: str):
    """(contigs or None, label, is_subset) of the exact-chain stratum: the evaluation scope, unless the development
    key cfg['fig1_support_contigs_<species>'] narrows it (the tables are then marked provisional)."""
    raw = cfg.get(f"fig1_support_contigs_{species}", "")
    sub = sorted({c.strip() for c in raw.split(",") if c.strip()}, key=_natural)
    if not sub:
        return None, scope_label(cfg, species), False
    ev = assembly.evaluation_contigs(cfg, species)
    if ev is not None:
        sub = [c for c in sub if c in ev]
        if set(sub) == ev:
            return None, scope_label(cfg, species), False
    return set(sub), ",".join(sub) + " only", True


def gffcompare_rows(species: str, scope: str, tool: str, stats: dict) -> list[list]:
    """Tidy rows of one parsed gffcompare .stats (assembly.parse_stats)."""
    rows = []
    for lv in LEVELS:
        if f"{lv}_sn" not in stats:
            continue
        rows.append([species, scope, tool, lv, stats[f"{lv}_sn"] / 100.0, stats[f"{lv}_pr"] / 100.0,
                     stats.get(MATCH_KEY.get(lv, ""), None), stats.get("query_mrnas"), stats.get("ref_mrnas"),
                     stats.get("query_multiexon"), stats.get("ref_multiexon")])
    return rows


def ref_chains(ref_gtf, contigs: set[str] | None = None) -> dict:
    """{(chrom, intron chain): [reference transcript ids]} for multi-exon reference transcripts (0-based half-open
    introns, as assembly.ref_transcripts)."""
    out: dict = {}
    for tid, t in assembly.ref_transcripts(ref_gtf).items():
        if not t["introns"] or (contigs is not None and t["chrom"] not in contigs):
            continue
        out.setdefault((t["chrom"], t["introns"]), []).append(tid)
    return out


def read_intron_chain(cigartuples, ref_start: int):
    """(intron chain, alignment end) of one alignment: every N operation is an intron [start, end) 0-based."""
    pos = ref_start
    introns = []
    for op, n in cigartuples:
        if op == 3:  # N
            introns.append((pos, pos + n))
            pos += n
        elif op in (0, 2, 7, 8):  # M D = X consume the reference
            pos += n
    return tuple(introns), pos


def count_exact_chains(bam_path, wanted: dict[str, set], threads: int = 2) -> dict:
    """Stream the primary alignments of the contigs in `wanted` ({chrom: {chain, ...}}) and return
    {(chrom, chain): (n_alignments, n_distinct_(start,end))} for every wanted chain carried by >= 1 alignment.
    Spans are kept as one int (start << 32 | end) per alignment: a genome-wide pass holds millions of them."""
    import pysam

    n_reads: dict = {}
    spans: dict = {}
    with pysam.AlignmentFile(str(bam_path), "rb", threads=max(1, int(threads))) as bam:
        present = set(bam.references)
        for chrom in sorted(wanted, key=_natural):
            want = wanted[chrom]
            if not want or chrom not in present:
                continue
            for r in bam.fetch(chrom):
                if r.flag & BAM_EXCLUDE:
                    continue
                ct = r.cigartuples
                if not ct:
                    continue
                chain, end = read_intron_chain(ct, r.reference_start)
                if not chain or chain not in want:
                    continue
                key = (chrom, chain)
                n_reads[key] = n_reads.get(key, 0) + 1
                spans.setdefault(key, set()).add((r.reference_start << 32) | end)
    return {k: (n, len(spans[k])) for k, n in n_reads.items()}


def _chain_str(chain) -> str:
    return ",".join(f"{a}-{b}" for a, b in chain)


def _parse_chain(s: str):
    return tuple(tuple(int(x) for x in iv.split("-")) for iv in s.split(",")) if s else ()


def write_chain_support(path: Path, support: dict, *, bam, ref_gtf, contigs: str):
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "w") as fh:
        fh.write(f"# bam: {bam}\n# ref: {ref_gtf}\n# contigs: {contigs}\n# primary alignments (-F {BAM_EXCLUDE}); "
                 "introns 0-based half-open; only chains of multi-exon reference transcripts are counted\n")
        fh.write("chrom\tintrons\tn_reads\tn_distinct_ends\n")
        for (chrom, chain), (n, d) in sorted(support.items(), key=lambda kv: (_natural(kv[0][0]), kv[0][1])):
            fh.write(f"{chrom}\t{_chain_str(chain)}\t{n}\t{d}\n")
    tmp.replace(path)
    return path


def read_chain_support(path) -> dict:
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("chrom\t"):
                continue
            c, ch, n, d = line.rstrip("\n").split("\t")
            out[(c, _parse_chain(ch))] = (int(n), int(d))
    return out


def chain_support_path(cfg: dict, species: str, label: str) -> Path:
    key = label.replace(" only", "").replace(",", "_")
    if len(key) > 64:
        key = "set_" + __import__("hashlib").md5(key.encode()).hexdigest()[:12]
    return figlib.work_dir(cfg, "fig1") / f"{species}.{key}.chain_support.tsv"  # cache keyed by the contig set


def _part_ok(part: Path, bam, ref_gtf) -> bool:
    """A per-contig part is reused when it is newer than the BAM and the restricted annotation and was counted from
    the same BAM and annotation paths."""
    if not figlib.fresh(part, bam, ref_gtf):
        return False
    head = _cached_header(part)
    return head.get("bam") == str(bam) and head.get("ref") == str(ref_gtf)


def chain_support_todo(cfg: dict, species: str, chains: dict, ref_gtf, label: str) -> list[str]:
    """Contigs whose exact-chain support still has to be counted ([] when the assembled file is current)."""
    bam = samples.get(cfg, species)["bam"]
    path = chain_support_path(cfg, species, label)
    head = _cached_header(path)
    if figlib.fresh(path, bam, ref_gtf) and head.get("bam") == str(bam) and head.get("ref") == str(ref_gtf):
        return []
    parts = Path(str(path) + ".parts")
    return [c for c in sorted({chrom for chrom, _ in chains}, key=_natural)
            if not _part_ok(parts / f"{c}.tsv", bam, ref_gtf)]


def chain_support(cfg: dict, species: str, chains: dict, ref_gtf, label: str, *, force=False, budget=None) -> Path:
    """Cached exact-chain read support of the reference chains (HEAVY: one pass over the evaluation contigs, one
    contig at a time; `budget` (assembly.Budget) is checked before each contig that still has to be counted)."""
    bam = samples.get(cfg, species)["bam"]
    path = chain_support_path(cfg, species, label)
    parts = Path(str(path) + ".parts")
    if force:
        import shutil
        shutil.rmtree(parts, ignore_errors=True)
    elif not chain_support_todo(cfg, species, chains, ref_gtf, label) and path.exists():
        return path
    wanted: dict = {}
    for chrom, chain in chains:
        wanted.setdefault(chrom, set()).add(chain)
    parts.mkdir(parents=True, exist_ok=True)
    for chrom in sorted(wanted, key=_natural):
        part = parts / f"{chrom}.tsv"
        if not force and _part_ok(part, bam, ref_gtf):
            continue
        if budget is not None:
            budget.check(f"exact-chain support of {species} {chrom}")
        support = count_exact_chains(bam, {chrom: wanted[chrom]}, threads=int(cfg.get("threads", "4")))
        write_chain_support(part, support, bam=bam, ref_gtf=ref_gtf, contigs=chrom)
    support: dict = {}
    for chrom in wanted:
        support.update(read_chain_support(parts / f"{chrom}.tsv"))
    write_chain_support(path, support, bam=bam, ref_gtf=ref_gtf, contigs=label.replace(" only", ""))
    return path


def _cached_header(path) -> dict:
    out = {}
    try:
        with open(path) as fh:
            for line in fh:
                if not line.startswith("# "):
                    break
                k, _, v = line[2:].rstrip("\n").partition(": ")
                out[k] = v
    except OSError:
        pass
    return out


def matched_chains(chains: dict, matched_refs: set) -> set:
    """Reference chains (keys of `chains`) with at least one reference transcript matched '=' by the arm."""
    return {key for key, tids in chains.items() if any(t in matched_refs for t in tids)}


def support_rows(species: str, scope: str, tool: str, chains: dict, support: dict, matched: set) -> list[list]:
    """Sensitivity over reference chains with >= k exact-chain reads, for k in SUPPORT_MIN and both count modes."""
    rows = []
    for mi, mode in enumerate(COUNT_MODES):
        for k in SUPPORT_MIN:
            keys = [key for key in chains if support.get(key, (0, 0))[mi] >= k]
            n = len(keys)
            m = sum(1 for key in keys if key in matched)
            rows.append([species, scope, tool, mode, k, n, m, (m / n) if n else None])
    return rows


# ---- paired statistics (pure python: build() and the tests need no scipy)
def mcnemar_log10p(b: int, c: int) -> float:
    """log10 of the exact two-sided McNemar p: 2 * P(X <= min(b, c)), X ~ Binomial(b + c, 1/2), capped at 1."""
    n = b + c
    if n == 0:
        return 0.0
    k = min(b, c)
    lf = math.lgamma(n + 1)
    terms = [lf - math.lgamma(i + 1) - math.lgamma(n - i + 1) for i in range(k + 1)]
    mx = max(terms)
    log_tail = mx + math.log(sum(math.exp(t - mx) for t in terms)) - n * math.log(2.0)
    return min(0.0, (log_tail + math.log(2.0)) / math.log(10.0))


def format_p(log10p: float) -> str:
    """A p value as text; below the float range the exponent is kept (e.g. '3.1e-412')."""
    if log10p >= -300:
        p = 10 ** log10p
        return "1" if p >= 0.9995 else f"{p:.3g}"
    e = math.floor(log10p)
    return f"{10 ** (log10p - e):.2f}e{e}"


def tango_ci(b: int, c: int, n: int, z: float = Z95):
    """Tango (1998, Stat Med 17:891) asymptotic score interval for a paired difference of proportions
    p1 - p2 = (b - c) / n, with b = pairs positive only under 1, c = only under 2, n = all pairs.
    Score statistic T(d) = (b - c - n d) / sqrt(n (2 q + d (1 - d))), q = the restricted MLE of the 'only 2' cell
    probability; the interval is {d : |T(d)| <= z}. T(0) is McNemar's (b - c) / sqrt(b + c)."""
    if n <= 0:
        return None, None

    def T(d):
        A = 2.0 * n
        B = -b - c + (2.0 * n - b + c) * d
        C = -c * d * (1.0 - d)
        q = (math.sqrt(max(B * B - 4.0 * A * C, 0.0)) - B) / (2.0 * A)
        var = n * (2.0 * q + d * (1.0 - d))
        num = b - c - n * d
        if var <= 1e-300:
            return 0.0 if num == 0 else math.copysign(math.inf, num)
        return num / math.sqrt(var)

    d_hat = (b - c) / n
    eps = 1e-12

    def root(lo, hi, target):  # T is decreasing in d on [-1, 1]
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if T(mid) > target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    lower = -1.0 if T(-1.0 + eps) <= z else root(-1.0 + eps, d_hat, z)
    upper = 1.0 if T(1.0 - eps) >= -z else root(d_hat, 1.0 - eps, -z)
    return lower, upper


def paired_rows(species: str, scope: str, chains: dict, support: dict, matched: dict) -> list[list]:
    """Rustle vs every other arm on the same chains of each stratum (PAIRED_MIN, both count modes)."""
    rows = []
    if "rustle" not in matched:
        return rows
    A = matched["rustle"]
    for mi, mode in enumerate(COUNT_MODES):
        for k in PAIRED_MIN:
            keys = [key for key in chains if support.get(key, (0, 0))[mi] >= k]
            n = len(keys)
            for other in TOOLS:
                if other == "rustle" or other not in matched:
                    continue
                B = matched[other]
                both = a_only = b_only = 0
                for key in keys:
                    ia, ib = key in A, key in B
                    both += ia and ib
                    a_only += ia and not ib
                    b_only += ib and not ia
                neither = n - both - a_only - b_only
                lo, hi = tango_ci(a_only, b_only, n)
                rows.append([species, scope, mode, k, n, "rustle", other, both, a_only, b_only, neither,
                             (both + a_only) / n if n else None, (both + b_only) / n if n else None,
                             (a_only - b_only) / n if n else None, lo, hi,
                             format_p(mcnemar_log10p(a_only, b_only))])
    return rows


GC_HEADER = ["species", "scope", "tool", "level", "sn", "pr", "matching", "n_query", "n_ref", "n_query_multiexon",
             "n_ref_multiexon", "sample"]
SUPPORT_HEADER = ["species", "scope", "tool", "count_mode", "min_reads", "n_ref", "n_matched", "sn", "sample"]
PAIRED_HEADER = ["species", "scope", "count_mode", "min_reads", "n_ref", "arm", "other", "n_both", "n_arm_only",
                 "n_other_only", "n_neither", "sn_arm", "sn_other", "diff", "diff_lo", "diff_hi", "mcnemar_p", "sample"]
SAMPLES_HEADER = ["sample", "label", "species", "tissue", "genome", "annotation", "scope", "tool", "n_query",
                  "n_query_multiexon", "n_ref_multiexon", "matching", "sn", "pr", "n_ref_ge2", "n_matched_ge2", "sn_ge2"]
RUSTLE_TOOLS = ["rustle", "rustle_primary"]
SAMPLES_MIN_READS = 2   # the supplementary stratum: Rustle's minimum read support (as panels g/h)


def annotation_name(cfg: dict, key: str) -> str:
    row = samples.get(cfg, key)
    if row["annotation_gtf"]:
        return Path(row["annotation_gtf"]).name
    return f"{Path(row['annotation_gff']).name} (GFF3 -> GTF with gff_to_gtf)"


def scope_notes(cfg: dict, keys, tools_of=None) -> list[str]:
    """What 'genome-wide' means for these samples (the contigs left out because nothing annotates them, with the
    transcripts each method has there)."""
    out = []
    for key in keys:
        un = assembly.unannotated_contigs(cfg, key)
        if assembly.is_genome_wide(cfg, key):
            left = ""
            if un:
                tools = (tools_of or {}).get(key, RUSTLE_TOOLS)
                n = {t: sum(assembly.outside_scope(cfg, key, t).values()) for t in tools}
                left = (f"; left out for every method because the annotation has no record there: {', '.join(un)} "
                        f"(transcripts there: " + ", ".join(f"{t} {v:,}" for t, v in n.items()) + ")")
            out.append(f"{key} ({samples.resolve(cfg, key)}): genome-wide = every contig its annotation covers"
                       + (left or " (all contigs)"))
        else:
            out.append(f"provisional: {key} restricted to {assembly.scope_label(cfg, key)} (development key "
                       f"eval_contigs_{samples.resolve(cfg, key)}); the figure build scores every annotated contig")
    return out


class _Runs:
    """gffcompare runs, reference chains and exact-chain support per sample, computed once per build."""

    def __init__(self, cfg, force, budget):
        self.cfg, self.force, self.budget = cfg, force, budget
        self._gc, self._ref, self._sup = {}, {}, {}

    def gc(self, key, tool):
        if (key, tool) not in self._gc:
            if self.force or assembly.gffcompare_state(self.cfg, key, tool):
                self.budget.check(f"gffcompare of {key} {tool}")
            self._gc[(key, tool)] = assembly.gffcompare(self.cfg, key, tool, force=self.force)
        return self._gc[(key, tool)]

    def ref(self, key):
        if key not in self._ref:
            ref_gtf = assembly.ensure_ref(self.cfg, key, force=self.force)
            sub, label, is_subset = support_scope(self.cfg, key)
            self._ref[key] = (ref_gtf, ref_chains(ref_gtf, sub), label, is_subset)
        return self._ref[key]

    def support(self, key):
        if key not in self._sup:
            ref_gtf, chains, label, _ = self.ref(key)
            path = chain_support(self.cfg, key, chains, ref_gtf, label, force=self.force, budget=self.budget)
            self._sup[key] = (path, read_chain_support(path))
        return self._sup[key]


def build(cfg: dict, data_dir: Path, force: bool = False):
    if assembly.plan_only(cfg):
        return plan(cfg)
    budget = assembly.Budget(cfg, "fig1", force)
    R = _Runs(cfg, force, budget)
    main = assembly.benchmark_samples(cfg)
    everyone = assembly.all_samples(cfg)
    gc_rows, sup_rows, pair_rows, samp_rows, inputs, sub_notes = [], [], [], [], {}, []
    for key in main:   # the full comparison: every sample with the three lab baselines
        sid = samples.resolve(cfg, key)
        scope = scope_label(cfg, key)
        runs = {tool: R.gc(key, tool) for tool in TOOLS}
        for tool in TOOLS:
            gc_rows += [r + [sid] for r in gffcompare_rows(key, scope, tool, assembly.parse_stats(runs[tool]["stats"]))]
            inputs[f"{key} {tool} stats"] = runs[tool]["stats"]
        ref_gtf, chains, label, is_subset = R.ref(key)
        sup_path, support = R.support(key)   # heavy: one BAM pass, one contig at a time
        matched = {tool: matched_chains(chains, assembly.exact_matched_refs(runs[tool]["tmap"])) for tool in TOOLS}
        for tool in TOOLS:
            sup_rows += [r + [sid] for r in support_rows(key, label, tool, chains, support, matched[tool])]
            inputs[f"{key} {tool} tmap"] = runs[tool]["tmap"]
        pair_rows += [r + [sid] for r in paired_rows(key, label, chains, support, matched)]
        if is_subset:
            sub_notes.append(f"provisional: {key} exact-chain stratum restricted to {label} (development subset "
                             f"cfg fig1_support_contigs_{key}); make.py data fig1 without that key counts {scope}")
        row = samples.get(cfg, key)
        inputs[f"{key} bam"] = row["bam"]
        inputs[f"{key} annotation"] = assembly.annotation_gtf(cfg, key)
        inputs[f"{key} restricted annotation"] = ref_gtf
        inputs[f"{key} chain support"] = sup_path
    samp_inputs = {}
    for key in everyone:   # supplementary: Rustle's two configurations on every sample, against its own annotation
        row = samples.get(cfg, key)
        ref_gtf, chains, label, _ = R.ref(key)
        sup_path, support = R.support(key)
        ge2 = [k for k in chains if support.get(k, (0, 0))[0] >= SAMPLES_MIN_READS]
        for tool in RUSTLE_TOOLS:
            run = R.gc(key, tool)
            st = assembly.parse_stats(run["stats"])
            matched = matched_chains(chains, assembly.exact_matched_refs(run["tmap"]))
            m2 = sum(1 for k in ge2 if k in matched)
            samp_rows.append([row["id"], assembly.sample_label(cfg, key), row["species"], row["tissue"], row["genome"],
                              annotation_name(cfg, key), label, tool, st.get("query_mrnas"), st.get("query_multiexon"),
                              st.get("ref_multiexon"), st.get("matching_intron_chains"),
                              st["intron_chain_sn"] / 100.0, st["intron_chain_pr"] / 100.0, len(ge2), m2,
                              (m2 / len(ge2)) if ge2 else None])
            samp_inputs[f"{row['id']} {tool} stats"] = run["stats"]
            samp_inputs[f"{row['id']} {tool} tmap"] = run["tmap"]
        samp_inputs[f"{row['id']} bam"] = row["bam"]
        samp_inputs[f"{row['id']} annotation"] = assembly.annotation_gtf(cfg, key)
        samp_inputs[f"{row['id']} chain support"] = sup_path
    notes = ["mode: " + assembly.MODE_DENOVO_METHODS + "; " + assembly.guided_status(cfg),
             "methods: rustle = pipeline driver default (loci built from primary alignments plus the secondary "
             "alignments whose alignment score is at least 98% of the read's best score anywhere in the genome); "
             "rustle_primary = the same run with --no-seed-secondaries; stringtie/flair/isoseq = the lab's GTFs "
             "(StringTie 3.0.1, FLAIR 3.0.1, IsoSeq collapse 26.2.0): "
             + ", ".join(f"{k} {t} {samples.baseline(cfg, k, t)}" for k in main for t in samples.BASELINES),
             "gffcompare 0.12.10 -r <annotation restricted to the scope> <method restricted to the same contigs>"] \
        + scope_notes(cfg, main, {k: TOOLS for k in main})
    unit = ("unit = distinct multi-exon reference intron chain (contig + chain); support = primary alignments "
            "(-F 2308) whose intron chain equals it; min_reads 0 = whole annotation")
    gen = "figures/fig_intron_chain.py build"
    figlib.write_table("fig1_gffcompare", GC_HEADER, gc_rows, generator=gen, inputs=inputs, notes=notes,
                       data_dir=data_dir)
    figlib.write_table("fig1_support", SUPPORT_HEADER, sup_rows, generator=gen, inputs=inputs,
                       notes=sub_notes + notes + [unit], data_dir=data_dir)
    figlib.write_table("fig1_paired", PAIRED_HEADER, pair_rows, generator=gen, inputs=inputs,
                       notes=sub_notes + notes + [unit, "paired on the same chains: diff = sn_arm - sn_other; "
                                                  "[diff_lo, diff_hi] = Tango asymptotic score 95% interval; "
                                                  "mcnemar_p = exact two-sided McNemar (binomial on the discordant "
                                                  "chains); unadjusted for multiplicity; chains of one gene are not "
                                                  "independent"],
                       data_dir=data_dir)
    figlib.write_table("fig1_samples", SAMPLES_HEADER, samp_rows, generator=gen, inputs=samp_inputs,
                       notes=["supplementary: Rustle's two configurations on every registry sample, each against its "
                              "own annotation; numbers from different samples or species are never pooled",
                              "sn / pr / matching = gffcompare 0.12.10 intron-chain level (fractions; denominators: "
                              "multi-exon reference / query transcripts); *_ge2 = sensitivity on the distinct "
                              f"multi-exon reference chains carried exactly by >= {SAMPLES_MIN_READS} primary alignments "
                              "(-F 2308, count mode 'reads'; the fig1_support rule)",
                              "annotations: human samples CHM13 v2.0 RefSeq; gorilla samples GCF_029281585.2 RefSeq; "
                              "chimpanzee GCF_028858775.2 and orangutan GCF_028885625.2 RefSeq GFF3 converted with "
                              "gff_to_gtf (the converter of the human and gorilla GTFs; the gorilla GFF3 converted "
                              "this way is byte-identical to the gorilla GTF, md5 17052eec)"]
                       + scope_notes(cfg, everyone) + [unit], data_dir=data_dir)
    build_guided(cfg, data_dir, R, unit)


GUIDED_HEADER = ["sample", "label", "species", "tissue", "genome", "annotation", "scope", "mode", "tool", "n_query",
                 "n_query_multiexon", "n_ref_multiexon", "matching", "sn", "pr", "n_ref_ge2", "n_matched_ge2", "sn_ge2",
                 "guided_gtf"]


def build_guided(cfg: dict, data_dir: Path, R, unit: str):
    """fig1_guided: the annotation-guided StringTie/FLAIR runs (only when registered), the fig1_samples measures,
    against each sample's own annotation. Separate table; never mixed with the annotation-free methods."""
    keys = assembly.guided_samples(cfg)
    if not keys:
        print(f"[fig1] {assembly.GUIDED_NA}", file=sys.stderr)
        return
    rows, inputs = [], {}
    for key in keys:
        row = samples.get(cfg, key)
        ref_gtf, chains, label, _ = R.ref(key)
        sup_path, support = R.support(key)
        ge2 = [k for k in chains if support.get(k, (0, 0))[0] >= SAMPLES_MIN_READS]
        for tool in assembly.guided_tools(cfg, key):
            run = R.gc(key, tool)
            st = assembly.parse_stats(run["stats"])
            matched = matched_chains(chains, assembly.exact_matched_refs(run["tmap"]))
            m2 = sum(1 for k in ge2 if k in matched)
            src = samples.baseline(cfg, key, tool)
            rows.append([row["id"], assembly.sample_label(cfg, key), row["species"], row["tissue"], row["genome"],
                         annotation_name(cfg, key), label, assembly.MODE_GUIDED, tool, st.get("query_mrnas"),
                         st.get("query_multiexon"), st.get("ref_multiexon"), st.get("matching_intron_chains"),
                         st["intron_chain_sn"] / 100.0, st["intron_chain_pr"] / 100.0, len(ge2), m2,
                         (m2 / len(ge2)) if ge2 else None, src])
            inputs[f"{row['id']} {tool} gtf"] = src
            inputs[f"{row['id']} {tool} stats"] = run["stats"]
        inputs[f"{row['id']} chain support"] = sup_path
    figlib.write_table("fig1_guided", GUIDED_HEADER, rows, generator="figures/fig_intron_chain.py build",
                       inputs=inputs,
                       notes=["mode: " + assembly.MODE_GUIDED + " (StringTie -G / FLAIR with the annotation, as "
                              "supplied in samples.tsv); " + assembly.GUIDED_CAVEAT,
                              assembly.RUSTLE_NO_GUIDED,
                              "pre-registered: docs/archive/2026-09/PREREG_guided_transcript_comparison_2026-09-25.md",
                              "sn / pr / matching = gffcompare 0.12.10 intron-chain level against the sample's own "
                              "annotation (the fig1_samples rule); *_ge2 = sensitivity on the reference chains carried "
                              f"exactly by >= {SAMPLES_MIN_READS} primary alignments"]
                       + scope_notes(cfg, keys) + [unit], data_dir=data_dir)


# ---- plan mode (figs_plan=1): the heavy units a build would run, with a cost estimate; runs nothing
GFFCOMPARE_S_PER_MB = 0.1    # human IsoSeq collapse genome-wide: 107 s for its ~1 GB GTF (measured 2026-09-25)
CHAIN_S_PER_M_RECORDS = (10.0, 20.0)   # pysam pass over primary+secondary records; gorilla 10.7 M in ~1.5 min;
#                                        the 96 GB human BAM is I/O-bound (~1.4 KB per record)


def _mb(path) -> float:
    p = Path(path)
    if not p.exists():
        return 0.0
    return p.stat().st_size / 1e6 * (8.0 if str(p).endswith(".gz") else 1.0)


def plan(cfg: dict):
    """Print the heavy units `make.py data fig1` would run now (tab-separated), with estimated seconds."""
    main, everyone = assembly.benchmark_samples(cfg), assembly.all_samples(cfg)
    units, total = [], [0.0, 0.0]
    print(f"# {assembly.guided_status(cfg)}")
    for key in everyone:
        tools = (TOOLS if key in main else RUSTLE_TOOLS) + assembly.guided_tools(cfg, key)
        for tool in tools:
            if tool in assembly.RUSTLE_STAGE:
                state, reason = samples.status(cfg, key, assembly.RUSTLE_STAGE[tool])
                if state not in ("fresh", "adopt"):
                    units.append((key, f"{assembly.RUSTLE_STAGE[tool]} ({state}: {reason})", "make.py runs first", ""))
                    continue
            what = assembly.gffcompare_state(cfg, key, tool)
            if what:
                sec = 10 + GFFCOMPARE_S_PER_MB * _mb(assembly.arm_source(cfg, key, tool, check=False))
                units.append((key, f"{tool}: {what}", f"{sec:.0f}", f"{sec:.0f}"))
                total[0] += sec
                total[1] += sec
        sub, label, _ = support_scope(cfg, key)
        path = chain_support_path(cfg, key, label)
        if not path.exists() or not figlib.fresh(path, samples.get(cfg, key)["bam"]):
            mapped = _idxstats(samples.get(cfg, key)["bam"])
            ev = assembly.evaluation_contigs(cfg, key)
            todo = [c for c in mapped if (ev is None or c in ev) and (sub is None or c in sub)]
            parts = Path(str(path) + ".parts")
            todo = [c for c in todo if not (parts / f"{c}.tsv").exists()]
            n = sum(mapped[c] for c in todo) / 1e6
            lo, hi = (n * r for r in CHAIN_S_PER_M_RECORDS)
            units.append((key, f"exact-chain support: {len(todo)} contig(s), {n:.1f} M records", f"{lo:.0f}",
                          f"{hi:.0f}"))
            total[0] += lo
            total[1] += hi
    print("sample\tunit\test_s_low\test_s_high")
    for u in units:
        print("\t".join(map(str, u)))
    print(f"TOTAL\t{len(units)} unit(s)\t{total[0]:.0f}\t{total[1]:.0f}")


def _idxstats(bam) -> dict:
    import subprocess
    out = subprocess.run(["samtools", "idxstats", str(bam)], capture_output=True, text=True, check=True).stdout
    return {l.split("\t")[0]: int(l.split("\t")[2]) for l in out.splitlines() if l.strip() and l[0] != "*"}


# ------------------------------------------------------------------------------------------------ supplementary


# ------------------------------------------------------------------------------------------------ caption numbers
def caption_numbers(data_dir=None) -> str:
    """Every number the caption quotes, read from the tables (`python3 figures/fig_intron_chain.py summary`): refresh
    the caption after `make.py data fig1` without recomputing anything by hand (light)."""
    data_dir = Path(data_dir or figlib.DATA_DIR)
    out = []
    gc = figlib.read_table("fig1_gffcompare", data_dir)
    for n in figlib.table_meta("fig1_gffcompare", data_dir).get("note", []):
        out.append(f"note  {n}")
    for sp in dict.fromkeys(r["species"] for r in gc):
        rows = [r for r in gc if r["species"] == sp and r["level"] == "intron_chain"]
        out.append(f"== {sp} ({rows[0]['scope'] if rows else '?'})")
        for r in rows:
            out.append(f"gffcompare {r['tool']:>15}: sn {100 * float(r['sn']):.1f}%  pr {100 * float(r['pr']):.1f}%  "
                       f"matching {r['matching']}  query {int(float(r['n_query'])):,} (multi-exon "
                       f"{int(float(r['n_query_multiexon'])):,})  ref multi-exon {int(float(r['n_ref_multiexon'])):,}")
    try:
        sup = figlib.read_table("fig1_support", data_dir)
    except FileNotFoundError:
        sup = []
    for r in sup:
        if r["sn"]:
            out.append(f"support {r['species']} {r['count_mode']:>13} >={r['min_reads']} {r['tool']:>15}: "
                       f"{r['n_matched']}/{r['n_ref']} = {100 * float(r['sn']):.1f}%")
    try:
        paired = figlib.read_table("fig1_paired", data_dir)
    except FileNotFoundError:
        paired = []
    for r in paired:
        out.append(f"paired {r['species']} {r['count_mode']:>13} >={r['min_reads']} vs {r['other']:>15}: n {r['n_ref']} "
                   f"both {r['n_both']} rustle-only {r['n_arm_only']} other-only {r['n_other_only']}  diff "
                   f"{100 * float(r['diff']):+.1f} ({100 * float(r['diff_lo']):+.1f} to {100 * float(r['diff_hi']):+.1f})"
                   f"  p {r['mcnemar_p']}")
    try:
        smp = figlib.read_table("fig1_samples", data_dir)
    except FileNotFoundError:
        smp = []
    for r in smp:
        out.append(f"sample {r['sample']:>15} {r['tool']:>15}: sn {100 * float(r['sn']):.1f}%  pr "
                   f"{100 * float(r['pr']):.1f}%  >=2 reads {r['n_matched_ge2']}/{r['n_ref_ge2']}"
                   + (f" = {100 * float(r['sn_ge2']):.1f}%" if r["sn_ge2"] else "")
                   + f"  transcripts {int(float(r['n_query'])):,}  ({r['scope']}; {r['annotation']})")
    try:
        gd = figlib.read_table("fig1_guided", data_dir)
    except FileNotFoundError:
        gd = []
        out.append("guided: not available (guided StringTie/FLAIR GTFs not supplied)")
    for r in gd:
        out.append(f"guided {r['sample']:>15} {r['tool']:>17}: sn {100 * float(r['sn']):.1f}%  pr "
                   f"{100 * float(r['pr']):.1f}%  >=2 reads {r['n_matched_ge2']}/{r['n_ref_ge2']}  (annotation-guided; "
                   "given the annotation it is scored against; no Rustle counterpart)")
    return "\n".join(out)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="fig1: caption numbers from the tables (light)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sm = sub.add_parser("summary", help="print every number the caption quotes, from figures/data")
    sm.add_argument("--data", default=str(figlib.DATA_DIR))
    a = ap.parse_args(argv)
    if a.cmd == "summary":
        print(caption_numbers(Path(a.data)))


if __name__ == "__main__":
    main()
