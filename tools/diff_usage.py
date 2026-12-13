#!/usr/bin/env python3
"""Differential isoform usage from a multi-sample run, in one call (docs/WALKTHROUGH.md).

    diff_usage.py PREFIX DESIGN.tsv OUT_DIR [--contrast B:A ...] [--threads N] [--rmats rMATSexe] [--col placed_w|max_w]

PREFIX      of `rustle_pipeline.sh all --bam a.bam,b.bam,... --samples A,B,... --out PREFIX`: reads PREFIX.counts.tsv,
            PREFIX.final.gtf (else PREFIX.gtf) and, for the junction level, PREFIX.molecules.tsv (the score table).
DESIGN.tsv  first line `sample condition` or `sample condition bam`, then one line per library; sample = a column of
            PREFIX.counts.tsv. With the bam column the junction level runs too.
--contrast  B:A = condition B against A (usage difference = B - A). Default: every pair, later condition against
            earlier. Only the libraries of the two conditions enter a contrast; it needs >= 3 of them.

Per contrast, in OUT_DIR (the tests are bench/dtu/usage_test.py = satuRn's model, and bench/dtu/junction_test.py):
    transcripts.B_vs_A.table.tsv   the tested transcripts x libraries: the table the standard packages take
                                   (bench/dtu/standard_tools.R runs satuRn, DRIMSeq, DEXSeq, edgeR on it)
    transcripts.B_vs_A.tsv         p-values, FDR and usage difference per transcript
    junctions.B_vs_A.table.tsv     the same shape for junctions: unit = intron at a splice site, "gene" = the site
    junctions.B_vs_A.tsv           per unit: counts, PSI difference, Fisher, rMATS (with --rmats) and, for sites that
                                   keep >= 2 units, the usage test (usage_pval, usage_FDR, usage_empirical_FDR)
    junctions/SAMPLE.introns.tsv   reads per intron and library (tools/psi_bunches.py; made once, then reused)
Warning (default since 2026-12-11, register rows 2342 / 2349; --no-warn = off): when the empirical step leaves no call
              while >= 10 units pass plain FDR, the log says so and RESULT.tsv.warning is written. Calls and tables unchanged.
--haplotypes  opt-in (register row 2343): per library the haplotypes stage's phasing, haplotypes matched across libraries,
              junction usage per haplotype -> haplotypes.B_vs_A.{counts,table}.tsv, haplotypes.B_vs_A.tsv. One individual only.
A call = FDR <= 0.05 and |difference| >= 0.1. The usage test's FDR is the empirical one from 500 tests on, as in
satuRn; with two libraries a side that step left no call on tissue data (register rows 2308, 2323)."""
import argparse, itertools, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
_b = os.path.join(os.environ.get("RUSTLE_BIN") or os.path.join(HERE, "..", "target", "release"), "bam_tables")   # the repo's own build: the scripts started here find their Rust read pass
if os.path.exists(_b): os.environ.setdefault("RUSTLE_BAM_TABLES_BIN", _b)
DTU = os.path.join(HERE, "..", "bench", "dtu")


def die(msg):
    sys.exit("diff_usage: " + msg)


def run(*cmd):
    print("+ " + " ".join(map(str, cmd)), flush=True)
    if subprocess.run([sys.executable, *map(str, cmd)]).returncode:
        die(f"{os.path.basename(str(cmd[0]))} failed (see above)")


def read_design(path, columns):
    """-> {condition: [samples]} in file order, {sample: bam}"""
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
    if not rows or rows[0][:2] != ["sample", "condition"] or rows[0][2:] not in ([], ["bam"]):
        die(f"{path}: the first line must be `sample condition` or `sample condition bam`")
    cond, bam = {}, {}
    for r in rows[1:]:
        if len(r) != len(rows[0]):
            die(f"{path}: line `{' '.join(r)}` has {len(r)} fields, the header {len(rows[0])}")
        if r[0] not in columns:
            die(f"{path}: sample {r[0]} is not a column of the count table ({', '.join(columns)})")
        if any(r[0] in v for v in cond.values()):
            die(f"{path}: sample {r[0]} is listed twice")
        cond.setdefault(r[1], []).append(r[0])
        if len(r) > 2:
            if not os.path.exists(r[2] + ".bai"):
                die(f"{path}: no {r[2]}.bai (the BAM of {r[0]} must exist and be indexed)")
            bam[r[0]] = r[2]
    return cond, bam


def join_usage(units, result):
    """the usage test's columns onto the junction units (nan where the site kept one unit)"""
    res = {}
    lines = open(result).read().splitlines(); h = lines[0].split("\t")
    for l in lines[1:]:
        f = l.split("\t")
        res[f[0]] = [f[h.index(c)] for c in ("pval", "regular_FDR", "empirical_FDR")]
    lines = open(units).read().splitlines()
    with open(units + ".tmp", "w") as f:
        f.write(lines[0] + "\tusage_pval\tusage_FDR\tusage_empirical_FDR\n")
        for l in lines[1:]:
            f.write(l + "\t" + "\t".join(res.get(":".join(l.split("\t")[:5]), ["nan"] * 3)) + "\n")
    os.replace(units + ".tmp", units)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("prefix"); ap.add_argument("design"); ap.add_argument("out")
    ap.add_argument("--contrast", action="append", metavar="B:A")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--rmats", default="", help="rMATSexe of an rMATS install: adds its replicate model to the junction table")
    ap.add_argument("--col", default="placed_w", choices=("placed", "max", "placed_w", "max_w"),
                    help="how reads tied between places count at junctions (default placed_w: only where every tied place has the intron)")
    ap.add_argument("--no-warn", action="store_true", help="no warning when the empirical step leaves no call while plain FDR passes >= 10 units (register row 2342)")
    ap.add_argument("--haplotypes", action="store_true",
                    help="opt-in (register row 2343; needs the bam column and libraries of ONE individual): junction usage per phased haplotype -> haplotypes.B_vs_A.tsv")
    a = ap.parse_args(argv)
    counts = a.prefix + ".counts.tsv"
    if not os.path.exists(counts):
        die(f"no {counts}: run `rustle_pipeline.sh all --bam a.bam,b.bam --samples A,B --out {a.prefix}` first")
    cond, bam = read_design(a.design, open(counts).readline().rstrip("\n").split("\t")[2:])
    pairs = [tuple(c.split(":")) for c in a.contrast] if a.contrast else [(y, x) for x, y in itertools.combinations(cond, 2)]
    for p in pairs:
        if len(p) != 2 or p[0] == p[1] or not set(p) <= set(cond):
            die(f"--contrast {':'.join(p)}: write B:A with two of the design's conditions ({', '.join(cond)})")
        if len(cond[p[0]]) + len(cond[p[1]]) < 3:
            die(f"contrast {p[0]}:{p[1]} has one library a side: no replicate variance, no test")
    if a.haplotypes and not bam:
        die("--haplotypes needs the bam column in the design")
    warn = [] if a.no_warn else ["--warn"]
    os.makedirs(a.out + ("/junctions" if bam else ""), exist_ok=True)
    if a.haplotypes: os.makedirs(a.out + "/haplotypes", exist_ok=True)
    gtf = next((g for g in (a.prefix + ".final.gtf", a.prefix + ".gtf") if os.path.exists(g)), None)
    if bam:
        if gtf is None:
            die(f"no {a.prefix}.final.gtf or {a.prefix}.gtf for the junction level")
        for s, b in bam.items():
            dump = f"{a.out}/junctions/{s}.introns.tsv"
            if os.path.exists(dump):       # shortcut: reused by name alone; after a changed BAM delete OUT_DIR/junctions
                continue
            ties = next((t for t in (a.prefix + ".molecules.tsv", b + ".as_table.tsv") if os.path.exists(t)), None)
            if ties is None:
                die(f"no score table {a.prefix}.molecules.tsv or {b}.as_table.tsv (the pooled run writes the first; `as_table --bam` the second)")
            run(f"{HERE}/psi_bunches.py", gtf, b, ties, f"{a.out}/junctions/{s}.psi.tsv", "--threads", a.threads, "--introns", dump)
    for B, A in pairs:
        tag, la, lb = f"{B}_vs_{A}", ",".join(cond[A]), ",".join(cond[B])
        print(f"== {B} against {A}: transcripts", flush=True)
        t = f"{a.out}/transcripts.{tag}"
        run(f"{DTU}/usage_test.py", "prep", counts, t + ".table.tsv", "--samples", la + "," + lb)
        run(f"{DTU}/usage_test.py", "test", t + ".table.tsv", t + ".tsv", "--a", la, "--b", lb, *warn)
        print(f"standard packages on the same tables, e.g.: Rscript {os.path.normpath(DTU)}/standard_tools.R saturn {t}.table.tsv {t}.saturn.tsv {la} {lb}")
        if not bam:
            continue
        print(f"== {B} against {A}: junctions", flush=True)
        j = f"{a.out}/junctions.{tag}"
        grp = lambda c: ",".join(f"{s}={a.out}/junctions/{s}.introns.tsv" for s in cond[c])
        run(f"{DTU}/junction_test.py", gtf, j + ".tsv", "--a", grp(A), "--b", grp(B), "--col", a.col, "--rmats", a.rmats)
        run(f"{DTU}/junction_table.py", j + ".tsv", j + ".table.tsv", la, lb)
        run(f"{DTU}/usage_test.py", "test", j + ".table.tsv", j + ".usage.tmp", "--a", la, "--b", lb)
        join_usage(j + ".tsv", j + ".usage.tmp"); os.remove(j + ".usage.tmp")
        if a.haplotypes:
            print(f"== {B} against {A}: junctions per haplotype (the libraries must be of one individual)", flush=True)
            h = f"{a.out}/haplotypes.{tag}"; hp = lambda s: f"{a.out}/haplotypes/{s}"
            fam = [a.prefix + ".fam.loci.tsv"] if os.path.exists(a.prefix + ".fam.loci.tsv") else []     # as the haplotypes stage calls it
            for s in cond[A] + cond[B]:
                if not os.path.exists(hp(s) + ".hap.usage.tsv"):     # shortcut: reused by name alone, as the junction dumps
                    run(f"{HERE}/../bench/copies_families/hap_phase.py", "report", gtf, bam[s], hp(s), a.threads, *fam, "--extra")
            run(f"{DTU}/graph_usage.py", "haptable", h + ".counts.tsv", "--gtf", gtf, *(f"{s}={hp(s)}" for s in cond[A] + cond[B]))
            if sum(1 for _ in open(h + ".counts.tsv")) < 2:       # no gene with two haplotypes matched in every library
                print("no gene has two haplotypes matched in every library: no per-haplotype test for this contrast", flush=True); continue
            run(f"{DTU}/usage_test.py", "prep", h + ".counts.tsv", h + ".table.tsv")
            run(f"{DTU}/usage_test.py", "test", h + ".table.tsv", h + ".tsv", "--a", la, "--b", lb, *warn)


if __name__ == "__main__":
    main()
