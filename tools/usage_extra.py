#!/usr/bin/env python3
"""What tools/diff_usage.py lacks, written to be ported to Rust later (plain arrays, one loop per unit, TSV in and out,
no pandas; self_check() = the unit tests a port must pass). Reads the tables diff_usage.py writes.

    usage_extra.py glm TABLE.tsv DESIGN.tsv OUT.tsv (--contrast B:A | --joint) [--warn]
        covariates, paired designs (a donor column) and > 2 conditions in one fit.
        TABLE  = the tested units x libraries (`usage_test.py prep`, or diff_usage's *.table.tsv)
        DESIGN = header `sample condition [covariate ...]`, one line per library of TABLE. A covariate whose every value
                 is a number enters as a number, any other as categories (first value seen = reference).
        --contrast B:A  one coefficient difference, t-test; same columns as `usage_test.py test` (empirical null from 500 units)
        --joint         every condition against the first at once, F-test (no empirical null; usage_diff = largest minus
                        smallest mean usage over the conditions)
    usage_extra.py gene RESULT.tsv OUT.tsv [--p-col pval]
        gene-level summary of any usage result (transcripts, or junctions with "gene" = splice site): Simes' p-value over
        the gene's units, BH over genes, the unit with the smallest p and the largest |usage_diff|.
    usage_extra.py leafcutter OUT_PREFIX SAMPLE=SAMPLE.introns.tsv ... [--col placed_w] [--design DESIGN.tsv] [--min-reads 30]
        leafcutter_ds input: OUT_PREFIX_perind_numers.counts.gz (+ OUT_PREFIX_groups.txt with --design).
        Cluster = introns linked by a shared donor or acceptor on one strand (connected components), kept with >= --min-reads
        over all libraries; row name chrom:start:end:clu_N_strand, start / end = first / last intron base, 1-based.

The model of `glm` is usage_test.py's (quasi-binomial on transcript + 1 against the gene's others + 1, Pearson dispersion,
limma's squeezeVar, t on residual + prior df) with the group indicator replaced by a design matrix and the closed form by
IRLS. With design `~ condition` on two conditions it gives usage_test.py's numbers (self_check).

Rust version: `usage_stats` (src/usage_stats.rs), same subcommands and files; this script hands over to it when it is
built (see _rust) and stays the readable reference (RUSTLE_USAGE_STATS_PYTHON=1 runs it)."""
import argparse, gzip, math, os, sys
import numpy as np
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import usage_test as ut


# ---------- design ----------
def read_design(path, samples):
    """-> (names of columns, X: libraries x columns, condition per library, conditions in order). Order of rows = `samples`."""
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
    h = rows[0]
    if h[:2] != ["sample", "condition"]:
        sys.exit(f"usage_extra: {path}: the first line must start `sample condition`")
    by = {}
    for r in rows[1:]:
        if len(r) != len(h):
            sys.exit(f"usage_extra: {path}: line `{' '.join(r)}` has {len(r)} fields, the header {len(h)}")
        by[r[0]] = r
    miss = [s for s in samples if s not in by]
    if miss:
        sys.exit(f"usage_extra: {path}: no line for {', '.join(miss)}")
    names, cols = ["(intercept)"], [[1.0] * len(samples)]
    conds = []
    for j, var in enumerate(h[1:], 1):
        vals = [by[s][j] for s in samples]
        if j > 1 and all(_isnum(v) for v in vals):
            names.append(var); cols.append([float(v) for v in vals]); continue
        levels = list(dict.fromkeys(vals))
        if j == 1:
            conds = levels
        for lv in levels[1:]:
            names.append(f"{var}{lv}"); cols.append([1.0 if v == lv else 0.0 for v in vals])
    X = np.array(cols).T
    if np.linalg.matrix_rank(X) < X.shape[1]:
        sys.exit(f"usage_extra: {path}: the design is not of full rank (a covariate repeats the condition, or a level has no library)")
    if X.shape[0] - X.shape[1] < 1:
        sys.exit(f"usage_extra: {path}: {X.shape[0]} libraries for {X.shape[1]} coefficients: no residual variance")
    return names, X, [by[s][1] for s in samples], conds


def read_conditions(path, samples):
    """condition per sample from a design file (only its first two columns; a bam or covariate column is ignored)"""
    rows = [l.split() for l in open(path) if l.strip() and not l.startswith("#")]
    if rows[0][:2] != ["sample", "condition"]:
        sys.exit(f"usage_extra: {path}: the first line must start `sample condition`")
    by = {r[0]: r[1] for r in rows[1:] if len(r) >= 2}
    miss = [s for s in samples if s not in by]
    if miss:
        sys.exit(f"usage_extra: {path}: no line for {', '.join(miss)}")
    return [by[s] for s in samples]


def _isnum(v):
    try:
        float(v); return True
    except ValueError:
        return False


def contrast_vector(names, conds, spec):
    """B:A -> c with c @ beta = logit effect of B minus that of A (the first condition is the intercept)"""
    B, A = spec.split(":")
    if B not in conds or A not in conds or A == B:
        sys.exit(f"usage_extra: --contrast {spec}: write B:A with two of the conditions ({', '.join(conds)})")
    c = np.zeros(len(names))
    for lv, sign in ((B, 1.0), (A, -1.0)):
        if lv != conds[0]:
            c[names.index(f"condition{lv}")] += sign
    return c


# ---------- model ----------
def irls(y, n, X, iters=50, tol=1e-10):
    """binomial GLM, logit link, one unit: y successes of n per library -> (beta, fitted p, X'WX)"""
    # as R's glm.fit: start at each library's own proportion, halve the step while the deviance rises
    dev = lambda mu: -2 * (y * np.log(mu) + (n - y) * np.log1p(-mu)).sum()
    mu = y / n; eta = np.log(mu / (1 - mu)); beta = None; old = math.inf
    for _ in range(iters):
        w = n * mu * (1 - mu)
        z = eta + (y - n * mu) / w
        new = np.linalg.solve(X.T @ (w[:, None] * X), X.T @ (w * z))
        for _ in range(30):
            eta_n = X @ new; mu_n = 1 / (1 + np.exp(-eta_n)); d = dev(mu_n)
            if np.isfinite(d) and d <= old + 1e-12 or beta is None:
                break
            new = (new + beta) / 2
        done = beta is not None and np.abs(new - beta).max() < tol
        beta, eta, mu, old = new, eta_n, mu_n, d
        if done:
            break
    mu = 1 / (1 + np.exp(-(X @ beta))); w = n * mu * (1 - mu)
    return beta, mu, X.T @ (w[:, None] * X)


def glm_fit(x, gi, tot, X, C):
    """x: units x libraries, C: q x columns (q = 1 -> t-test, else F). -> estimate (C beta, first row), se, df, stat, p"""
    y, n = x + 1, tot[gi] + 2
    m, k = x.shape[0], X.shape[1]
    df = X.shape[0] - k
    betas, covs, chi = np.zeros((m, k)), np.zeros((m, k, k)), np.zeros(m)
    for i in range(m):                                   # one unit at a time: the loop a port keeps
        b, mu, info = irls(y[i], n[i], X)
        betas[i], covs[i] = b, np.linalg.inv(info)
        chi[i] = (n[i] * (y[i] / n[i] - mu) ** 2 / (mu * (1 - mu))).sum()
    post, df0 = ut.squeeze_var(chi / df, df)
    dft = df + df0
    est, se, stat, p = np.zeros(m), np.zeros(m), np.zeros(m), np.zeros(m)
    q = C.shape[0]
    for i in range(m):
        e = C @ betas[i]; V = post[i] * (C @ covs[i] @ C.T)
        est[i] = e[0]; se[i] = math.sqrt(V[0, 0])
        if q == 1:
            stat[i] = e[0] / se[i]; p[i] = 2 * stats.t.sf(abs(stat[i]), dft)
        else:
            stat[i] = float(e @ np.linalg.solve(V, e)) / q
            # scipy's f.sf gives nan for an infinite denominator df; its limit is the chi-square of q df
            p[i] = stats.chi2.sf(stat[i] * q, q) if math.isinf(dft) else stats.f.sf(stat[i], q, dft)
    return est, se, dft, stat, p


def group_usage(x, gi, tot, cond, conds):
    use = x / tot[gi]
    return np.array([use[:, [j for j, c in enumerate(cond) if c == lv]].mean(1) for lv in conds]).T


def glm(args):
    names_s, tx, genes, x = ut.read_table(args.table)
    names, X, cond, conds = read_design(args.design, names_s)
    gi, tot = ut.gene_sums(genes, x)
    gu = group_usage(x, gi, tot, cond, conds)
    if args.joint:
        if len(conds) < 2:
            sys.exit("usage_extra: --joint needs >= 2 conditions")
        C = np.array([[1.0 if nm == f"condition{lv}" else 0.0 for nm in names] for lv in conds[1:]])
        diff = gu.max(1) - gu.min(1)
    else:
        C = contrast_vector(names, conds, args.contrast)[None, :]
        B, A = args.contrast.split(":")
        diff = gu[:, conds.index(B)] - gu[:, conds.index(A)]
    est, se, dft, stat, p = glm_fit(x, gi, tot, X, C)
    reg = ut.bh(p)
    if not args.joint and len(p) >= 500:
        pe, d, s = ut.empirical(p, stat); emp = ut.bh(pe)
        print(f"empirical null: centre {0.0 if abs(d) < 5e-5 else d:.4f}, sd {s:.4f}")   # no sign on a centre that rounds to 0 (the Rust port's last bits differ)
    else:
        pe = emp = np.full(len(p), np.nan)
    with open(args.out + ".tmp", "w") as f:
        f.write("transcript_id\tgene_id\testimates\tse\tdf\t" + ("F" if args.joint else "t") + "\tpval\tregular_FDR\tempirical_pval\tempirical_FDR\tusage_diff\n")
        for i in range(len(tx)):
            f.write(f"{tx[i]}\t{genes[i]}\t" + "\t".join(f"{v:.6g}" for v in (est[i], se[i], dft, stat[i], p[i], reg[i], pe[i], emp[i], diff[i])) + "\n")
    os.replace(args.out + ".tmp", args.out)
    print(f"design: {' + '.join(names)}; {len(names_s)} libraries, residual df {X.shape[0] - X.shape[1]}, "
          + ("joint test of " + ", ".join(conds[1:]) + f" against {conds[0]}" if args.joint else f"contrast {args.contrast}"))
    if args.joint:   # the calls column for an F-test is regular_FDR; "usage_diff" = range over the conditions
        ut.calls(argparse.Namespace(result=args.out, fdr_col="regular_FDR"))
    else:
        ut.calls(argparse.Namespace(result=args.out, fdr_col="empirical_FDR" if len(p) >= 500 else "regular_FDR"))
        if args.warn:
            _, warn, _, plain = ut.decide(*ut.load_result(args.out))
            if warn:
                msg = (f"WARNING: the empirical-null step left no call, but {plain} units pass plain FDR <= {ut.FDR} with |usage difference| >= {ut.MIN_DIFF} "
                       "(register rows 2338-2342): read the regular_FDR column before concluding there is no switch.")
                print(msg); open(args.out + ".warning", "w").write(msg + "\n")
            elif os.path.exists(args.out + ".warning"):
                os.remove(args.out + ".warning")


# ---------- gene level ----------
def simes(p):
    p = np.sort(np.asarray(p)); m = len(p)
    return float(min(1.0, (p * m / np.arange(1, m + 1)).min()))


def gene(args):
    h, rows = ut.load_result(args.result)
    pc, dc = h.index(args.p_col), h.index("usage_diff")
    by = {}
    for r in rows:
        if r[pc] not in ("nan", "NA"):
            by.setdefault(r[1], []).append(r)
    gs = list(by)
    sp = [simes([float(r[pc]) for r in by[g]]) for g in gs]
    q = ut.bh(sp) if gs else []
    with open(args.out + ".tmp", "w") as f:
        f.write("gene_id\tn_units\tsimes_p\tgene_FDR\ttop_unit\ttop_p\tmax_abs_usage_diff\n")
        for g, s, qq in sorted(zip(gs, sp, q), key=lambda t: (t[1], t[0])):
            top = min(by[g], key=lambda r: float(r[pc]))
            f.write(f"{g}\t{len(by[g])}\t{s:.6g}\t{qq:.6g}\t{top[0]}\t{float(top[pc]):.6g}\t{max(abs(float(r[dc])) for r in by[g]):.6g}\n")
    os.replace(args.out + ".tmp", args.out)
    hit = sum(1 for g, qq in zip(gs, q) if qq <= ut.FDR and max(abs(float(r[dc])) for r in by[g]) >= ut.MIN_DIFF)
    print(f"{args.out}: {len(gs)} genes, gene_FDR <= {ut.FDR} and max |usage_diff| >= {ut.MIN_DIFF}: {hit}")


# ---------- leafcutter ----------
def clusters(introns):
    """introns [(chrom, strand, start, end)] -> cluster index per intron: shared donor or acceptor, one strand, union-find"""
    up = list(range(len(introns)))
    def find(a):
        while up[a] != a:
            up[a] = up[up[a]]; a = up[a]
        return a
    seen = {}
    for i, (c, s, a, b) in enumerate(introns):
        for key in ((c, s, "start", a), (c, s, "end", b)):
            if key in seen:
                ra, rb = find(i), find(seen[key])
                if ra != rb:
                    up[ra] = rb
            else:
                seen[key] = i
    root, out = {}, []
    for i in range(len(introns)):          # numbered in order of first intron: stable run to run
        out.append(root.setdefault(find(i), len(root) + 1))
    return out


def read_introns(path, col):
    lines = open(path).read().splitlines(); h = lines[0].split("\t"); k = h.index(col)
    return {(f[0], f[1], int(f[2]), int(f[3])): float(f[k]) for f in (l.split("\t") for l in lines[1:])}


def leafcutter(args):
    pairs = [s.split("=", 1) for s in args.inputs]
    if any(len(p) != 2 for p in pairs):
        sys.exit("usage_extra leafcutter: give inputs as SAMPLE=SAMPLE.introns.tsv")
    samples = [p[0] for p in pairs]
    tabs = [read_introns(p[1], args.col) for p in pairs]
    introns = sorted(set().union(*tabs))
    cl = clusters(introns)
    tot = {}
    for i, c in zip(introns, cl):
        tot[c] = tot.get(c, 0.0) + sum(t.get(i, 0.0) for t in tabs)
    size = {}
    for c in cl:
        size[c] = size.get(c, 0) + 1
    keep = {c for c in tot if tot[c] >= args.min_reads and size[c] >= 2}
    out = args.out_prefix + "_perind_numers.counts.gz"
    n = 0
    with gzip.open(out + ".tmp", "wt") as f:
        f.write(" ".join(samples) + "\n")
        for i, c in zip(introns, cl):
            if c in keep:
                # leafcutter counts are whole reads; ties split by weight are rounded
                f.write(f"{i[0]}:{i[2]}:{i[3]}:clu_{c}_{i[1]} " + " ".join(str(int(round(t.get(i, 0.0)))) for t in tabs) + "\n"); n += 1
    os.replace(out + ".tmp", out)
    print(f"{out}: {n} introns in {len(keep)} clusters (of {len(introns)} introns, {len(tot)} clusters), column {args.col}")
    if args.design:
        cond = read_conditions(args.design, samples)
        with open(args.out_prefix + "_groups.txt", "w") as f:
            f.writelines(f"{s}\t{c}\n" for s, c in zip(samples, cond))
        print(f"then: leafcutter_ds.R {out} {args.out_prefix}_groups.txt")


# ---------- checks ----------
def self_check():
    rng = np.random.default_rng(7)
    # 1. design ~ condition on two conditions = usage_test.fit
    m, L = 300, 6
    genes = [f"g{i // 3}" for i in range(m)]
    x = rng.poisson(rng.uniform(3, 60, (m, 1)) * rng.uniform(0.6, 1.4, (m, L))).astype(float)
    gi, tot = ut.gene_sums(genes, x)
    A, B = [0, 1, 2], [3, 4, 5]
    e, se, df, t, p, _ = ut.fit(x, gi, tot, A, B)
    X = np.column_stack([np.ones(L), [0, 0, 0, 1, 1, 1]])
    e2, se2, df2, t2, p2 = glm_fit(x, gi, tot, X, np.array([[0.0, 1.0]]))
    assert np.allclose(e, e2, rtol=1e-7) and np.allclose(se, se2, rtol=1e-6) and np.allclose(p, p2, rtol=1e-5, atol=1e-12), "glm != usage_test"
    assert df == df2 or abs(df - df2) < 1e-9, (df, df2)
    # 2. paired design: a donor effect shared by both conditions is absorbed, the switch is found
    L = 8; donor = np.repeat([0, 1, 2, 3], 2); cnd = np.tile([0, 1], 4)
    m = 400; genes = [f"g{i // 2}" for i in range(m)]
    base = rng.uniform(0.2, 0.8, m // 2)
    shift = np.zeros(m // 2); shift[:40] = 0.25            # 40 genes switch
    dshift = rng.normal(0, 0.15, (m // 2, 4))               # donors differ a lot
    x = np.zeros((m, L))
    for j in range(L):
        pr = np.clip(base + shift * cnd[j] + dshift[:, donor[j]], 0.02, 0.98)
        nn = rng.poisson(200, m // 2)
        a = rng.binomial(nn, pr); x[0::2, j] = a; x[1::2, j] = nn - a
    gi, tot = ut.gene_sums(genes, x)
    Xp = np.column_stack([np.ones(L), cnd] + [(donor == d).astype(float) for d in (1, 2, 3)])
    Xu = np.column_stack([np.ones(L), cnd])
    _, _, _, _, pp = glm_fit(x, gi, tot, Xp, np.array([[0, 1.0, 0, 0, 0]]))
    _, _, _, _, pu = glm_fit(x, gi, tot, Xu, np.array([[0, 1.0]]))
    hit = lambda pv: int((ut.bh(pv)[0:80:2] <= 0.05).sum())
    assert hit(pp) > hit(pu) and hit(pp) >= 30, (hit(pp), hit(pu))
    # 3. three conditions, F-test finds a switch only in the third
    L = 9; c3 = np.repeat([0, 1, 2], 3)
    m = 200; genes = [f"g{i // 2}" for i in range(m)]
    x = np.zeros((m, L))
    for j in range(L):
        pr = np.full(m // 2, 0.5); pr[:20] = 0.5 + 0.3 * (c3[j] == 2)
        nn = rng.poisson(150, m // 2); a = rng.binomial(nn, pr); x[0::2, j] = a; x[1::2, j] = nn - a
    gi, tot = ut.gene_sums(genes, x)
    X3 = np.column_stack([np.ones(L), c3 == 1, c3 == 2]).astype(float)
    _, _, _, F, pF = glm_fit(x, gi, tot, X3, np.array([[0, 1.0, 0], [0, 0, 1.0]]))
    q = ut.bh(pF)
    assert (q[0:40:2] <= 0.05).sum() >= 18 and (q[40::2] <= 0.05).sum() <= 4, ((q[0:40:2] <= 0.05).sum(), (q[40::2] <= 0.05).sum())
    # 4. Simes
    assert abs(simes([0.01, 0.04, 0.5]) - 0.03) < 1e-12 and simes([0.9]) == 0.9
    # 5. clusters: shared donor and shared acceptor chain into one; other strand apart
    cl = clusters([("c", "+", 10, 50), ("c", "+", 10, 80), ("c", "+", 60, 80), ("c", "-", 10, 50), ("c", "+", 200, 300)])
    assert cl == [1, 1, 1, 2, 3], cl


def _rust(argv):
    """Run the Rust version (`usage_stats`, src/usage_stats.rs: same files to the printed digits) when it is found:
    $RUSTLE_USAGE_STATS_BIN, else $RUSTLE_BIN / the repo's target/release, else PATH. RUSTLE_USAGE_STATS_PYTHON=1 = this script.
    -> None when not found (the script runs), else the binary's exit code."""
    import shutil, subprocess
    if os.environ.get("RUSTLE_USAGE_STATS_PYTHON") == "1" or not argv or argv[0] not in ("glm", "gene", "leafcutter"):
        return None
    here = os.path.dirname(os.path.abspath(__file__))
    exe = os.environ.get("RUSTLE_USAGE_STATS_BIN") or next((p for p in (os.path.join(os.environ.get("RUSTLE_BIN") or os.path.join(here, "..", "target", "release"), "usage_stats"),)
                                                          if os.path.exists(p)), None) or shutil.which("usage_stats")
    return subprocess.run([exe, *argv]).returncode if exe else None


if __name__ == "__main__":
    rc = _rust(sys.argv[1:])
    if rc is not None:
        sys.exit(rc)
    self_check()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("glm"); p.add_argument("table"); p.add_argument("design"); p.add_argument("out")
    g = p.add_mutually_exclusive_group(required=True); g.add_argument("--contrast", metavar="B:A"); g.add_argument("--joint", action="store_true")
    p.add_argument("--warn", action="store_true")
    p = sub.add_parser("gene"); p.add_argument("result"); p.add_argument("out"); p.add_argument("--p-col", default="pval")
    p = sub.add_parser("leafcutter"); p.add_argument("out_prefix"); p.add_argument("inputs", nargs="+")
    p.add_argument("--col", default="placed_w", choices=("placed", "max", "placed_w", "max_w")); p.add_argument("--design"); p.add_argument("--min-reads", type=float, default=30)
    a = ap.parse_args()
    {"glm": glm, "gene": gene, "leafcutter": leafcutter}[a.cmd](a)
