#!/usr/bin/env python3
"""Differential transcript usage between two groups of libraries, from a transcript x sample count table
(docs/PREREG_differential_usage_2026-12-10.md, rows 2307-2310). The test is satuRn's (Gilis 2021), written out:

    usage_test.py prep  COUNTS.tsv TABLE.tsv [--samples a,b,...]   the tested transcripts (filter below)
    usage_test.py test  TABLE.tsv OUT.tsv --a S1,S2 --b S3,S4      the port: p-values per transcript, B against A
    usage_test.py calls RESULT.tsv [--fdr-col empirical_FDR]       count the calls of a result (the port's or satuRn's)

COUNTS.tsv = `utilities sample-counts` (transcript_id, gene_id, one column per sample). Tested: transcripts with
>= 5 reads in >= 2 libraries, in genes that keep >= 2 such transcripts and >= 10 reads (over the kept transcripts) in
every library. Usage of a transcript = its reads over the reads of its gene's kept transcripts.

The model, per transcript: reads of the transcript against reads of the gene's other transcripts, each plus one,
quasi-binomial with one proportion per group. With a group indicator the fit has a closed form: the group's proportion
is its summed reads over its summed totals. Dispersion = Pearson chi-square / (libraries - 2). The dispersions are
shrunk to a common prior (limma's squeezeVar: scaled F prior fitted by moments of the log variances), the contrast is
a t-test on the logit difference with residual + prior degrees of freedom, and the p-values are then re-scaled against
an empirical null (Efron's central-matching by maximum likelihood on the middle of the z-scores, as in locfdr).
A call = FDR <= 0.05 and |difference of mean usage| >= 0.1."""
import argparse, math, os, sys
import numpy as np
from scipy import special, stats

MIN_TX, MIN_TX_LIBS, MIN_GENE, FDR, MIN_DIFF = 5, 2, 10, 0.05, 0.1
MIN_PLAIN, FALLBACK_FDR = 10, 0.01     # row 2342: the zero-call warning and rule F
AUTO_SHARE = 0.01                      # row 2349, rule A: plain FDR when this share of the units passes it


def read_table(path, samples=None):
    lines = open(path).read().splitlines()
    h = lines[0].split("\t")
    cols = [h.index(s) for s in samples] if samples else list(range(2, len(h)))
    rows = [l.split("\t") for l in lines[1:]]
    return [h[c] for c in cols], [r[0] for r in rows], [r[1] for r in rows], np.array([[float(r[c]) for c in cols] for r in rows])


def gene_sums(genes, x):
    idx = {g: i for i, g in enumerate(dict.fromkeys(genes))}
    gi = np.array([idx[g] for g in genes])
    tot = np.zeros((len(idx), x.shape[1]))
    np.add.at(tot, gi, x)
    return gi, tot


def prep(args):
    names, tx, genes, x = read_table(args.counts, args.samples.split(",") if args.samples else None)
    keep = (x >= MIN_TX).sum(1) >= MIN_TX_LIBS
    tx, genes, x = [t for t, k in zip(tx, keep) if k], [g for g, k in zip(genes, keep) if k], x[keep]
    gi, tot = gene_sums(genes, x)
    ok = ((np.bincount(gi) >= 2) & (tot.min(1) >= MIN_GENE))[gi]
    with open(args.table, "w") as f:
        f.write("transcript_id\tgene_id\t" + "\t".join(names) + "\n")
        for t, g, r, k in zip(tx, genes, x, ok):
            if k:
                f.write(f"{t}\t{g}\t" + "\t".join(f"{v:g}" for v in r) + "\n")
    print(f"prep: {int(ok.sum())} transcripts in {len(set(g for g, k in zip(genes, ok) if k))} genes tested, of {len(keep)} transcripts in the table")


def trigamma_inverse(x):
    """limma's trigammaInverse: Newton steps on 1 / trigamma"""
    y = 0.5 + 1.0 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y += dif
        if -dif / y < 1e-8:
            break
    return y


def squeeze_var(var, df):
    """limma::squeezeVar, equal residual df, no covariate -> (posterior variances, prior df)"""
    x = np.maximum(var, 1e-5 * np.median(var))
    logmdigamma = lambda v: math.log(v) - special.digamma(v)
    e = np.log(x) + logmdigamma(df / 2)
    evar = e.var(ddof=1) - special.polygamma(1, df / 2)
    if evar <= 0:
        return np.full(len(var), x.mean()), math.inf
    df0 = 2 * trigamma_inverse(evar)
    s0 = math.exp(e.mean() - logmdigamma(df0 / 2))
    return (df * var + df0 * s0) / (df + df0), df0


def locmle(z, centre, width, d=0.0, s=1.0):
    """locfdr's locmle: mean and sd of a normal fitted by maximum likelihood to the z inside centre +/- width,
    as a truncated normal (the tails, where the real differences are, do not enter)"""
    a, b = centre - width, centre + width
    z0 = z[(z >= a) & (z <= b)]
    Y = np.array([z0.mean(), (z0 ** 2).mean()])
    for j in range(1, 36):
        bet = np.array([d / s ** 2, -1 / (2 * s ** 2)])
        aa, bb = (a - d) / s, (b - d) / s
        H0, fa, fb = stats.norm.cdf(bb) - stats.norm.cdf(aa), stats.norm.pdf(aa), stats.norm.pdf(bb)
        H = np.array([H0, fa - fb, H0 + aa * fa - bb * fb, (2 + aa ** 2) * fa - (2 + bb ** 2) * fb,
                      3 * H0 + (3 * aa + aa ** 3) * fa - (3 * bb + bb ** 3) * fb])
        r = d / s
        I = np.array([[special.comb(i, k) * r ** max(i - k, 0) * s ** i if k <= i else 0.0 for k in range(5)] for i in range(5)])
        E = I @ H / H0          # moments 0..4 of the truncated normal
        V = np.array([[E[2] - E[1] ** 2, E[3] - E[1] * E[2]], [E[3] - E[1] * E[2], E[4] - E[2] ** 2]])
        step = np.linalg.solve(V, Y - E[1:3]) / (1 + 1 / j ** 2)
        bett = bet + step
        if bett[1] > 0:
            bett = bet + 0.1 * step
        if not bett[1] < 0:
            raise ValueError("empirical null: no fit")
        d, s = -bett[0] / (2 * bett[1]), 1 / math.sqrt(-2 * bett[1])
        if math.sqrt(((bett - bet) ** 2).sum()) < 1e-5:
            break
    return d, s


def bh(p):
    p = np.asarray(p); n = len(p); o = np.argsort(-p); q = np.empty(n)
    q[o] = np.minimum.accumulate(p[o] * n / np.arange(n, 0, -1))
    return q


def empirical(p, t):
    """satuRn's p.adjust_empirical: z-scores re-centred and re-scaled by the fitted null"""
    z = stats.norm.ppf(p / 2) * np.sign(t)
    mid = z[np.abs(z) < 10]
    b = 4.3 * math.exp(-0.26 * math.log10(len(mid)))
    q1, med, q3 = np.quantile(mid, [0.25, 0.5, 0.75])
    d, s = locmle(mid, med, b * (q3 - q1) / (2 * stats.norm.ppf(0.75)))
    d, s = locmle(mid, d, b * s, d, s)
    pe = 2 * stats.norm.sf(np.abs((z - d) / s))
    return pe, d, s


def fit(x, gi, tot, A, B):
    """-> estimate (logit usage B - A), se, df, t, p, usage difference (mean over libraries, B - A)"""
    y, n = x + 1, tot[gi] + 2            # transcript + 1 against the gene's others + 1
    assert (n > 0).all()
    est, w, chi = [], [], 0
    for g in (A, B):
        p = y[:, g].sum(1) / n[:, g].sum(1)
        chi = chi + (n[:, g] * (y[:, g] / n[:, g] - p[:, None]) ** 2).sum(1) / (p * (1 - p))
        est.append(np.log(p / (1 - p))); w.append(n[:, g].sum(1) * p * (1 - p))
    df = len(A) + len(B) - 2
    post, df0 = squeeze_var(chi / df, df)
    e = est[1] - est[0]
    se = np.sqrt(post * (1 / w[0] + 1 / w[1]))
    t = e / se
    p = 2 * stats.t.sf(np.abs(t), df + df0)
    use = x / tot[gi]
    return e, se, df + df0, t, p, use[:, B].mean(1) - use[:, A].mean(1)


def test(args):
    names, tx, genes, x = read_table(args.table)
    A, B = ([names.index(s) for s in v.split(",")] for v in (args.a, args.b))
    if len(A) + len(B) < 3:
        sys.exit("usage_test: one library against one has no replicate variance; a contrast needs >= 3 libraries")
    gi, tot = gene_sums(genes, x)
    e, se, df, t, p, diff = fit(x, gi, tot, A, B)
    reg = bh(p)
    if len(p) >= 500:                     # satuRn's own floor for the empirical null
        pe, d, s = empirical(p, t); emp = bh(pe)
        print(f"empirical null: centre {d:.4f}, sd {s:.4f}")
    else:
        pe = emp = np.full(len(p), np.nan)
    with open(args.out, "w") as f:
        f.write("transcript_id\tgene_id\testimates\tse\tdf\tt\tpval\tregular_FDR\tempirical_pval\tempirical_FDR\tusage_diff\n")
        for i in range(len(tx)):
            f.write(f"{tx[i]}\t{genes[i]}\t" + "\t".join(f"{v:.6g}" for v in (e[i], se[i], df, t[i], p[i], reg[i], pe[i], emp[i], diff[i])) + "\n")
    calls(argparse.Namespace(result=args.out, fdr_col="empirical_FDR" if len(p) >= 500 else "regular_FDR"))
    if getattr(args, "warn", False):
        _, warn, _, plain = decide(*load_result(args.out))
        if warn:
            msg = (f"WARNING: the empirical-null step left no call, but {plain} units pass plain FDR <= {FDR} with |usage difference| >= {MIN_DIFF}. "
                   "This happens when a large share of the units differ (register rows 2338-2340, 2342): read the regular_FDR column before concluding there is no switch.")
            print(msg); open(args.out + ".warning", "w").write(msg + "\n")
        elif os.path.exists(args.out + ".warning"): os.remove(args.out + ".warning")


def load_result(path):
    lines = open(path).read().splitlines(); h = lines[0].split("\t")
    return h, [l.split("\t") for l in lines[1:]]


def decide(h, rows):
    """a result table -> (the current test's calls, warning?, rule F's calls, units passing plain FDR). The warning (row 2342): the
    empirical step ran and left no call while >= MIN_PLAIN units pass plain FDR. Rule F, a candidate, not the default: in exactly
    that case the calls are plain FDR <= FALLBACK_FDR; otherwise the current test's."""
    d, e, r_ = h.index("usage_diff"), h.index("empirical_FDR"), h.index("regular_FDR")
    big = lambda r: abs(float(r[d])) >= MIN_DIFF
    emp = [r for r in rows if r[e] != "nan"]
    cur = [r for r in (emp or rows) if float(r[e if emp else r_]) <= FDR and big(r)]
    plain = [r for r in rows if float(r[r_]) <= FDR and big(r)]
    warn = bool(emp) and not cur and len(plain) >= MIN_PLAIN
    return cur, warn, ([r for r in rows if float(r[r_]) <= FALLBACK_FDR and big(r)] if warn else cur), len(plain)


def decide_auto(h, rows):
    """rule A (row 2349, a candidate, not what the result file's reader is told): -> (calls, plain FDR used?). When the
    empirical step ran and >= AUTO_SHARE of the tested units pass plain FDR with a large enough difference, the calls are
    plain FDR's; otherwise the current test's."""
    d, e, r_ = h.index("usage_diff"), h.index("empirical_FDR"), h.index("regular_FDR")
    plain = [r for r in rows if float(r[r_]) <= FDR and abs(float(r[d])) >= MIN_DIFF]
    emp = any(r[e] != "nan" for r in rows)
    return (plain, True) if emp and len(plain) >= AUTO_SHARE * len(rows) else (decide(h, rows)[0], False)


def calls(args):
    h, rows = load_result(args.result)
    if args.fdr_col == "auto":
        c, sw = decide_auto(h, rows)
        print(f"{args.result}: tests {len(rows)}, rule A {'plain FDR' if sw else 'current test'}, calls {len(c)} = {len(c) / max(len(rows), 1):.5f}, genes with a call {len({r[1] for r in c})}")
        return
    if args.fdr_col == "fallback":
        cur, warn, f, plain = decide(h, rows)
        print(f"{args.result}: tests {len(rows)}, current test {len(cur)} calls, plain FDR {plain}, warning {'yes' if warn else 'no'}, rule F calls {len(f)} = {len(f) / max(len(rows), 1):.5f}, genes with a call {len({r[1] for r in f})}")
        return
    q, d = h.index(args.fdr_col), h.index("usage_diff")
    ok = [r for r in rows if r[q] not in ("NA", "nan")]
    hit = [r for r in ok if float(r[q]) <= FDR and abs(float(r[d])) >= MIN_DIFF]
    print(f"{args.result}: tests {len(ok)}, {args.fdr_col} <= {FDR}: {sum(float(r[q]) <= FDR for r in ok)}, calls (and |usage difference| >= {MIN_DIFF}): {len(hit)}"
          f" = {len(hit) / max(len(ok), 1):.5f}, genes with a call {len({r[1] for r in hit})}")


def self_check():
    assert abs(trigamma_inverse(special.polygamma(1, 3.0)) - 3.0) < 1e-6
    assert np.allclose(bh([0.01, 0.04, 0.03]), [0.03, 0.04, 0.04])
    rng = np.random.default_rng(1)
    z = np.concatenate([rng.normal(0.2, 1.3, 20000), rng.normal(6, 1, 300)])   # a null that is not N(0, 1), plus real effects
    d, s = locmle(z, np.median(z), 2.0)
    assert abs(d - 0.2) < 0.05 and abs(s - 1.3) < 0.05, (d, s)
    v = 0.5 * rng.chisquare(2, 5000) / 2 * (4 * 0.5 / rng.chisquare(4, 5000)) / 0.5  # variances from a prior with df 4
    _, df0 = squeeze_var(v, 2)
    assert 3 < df0 < 5.5, df0
    h = ["transcript_id", "gene_id", "regular_FDR", "empirical_FDR", "usage_diff"]
    rows = [[f"t{i}", f"g{i}", "0.001" if i < 4 else "0.03" if i < 12 else "0.5", "0.06", "0.3"] for i in range(40)]
    cur, warn, f, plain = decide(h, rows)
    assert not cur and warn and plain == 12 and len(f) == 4                       # collapsed: rule F keeps plain FDR <= 0.01
    rows[0][3] = "0.01"; cur, warn, f, _ = decide(h, rows)
    assert len(cur) == 1 and not warn and f == cur                                # one call left: no warning, the calls are the current test's
    assert decide_auto(h, rows) == (rows[:12], True)                              # 12 of 40 pass plain FDR: rule A reports plain FDR
    assert decide_auto(h, rows + [[f"u{i}", "g", "0.5", "0.9", "0.3"] for i in range(2000)]) == (cur, False)


if __name__ == "__main__":
    self_check()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prep"); p.add_argument("counts"); p.add_argument("table"); p.add_argument("--samples")
    p = sub.add_parser("test"); p.add_argument("table"); p.add_argument("out"); p.add_argument("--a", required=True); p.add_argument("--b", required=True); p.add_argument("--warn", action="store_true", help="say so when the empirical step leaves no call while plain FDR passes >= 10 units (writes OUT.warning)")
    p = sub.add_parser("calls"); p.add_argument("result"); p.add_argument("--fdr-col", default="empirical_FDR")
    a = ap.parse_args()
    {"prep": prep, "test": test, "calls": calls}[a.cmd](a)
