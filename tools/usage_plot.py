#!/usr/bin/env python3
"""Plots for the tables of `rustle usage`, which starts `volcano` itself. Python because matplotlib draws them.

    usage_plot.py gene TABLE.tsv DESIGN.tsv GENE_ID OUT.png    one gene: usage of each unit per library, libraries grouped by condition
    usage_plot.py volcano RESULT.tsv OUT.png [--fdr-col auto|regular_FDR|empirical_FDR]   usage_diff against -log10 FDR; units passing FDR <= 0.05 and |diff| >= 0.1 dark"""
import argparse, math, sys
try:
    import matplotlib
except ImportError:
    sys.exit(f"usage_plot: {sys.executable} has no matplotlib; install it, or name a python that has it in RUSTLE_PYTHON")
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FDR, MIN_DIFF = 0.05, 0.1      # a call, as src/usage/stats.rs
COLORS = [matplotlib.colormaps["tab20"](k) for k in range(20)]


def read_tsv(path):
    lines = open(path).read().splitlines()
    return lines[0].split("\t"), [l.split("\t") for l in lines[1:]]


def gene(args):
    h, table = read_tsv(args.table)
    names, tx, genes, x = h[2:], [r[0] for r in table], [r[1] for r in table], [[float(v) for v in r[2:]] for r in table]
    rows = [i for i, g in enumerate(genes) if g == args.gene_id]
    if not rows:
        sys.exit(f"usage_plot: {args.gene_id} is not a gene of {args.table}")
    cond = {l.split()[0]: l.split()[1] for l in list(open(args.design))[1:] if l.strip() and not l.startswith("#")}
    order = sorted(range(len(names)), key=lambda j: (list(dict.fromkeys(cond.get(n, "?") for n in names)).index(cond.get(names[j], "?")), j))
    tot = [sum(x[i][j] for i in rows) for j in range(len(names))]
    fig, ax = plt.subplots(figsize=(1.2 + 0.45 * len(names), 3.2))
    bottom = [0.0] * len(order)
    for k, i in enumerate(rows):
        h = [x[i][j] / tot[j] if tot[j] else 0 for j in order]
        ax.bar(range(len(order)), h, bottom=bottom, color=COLORS[k % len(COLORS)], label=tx[i], width=0.8)
        bottom = [b + v for b, v in zip(bottom, h)]
    ax.set_xticks(range(len(order)), [f"{names[j]}\n{cond.get(names[j], '?')}" for j in order], fontsize=7)
    ax.set_ylabel("usage (share of the gene's reads)"); ax.set_ylim(0, 1); ax.set_title(args.gene_id, fontsize=9)
    ax.legend(fontsize=6, frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
    fig.savefig(args.out, dpi=200, bbox_inches="tight"); print(args.out)


def volcano(args):
    h, rows = read_tsv(args.result)
    col = args.fdr_col
    if col == "auto":      # the column the calls are read from: the empirical FDR when the test made one, else plain FDR
        e = h.index("empirical_FDR")
        col = "empirical_FDR" if any(r[e] not in ("nan", "NA") for r in rows) else "regular_FDR"
    q, d = h.index(col), h.index("usage_diff")
    pts = [(float(r[d]), float(r[q])) for r in rows if r[q] not in ("nan", "NA")]
    if not pts:
        sys.exit(f"usage_plot: no value in column {col} of {args.result}")
    call = lambda dx, qq: qq <= FDR and abs(dx) >= MIN_DIFF
    fig, ax = plt.subplots(figsize=(3.6, 3.2))
    for is_call, col in ((False, "#bdbcb6"), (True, "#0b0b0b")):
        sel = [(dx, -math.log10(max(qq, 1e-300))) for dx, qq in pts if call(dx, qq) == is_call]
        if sel:
            ax.scatter(*zip(*sel), s=4, color=col, linewidths=0, label=f"{'pass' if is_call else 'other'} ({len(sel)})")
    ax.axhline(-math.log10(FDR), color="#e4e3de", lw=0.8); [ax.axvline(v, color="#e4e3de", lw=0.8) for v in (-MIN_DIFF, MIN_DIFF)]
    ax.set_xlabel("usage difference"); ax.set_ylabel(f"-log10 {col}"); ax.legend(fontsize=7, frameon=False)
    fig.savefig(args.out, dpi=200, bbox_inches="tight"); print(args.out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("gene"); p.add_argument("table"); p.add_argument("design"); p.add_argument("gene_id"); p.add_argument("out")
    p = sub.add_parser("volcano"); p.add_argument("result"); p.add_argument("out"); p.add_argument("--fdr-col", default="auto", help="auto = empirical_FDR when the result has one, else regular_FDR")
    a = ap.parse_args()
    {"gene": gene, "volcano": volcano}[a.cmd](a)
