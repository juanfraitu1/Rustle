#!/usr/bin/env python3
"""Differential junction usage between two groups of libraries (docs/PREREG_differential_usage_2026-12-10.md, row 2309).

    junction_test.py GTF OUT.tsv --a S1=X.introns.tsv,S2=... --b S3=...,S4=... [--col placed_w|max_w] [--rmats PATH]

Input = the `--introns` dumps of tools/psi_bunches.py, one per library, all on one GTF. Unit = an intron at one of its
sites (donor or acceptor) where the site has >= 2 introns with reads; inclusion = the intron's reads, exclusion = the
other introns' reads at that site; testable = >= 10 reads at the site in every library and >= 5 reads of the intron
in >= 2 libraries (amendment 2: without it most units are single stray reads). Two tests on the same units:
rMATS's model with the libraries of a group as replicates (rMATSexe -c 0.0001, as row 2209), and Fisher's exact test on
the counts summed per group (no replicate variance; the test of `hapcompare`). Both Benjamini-Hochberg. When --rmats
names no file the rMATS columns are nan and the units are still written (tools/diff_usage.py tests them with usage_test.py).
Call = FDR <= 0.05 and |difference of mean PSI| >= 0.1."""
import argparse, collections, os, re, subprocess, sys
from scipy import stats
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'dtu')]
from psi_family import load_introns, site_index, site_of
from usage_test import bh, FDR, MIN_DIFF

MIN_READS, MIN_INTRON, MIN_INTRON_LIBS = 10, 5, 2
COL = {"placed": 0, "max": 1, "placed_w": 2, "max_w": 3}


def gtf_intron_genes(path):
    ex = collections.defaultdict(list)
    for l in open(path):
        f = l.split("\t")
        if len(f) > 8 and f[2] == "exon":
            ex[(f[0], f[6], re.search(r'transcript_id "([^"]+)"', f[8]).group(1), re.search(r'gene_id "([^"]+)"', f[8]).group(1))].append((int(f[3]), int(f[4])))
    out = {}
    for (c, s, _, g), e in ex.items():
        e.sort()
        for a, b in zip(e, e[1:]):
            for st in "+-":            # the dump's strand is the read's; a '.' model would match neither
                out.setdefault((c, st if s == "." else s, a[1], b[0] - 1), g)
    return out


def rmats(exe, rows, out):
    with open(out + ".in", "w") as f:
        f.write("ID\tIJC_SAMPLE_1\tSJC_SAMPLE_1\tIJC_SAMPLE_2\tSJC_SAMPLE_2\tIncFormLen\tSkipFormLen\n")
        for i, r in enumerate(rows):
            f.write(f"{i}\t" + "\t".join(",".join(map(str, x)) for x in r) + "\t1\t1\n")
    subprocess.run([exe, "-i", out + ".in", "-t", "16", "-o", out + ".out", "-c", "0.0001"], check=True, stdout=subprocess.DEVNULL,
                   env=dict(os.environ, LD_LIBRARY_PATH=os.path.join(os.path.dirname(exe), "..", "..", "lib")))
    p = {int(l.split("\t")[0]): float(l.rsplit("\t", 1)[1]) for l in open(out + ".out").read().splitlines()[1:]}
    assert len(p) == len(rows)
    return [p[i] for i in range(len(rows))]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gtf"); ap.add_argument("out"); ap.add_argument("--a", required=True); ap.add_argument("--b", required=True)
    ap.add_argument("--col", default="placed_w", choices=COL)
    ap.add_argument("--rmats", default=os.path.expanduser("~/.pixi/envs/rmats/rMATS/rMATS_C/rMATSexe"))
    a = ap.parse_args()
    groups = [[x.split("=") for x in g.split(",")] for g in (a.a, a.b)]
    libs = [[{k: v[COL[a.col]] for k, v in load_introns(p).items()} for _, p in g] for g in groups]
    flat = [d for g in libs for d in g]
    allk = sorted(set().union(*flat))     # sorted: the same row order every run (row 2351)
    sites = site_index(allk)
    gene = gtf_intron_genes(a.gtf)
    # the dump's coordinates against the GTF's: take whichever convention matches more introns
    def conv(k, o): return (k[0], k[1], k[2] + o[0], k[3] + o[1])
    off = max(((0, 0), (1, 0), (0, 1), (1, 1), (-1, 0), (0, -1)), key=lambda o: sum(conv(k, o) in gene for k in list(allk)[:20000]))
    units, rows = [], []
    for site, ks in sites.items():
        tot = [sum(d.get(k, 0) for k in ks) for d in flat]
        if min(tot) < MIN_READS or sum(any(d.get(k, 0) for d in flat) for k in ks) < 2:
            continue
        g = next((gene[conv(k, off)] for k in ks if conv(k, off) in gene), ".")
        for k in ks:
            inc = [[d.get(k, 0) for d in grp] for grp in libs]
            if sum(v >= MIN_INTRON for grp in inc for v in grp) < MIN_INTRON_LIBS:
                continue
            n = [[sum(d.get(j, 0) for j in ks) for d in grp] for grp in libs]
            skip = [[t - i for t, i in zip(n[x], inc[x])] for x in (0, 1)]
            units.append((k, site[2], gene.get(conv(k, off), g), inc, skip)); rows.append([inc[0], skip[0], inc[1], skip[1]])
    have = os.path.exists(a.rmats)
    pr = rmats(a.rmats, rows, a.out) if have else [float("nan")] * len(rows)
    pf = [stats.fisher_exact([[sum(r[0]), sum(r[1])], [sum(r[2]), sum(r[3])]])[1] for r in rows]
    qr, qf = bh(pr), bh(pf)
    n = collections.Counter()
    with open(a.out, "w") as f:
        f.write("chrom\tstrand\tstart\tend\tanchor\tgene_id\tinc_a\tskip_a\tinc_b\tskip_b\tpsi_diff\tp_rmats\tfdr_rmats\tp_fisher\tfdr_fisher\n")
        for (k, anchor, g, inc, skip), p1, q1, p2, q2 in zip(units, pr, qr, pf, qf):
            psi = [sum(i / (i + s) for i, s in zip(inc[x], skip[x])) / len(inc[x]) for x in (0, 1)]
            d = psi[1] - psi[0]
            n["rmats"] += q1 <= FDR and abs(d) >= MIN_DIFF; n["fisher"] += q2 <= FDR and abs(d) >= MIN_DIFF
            n["fisher03"] += q2 <= FDR and abs(d) >= 0.3
            f.write("\t".join(map(str, [*k, anchor, g, *[",".join(map(str, v)) for v in (inc[0], skip[0], inc[1], skip[1])], round(d, 4), p1, q1, p2, q2])) + "\n")
    t = len(units)
    print(f"{a.out}: column {a.col}, coordinate offset {off}, units tested {t}, in a GTF gene {sum(u[2] != '.' for u in units)}")
    if not have: print(f"    no rMATSexe at {a.rmats!r}: rMATS columns are nan")
    for name in ("rmats", "fisher", "fisher03")[not have:]:
        print(f"    calls {name}: {n[name]} = {n[name] / max(t, 1):.5f}")


if __name__ == "__main__":
    main()
