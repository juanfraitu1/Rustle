#!/usr/bin/env python3
"""Row 2209 (docs/PREREG_replicate_copy_splicing_2026-12-07.md): a discovery sample's cross-copy calls tested with
rMATS's model in other individuals.   score.py RUN_DIR OUT_PREFIX NAME=DUMP[,DUMP...] ...   (dumps of one name are summed)"""
import collections, os, subprocess, sys
R = "/anvme/workspace/v138da13-rustle/r1802_crosscopy_sites/snap"; sys.path[:0] = [R + "/bench/crosscopy", R + "/tools", R + "/bench/famwise_eval"]
import calls as K
from psi_family import load_introns, site_index, site_of
from records import wilson
RMATS = os.path.expanduser("~/.pixi/envs/rmats/rMATS/rMATS_C/rMATSexe")
MIN_READS, MIN_REPS = 10, 2

def bh(p):
    n, q, m = len(p), [0.0] * len(p), 1.0
    for rank, i in zip(range(n, 0, -1), sorted(range(n), key=lambda i: -p[i])):
        m = min(m, p[i] * n / rank); q[i] = m
    return q
assert bh([0.01, 0.04, 0.03]) == [0.03, 0.04, 0.04]

def rmats(rows, out, c):
    with open(out + ".in", "w") as f:
        f.write("ID\tIJC_SAMPLE_1\tSJC_SAMPLE_1\tIJC_SAMPLE_2\tSJC_SAMPLE_2\tIncFormLen\tSkipFormLen\n")
        for i, r in enumerate(rows):
            f.write(f"{i}\t" + "\t".join(",".join(map(str, x)) for x in r) + "\t1\t1\n")
    subprocess.run([RMATS, "-i", out + ".in", "-t", "8", "-o", out + ".out", "-c", str(c)], check=True, stdout=subprocess.DEVNULL,
                   env=dict(os.environ, LD_LIBRARY_PATH=os.path.expanduser("~/.pixi/envs/rmats/lib")))
    p = {int(l.split("\t")[0]): float(l.rsplit("\t", 1)[1]) for l in open(out + ".out").read().splitlines()[1:]}
    assert len(p) == len(rows)
    return [p[i] for i in range(len(rows))]

run, pre = sys.argv[1], sys.argv[2]
reps = {}
for a in sys.argv[3:]:
    name, paths = a.split("=")
    d = collections.Counter()
    for p in paths.split(","):
        for k, v in load_introns(p).items():
            d[k] += v[2]          # placed_w: reads certain on this intron
    reps[name] = (d, site_index(d))
lines = open(run + "/x.sites.tsv").read().splitlines(); h = lines[0].split("\t")
miskeyed = {tuple(r[:4]) for r in (l.split("\t") for l in lines[1:]) if r[h.index("verdict_1")] == "MISKEYED"}
C = [c for c in K.load_calls(run + "/x.fam.psi.tsv") if c[:4] not in miskeyed]
T, rows = [], []
for c in C:
    use = []
    for name, (d, idx) in reps.items():
        nu = sum(d[i] for i in idx.get(site_of(c.u_intron, c.anchor), ())); ku = sum(d.get(i, 0) for i in c.u_set)
        ns = sum(d[i] for i in idx.get(site_of(c.s_intron, c.anchor), ())); ks = sum(d.get(i, 0) for i in c.s_set)
        if nu >= MIN_READS and ns >= MIN_READS:
            use.append((name, ku, nu - ku, ks, ns - ks))
    if len(use) >= MIN_REPS:
        T.append((c, use)); rows.append([[u[j] for u in use] for j in (1, 2, 3, 4)])
P, P2 = rmats(rows, pre + ".c0", 0.0001), rmats(rows, pre + ".c02", 0.2)
Q, Q2 = bh(P), bh(P2)
sh = lambda k, n: f"{k} of {n}" + (f" = {k / n:.3f} [{wilson(k, n)[0]:.2f}, {wilson(k, n)[1]:.2f}]" if n else "")
res = collections.defaultdict(list)
with open(pre + ".calls.tsv", "w") as f:
    f.write("family\tanchor\tcol_anchor\tcol_other\tcls\tgap\tcopy_specific\treplicates\tinc_u\tskip_u\tinc_s\tskip_s\teffect\tp\tfdr\tp_c02\tfdr_c02\n")
    for (c, use), r, p, q, p2, q2 in zip(T, rows, P, Q, P2, Q2):
        eff = sum(u[1] / (u[1] + u[2]) - u[3] / (u[3] + u[4]) for u in use) / len(use)
        res[c.cls].append((c, len(use), eff, q, q2))
        f.write("\t".join(map(str, [*c[:4], c.cls, c.gap, int(c.copy_specific), ",".join(u[0] for u in use), *[",".join(map(str, x)) for x in r], round(eff, 4), p, q, p2, q2])) + "\n")
n_cls = collections.Counter(c.cls for c in C)
print(f"calls judged (not MISKEYED): {dict(n_cls)}; replicates: {', '.join(reps)}; rMATS over {len(T)} testable calls")
for cls in ("LARGE", "SMALL", "SAME"):
    v = res[cls]; n = len(v)
    print(f"{cls}: testable {sh(n, n_cls[cls])}; with 2 replicates {sum(k == 2 for _, k, _, _, _ in v)}, with 3 {sum(k == 3 for _, k, _, _, _ in v)}")
    if cls == "SAME":
        print(f"    R2 significant (FDR <= 0.05) with |effect| > 0.1: {sh(sum(q <= 0.05 and abs(e) > 0.1 for _, _, e, q, _ in v), n)}   (bar <= 0.10)")
        print(f"    significant at any effect: {sh(sum(q <= 0.05 for _, _, e, q, _ in v), n)}; |effect| <= 0.1: {sh(sum(abs(e) <= 0.1 for _, _, e, q, _ in v), n)}; -c 0.2 significant: {sum(q2 <= 0.05 for *_, q2 in v)}")
        continue
    print(f"    R1 significant (FDR <= 0.05) in the call's direction: {sh(sum(q <= 0.05 and e > 0 for _, _, e, q, _ in v), n)}" + ("   (bar >= 0.60)" if cls == "LARGE" else ""))
    print(f"    R3 effect > 0.2 again: {sh(sum(e > 0.2 for _, _, e, _, _ in v), n)}" + ("   (bar >= 0.50)" if cls == "LARGE" else ""))
    print(f"    same direction: {sh(sum(e > 0 for _, _, e, _, _ in v), n)}; significant in the OPPOSITE direction: {sum(q <= 0.05 and e < 0 for _, _, e, q, _ in v)}; -c 0.2 significant in direction: {sh(sum(q2 <= 0.05 and e > 0 for _, _, e, _, q2 in v), n)}")
    if cls == "LARGE":
        cs = [x for x in v if x[0].copy_specific]
        print(f"    copy-specific calls: testable {len(cs)}, significant in direction {sum(q <= 0.05 and e > 0 for _, _, e, q, _ in cs)}, effect > 0.2 {sum(e > 0.2 for _, _, e, _, _ in cs)}")
