#!/usr/bin/env python3
"""Rows 2309 / 2310 of docs/PREREG_differential_usage_2026-12-10.md, from the result tables of stats.sh in DIR:
calls inside multi-copy families (gene_id in x.fam.copies.tsv) against outside, at both ends of the range tied reads
allow (transcripts: dtu = every primary, dtulo = without tied reads; junctions: placed_w, max_w), and the genes called
at transcript level that also hold a junction call.     family_split.py DIR "tag:A:B ..." """
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
from usage_test import load_result, FDR, MIN_DIFF

def table(path, key, fdr, diff):
    """-> {unit: (gene, is_call)}; fdr = the first of the named columns that holds numbers"""
    if not os.path.exists(path): return None
    h, rows = load_result(path)
    col = next((c for c in fdr if rows and rows[0][h.index(c)] not in ("NA", "nan")), None)
    if col is None: return {}
    q, d, g = h.index(col), h.index(diff), h.index("gene_id")
    return {tuple(r[i] for i in key): (r[g], float(r[q]) <= FDR and abs(float(r[d])) >= MIN_DIFF) for r in rows if r[q] not in ("NA", "nan")}

def ends(name, a, b, fam):
    for label, inside in (("inside families", True), ("outside", False)):
        A = {k: v for k, v in a.items() if (v[0] in fam) == inside}; B = {k: v for k, v in b.items() if (v[0] in fam) == inside}
        ca, cb = {k for k, v in A.items() if v[1]}, {k for k, v in B.items() if v[1]}
        kept = len(ca & cb); gone = len(ca - set(B)); lost = len(ca - cb) - gone
        print(f"    {name}, {label}: default end tests {len(A)}, calls {len(ca)} = {len(ca) / max(len(A), 1):.5f}; other end tests {len(B)}, calls {len(cb)} = {len(cb) / max(len(B), 1):.5f};"
              f" kept {kept} of {len(ca)}" + (f" = {kept / len(ca):.3f}" if ca else "") + f", lost untestable {gone}, lost tested {lost}, only at the other end {len(cb - ca)}")

D, con = sys.argv[1], sys.argv[2]
fl = open(D + "/x.fam.copies.tsv").read().splitlines(); fam = {l.split("\t")[fl[0].split("\t").index("gene_id")] for l in fl[1:]}
print(f"families: {len(fam)} member genes")
for c in con.split():
    tag = c.split(":")[0]; print(f"contrast {tag}")
    T = [table(f"{D}/{p}.{tag}.saturn.tsv", (0,), ("empirical_FDR", "regular_FDR"), "usage_diff") for p in ("dtu", "dtulo")]
    J = [table(f"{D}/jx.{col}.{tag}.tsv", (0, 1, 2, 3, 4), ("fdr_rmats",), "psi_diff") for col in ("placed_w", "max_w")]
    if None not in T: ends("transcripts (every primary v without tied reads)", T[0], T[1], fam)
    if None not in J: ends("junctions (placed_w v max_w)", J[0], J[1], fam)
    if T[0] is not None and J[0] is not None:
        gt = {v[0] for v in T[0].values() if v[1]}; gj = {v[0] for v in J[0].values() if v[1]}
        print(f"    genes with a transcript call {len(gt)}, of these with a junction call {len(gt & gj)}; genes with a junction call {len(gj - {'.'})}")
