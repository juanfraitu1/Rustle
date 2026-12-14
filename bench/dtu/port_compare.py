#!/usr/bin/env python3
"""The port (usage_test.py test) against satuRn on the same table: P1 of row 2308.   port_compare.py SATURN.tsv PORT.tsv"""
import sys
from scipy import stats
sys.path.insert(0, __file__.rsplit("/", 1)[0])
import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
from usage_test import load_result, FDR, MIN_DIFF
(ha, a), (hb, b) = load_result(sys.argv[1]), load_result(sys.argv[2])
assert [r[0] for r in a] == [r[0] for r in b]
out = []
for col in ("pval", "empirical_pval"):
    v = [(float(x[ha.index(col)]), float(y[hb.index(col)])) for x, y in zip(a, b) if "NA" not in (x[ha.index(col)], y[hb.index(col)]) and "nan" not in (x[ha.index(col)], y[hb.index(col)])]
    if len(v) > 2:
        out.append(f"{col} Spearman {stats.spearmanr(*zip(*v))[0]:.5f}, largest |log10 ratio| {max(abs(__import__('math').log10(max(p, 1e-300) / max(q, 1e-300))) for p, q in v):.3f}")
for col in ("regular_FDR", "empirical_FDR"):
    call = lambda h, rows: {r[0] for r in rows if r[h.index(col)] not in ("NA", "nan") and float(r[h.index(col)]) <= FDR and abs(float(r[h.index("usage_diff")])) >= MIN_DIFF}
    x, y = call(ha, a), call(hb, b)
    out.append(f"{col} calls satuRn {len(x)}, port {len(y)}, shared {len(x & y)}, Jaccard {len(x & y) / max(len(x | y), 1):.3f}")
print("    port v satuRn: " + "; ".join(out))
