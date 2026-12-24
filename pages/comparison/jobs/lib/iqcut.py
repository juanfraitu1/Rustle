#!/usr/bin/env python3
"""iqcut.py REF RUSTLE.final.gtf ISOQUANT.gtf: Rustle's precision when cut by reads to IsoQuant's number of correct chains, and IsoQuant's precision
(function iqcut of artifact_refresh_2026-12-01/build.py, unchanged). Prints: rustle_precision<TAB>isoquant_precision"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../../../lib')   # pages/lib/curve.py
from curve import load
ref = set(load(sys.argv[1])); d = load(sys.argv[2], 'reads'); iq = set(load(sys.argv[3])); target = len(iq & ref); best = None
for cut in sorted({v[0] for v in d.values()}):
    s = {c for c, v in d.items() if v[0] >= cut}
    if len(s & ref) >= target: best = len(s & ref) / len(s)
    else: break
print('%s\t%s' % (best, target / len(iq)))
