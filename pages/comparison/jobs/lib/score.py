#!/usr/bin/env python3
"""score.py REF name=gtf ... : distinct multi-exon intron chains, exact RefSeq matches, sensitivity over the union of all tools' matches."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../../../lib')   # pages/lib/curve.py
from curve import load
ref = set(load(sys.argv[1])); sets = {a.split('=')[0]: set(load(a.split('=')[1])) for a in sys.argv[2:]}
# names starting with '-' are scored but kept out of the union
u = set().union(*(s & ref for n, s in sets.items() if not n.startswith('-')))
print('union', len(u))
for n, s in sets.items():
    c = len(s & ref); print(f'{n}\t{len(s)}\t{c}\t{c/len(u):.4f}\t{c/len(s):.4f}')
