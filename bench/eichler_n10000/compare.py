#!/usr/bin/env python3
"""compare.py USUAL_PREFIX NEW_PREFIX  (PREFIX.ties.tsv, PREFIX.molecules.tsv from as_table --ties) | --selftest"""
import sys, collections
TIE = {'exact', 'near'}
def ties(p):
    with open(p) as f:
        next(f)
        return {l.split('\t', 1)[0]: l.rstrip('\n').split('\t') for l in f}
def prim(p):
    with open(p) as f:
        return {r[0]: (r[4], r[15]) for r in (l.rstrip('\n').split('\t') for l in f if not l.startswith('#'))}
def compare(tu, tn, pu, pn, out=print):
    both = tu.keys() & tn.keys(); n = len(tu.keys() | tn.keys())
    cap = sum(int(r[1]) >= 10001 for r in tn.values())
    x = collections.Counter((tu[q][8], tn[q][8]) for q in both)
    flip = sum((tu[q][8] in TIE) != (tn[q][8] in TIE) for q in both)
    moved = sum(pu[q] != pn[q] for q in both if q in pu and q in pn)
    out(f"molecules usual {len(tu)} new {len(tn)} both {len(both)}")
    out(f"Q1 at cap (n_records >= 10001): {cap}; max n_records new {max(int(r[1]) for r in tn.values())}; >51 new {sum(int(r[1]) > 51 for r in tn.values())} usual {sum(int(r[1]) > 51 for r in tu.values())}")
    out(f"Q2 tie set changed: {flip} ({100 * flip / max(n, 1):.4f} %)")
    out(f"Q3 primaries moved: {moved} ({100 * moved / max(len(both), 1):.4f} %)")
    out("Q4 usual\\new " + " ".join(f"{u}>{v}:{k}" for (u, v), k in sorted(x.items())))
    return cap, flip, moved
if sys.argv[1:] == ['--selftest']:
    r = lambda q, n, c: [q, str(n), '', '', '', '', '', '', c]
    tu = {'a': r('a', 2, 'near'), 'b': r('b', 1, 'single'), 'c': r('c', 2, 'clear')}
    tn = {'a': r('a', 10001, 'near'), 'b': r('b', 2, 'exact'), 'c': r('c', 1, 'single')}
    assert compare(tu, tn, {'a': ('c1', '5'), 'b': ('c1', '9')}, {'a': ('c1', '5'), 'b': ('c2', '9')}, out=lambda s: None) == (1, 1, 1)
    print('selftest ok')
else:
    u, v = sys.argv[1:3]
    compare(ties(u + '.ties.tsv'), ties(v + '.ties.tsv'), prim(u + '.molecules.tsv'), prim(v + '.molecules.tsv'))
