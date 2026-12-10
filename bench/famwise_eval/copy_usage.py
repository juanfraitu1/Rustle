#!/usr/bin/env python3
"""Does a family's expression move between its copies from one sample to another (register 2254).

    copy_usage.py A.eq.loci.tsv B.eq.loci.tsv [--out CALLS.tsv]      (both from eq_classes.py on the SAME gene models)

Counts = placed_w (reads that fit the locus alone within the window). Family = loci in one wide group in either sample.
Tested: >= 2 loci with >= 5 reads over both samples and >= 30 reads in each. Call: chi-square (loci x samples),
Benjamini-Hochberg 0.05 over the tested families, and a locus whose share differs by >= 0.20."""
import sys, csv, collections

def families(tabs):
    par = {}
    def find(x):
        while par.setdefault(x, x) != x: par[x] = par[par[x]]; x = par[x]
        return x
    for i, t in enumerate(tabs):
        for l, r in t.items():
            if r['group_w'] not in ('', '.'): par[find(l)] = find((i, r['group_w']))
    fam = collections.defaultdict(list)
    for l in set().union(*tabs): fam[find(l)].append(l)
    return [sorted(v) for v in fam.values() if len(v) > 1]

def test(fams, ca, cb):
    """-> rows (loci, n_a, n_b, p, max share shift) of the tested families"""
    from scipy.stats import chi2_contingency
    out = []
    for f in fams:
        loci = [l for l in f if ca.get(l, 0) + cb.get(l, 0) >= 5]
        a = [ca.get(l, 0) for l in loci]; b = [cb.get(l, 0) for l in loci]
        if len(loci) < 2 or sum(a) < 30 or sum(b) < 30: continue
        out.append((loci, sum(a), sum(b), chi2_contingency([a, b])[1], max(abs(x / sum(a) - y / sum(b)) for x, y in zip(a, b))))
    return out

def bh(ps):
    n = len(ps); q = [1.0] * n; m = 1.0
    for rank, i in sorted(enumerate(sorted(range(n), key=lambda i: ps[i]), 1), reverse=True):
        m = min(m, ps[i] * n / rank); q[i] = m
    return q

def selftest():
    fams = [['a', 'b'], ['c', 'd'], ['e', 'f']]
    rows = test(fams, {'a': 100, 'b': 100, 'c': 190, 'd': 10, 'e': 3, 'f': 2}, {'a': 105, 'b': 95, 'c': 20, 'd': 180, 'e': 2, 'f': 1})
    assert len(rows) == 2 and rows[0][3] > 0.5 and rows[1][3] < 1e-20 and abs(rows[1][4] - 0.85) < 1e-9
    assert bh([0.01, 0.04, 0.03]) == [0.03, 0.04, 0.04]
    t = [{'a': {'group_w': 'G1'}, 'b': {'group_w': '.'}, 'c': {'group_w': '.'}}, {'a': {'group_w': 'G9'}, 'b': {'group_w': 'G9'}, 'c': {'group_w': '.'}}]
    assert families(t) == [['a', 'b']]
    print('copy_usage selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    tabs = [{r['locus']: r for r in csv.DictReader(open(p), delimiter='\t')} for p in sys.argv[1:3]]
    ca, cb = ({l: int(r['placed_w']) for l, r in t.items()} for t in tabs)
    rows = test(families(tabs), ca, cb); q = bh([r[3] for r in rows])
    calls = [(r, x) for r, x in zip(rows, q) if x < 0.05 and r[4] >= 0.20]
    print(f'tested families {len(rows)}, significant {sum(x < 0.05 for x in q)}, calls (and shift >= 0.20) {len(calls)} = {len(calls) / max(1, len(rows)):.3f}')
    if '--out' in sys.argv:
        with open(sys.argv[sys.argv.index('--out') + 1], 'w') as w:
            w.write('loci\tcounts_a\tcounts_b\tp\tq\tshift\tcall\n')
            for r, x in zip(rows, q):
                w.write('\t'.join([','.join(r[0]), ','.join(str(ca.get(l, 0)) for l in r[0]), ','.join(str(cb.get(l, 0)) for l in r[0]), f'{r[3]:.3g}', f'{x:.3g}', f'{r[4]:.3f}', str(int(x < 0.05 and r[4] >= 0.20))]) + '\n')
