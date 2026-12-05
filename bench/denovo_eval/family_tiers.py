#!/usr/bin/env python3
"""Row 2163: the multi-copy tier of a stage family.

usage: family_tiers.py COPIES.tsv GATED.paf[,GATED2.paf] THRESHOLD OUT.tsv      (--selftest)
Inside each family of COPIES.tsv (the `families` stage table), loci are joined when a stored alignment record of the
pair has identity >= THRESHOLD (identity = 1 - de, the gap-compressed divergence; records of >= 300 columns).
Writes the same table with family_id = FAMILY.k for every joined group of two or more loci; other rows are dropped.
PAF names are CHROM:LOCUS_START+1-LOCUS_END of the table.
"""
import sys, collections

def groups(nodes, edges):                                  # connected components, as lists
    p = {n: n for n in nodes}
    def f(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for a, b in edges: p[f(a)] = f(b)
    g = collections.defaultdict(list)
    for n in nodes: g[f(n)].append(n)
    return list(g.values())

def main(a):
    thr = float(a[2]); L = list(open(a[0])); rows = [l.rstrip('\n').split('\t') for l in L[1:]]
    key = lambda r: f'{r[3]}:{int(r[18]) + 1}-{r[19]}'
    fam = {key(r): r[0] for r in rows}; seen = set(); E = set()
    for p in a[1].split(','):
        for l in open(p):
            c = l.split('\t')
            if c[0] == c[5] or c[0] not in fam or c[5] not in fam: continue
            seen.add(c[0]); seen.add(c[5])
            if fam[c[0]] != fam[c[5]] or int(c[10]) < 300: continue
            de = next((float(x[5:]) for x in c[12:] if x.startswith('de:f:')), None)
            if de is not None and 1 - de >= thr: E.add((c[0], c[5]))
    byf = collections.defaultdict(list)
    for k, f in fam.items(): byf[f].append(k)
    new = {}
    for f, ks in byf.items():
        for i, g in enumerate(x for x in groups(ks, [e for e in E if fam[e[0]] == f]) if len(x) > 1):
            for k in g: new[k] = f'{f}.{i}'
    with open(a[3], 'w') as o:
        o.write(L[0])
        for r in rows:
            if key(r) in new: o.write('\t'.join([new[key(r)]] + r[1:]) + '\n')
    print(f'tier {thr}: loci {len(fam)} in {len(byf)} families; without a stored record {len(set(fam) - seen)}; joined {len(new)} in {len(set(new.values()))} multi-copy families; families with a multi-copy part {len({v.rsplit(".", 1)[0] for v in new.values()})}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert sorted(map(sorted, groups('abcd', [('a', 'b'), ('b', 'c')]))) == [['a', 'b', 'c'], ['d']]; print('family_tiers selftest ok')
    elif len(sys.argv) == 5: main(sys.argv[1:])
    else: sys.exit(__doc__)
