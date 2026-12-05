#!/usr/bin/env python3
"""Row 2156: copy tables against Yoo's per-copy gene sheets (sheets 35 and 40 of the supplement workbook).

usage: yoo_copies.py CONTIGS.tsv SHEET.tsv[,SHEET.tsv] FAMILY=ROWS.tsv ...
CONTIGS.tsv: GenBank name <tab> name in our genomes (from the assembly reports). Human rows keep their chr names.
A Yoo gene belongs to a family when at least half of its human rows match a counted human row of the family (human
is used for this only). Scored on the apes: T1 Yoo rows matched by a counted row; T2 counted rows without a Yoo row,
in the genomes where Yoo lists the gene. Match = overlap of at least half of the shorter interval, same contig.
"""
import sys, collections

def match(a, b): return min(a[1], b[1]) - max(a[0], b[0]) >= 0.5 * min(a[1] - a[0], b[1] - b[0])

def main(a):
    cm = dict(l.rstrip('\n').split('\t')[:2] for l in open(a[0])); Y = collections.defaultdict(set)
    for p in a[1].split(','):
        for c in (l.rstrip('\n').split('\t') for l in list(open(p))[1:]):
            if len(c) > 5 and c[2].isdigit() and c[3].isdigit(): Y[c[5]].add((c[0], cm.get(c[1], c[1]), int(c[2]) - 1, int(c[3])))
    T = {}
    for f, path in (x.split('=') for x in a[2:]):
        T[f] = [(c[0], c[1], tuple(map(int, c[9].split('-'))), c[12]) for c in (l.rstrip('\n').split('\t') for l in list(open(path))[1:])]
    hit = lambda y, f, counted: [i for i, r in enumerate(T[f]) if r[0] == y[0] and r[1] == y[1] and match(y[2:], r[2]) and (r[3] in ('member', 'whole') or not counted)]
    n = k = ka = 0; seen = set(); scope = set(); per = collections.defaultdict(lambda: [0, 0, 0]); genes = collections.defaultdict(list)
    for g, rows in sorted(Y.items()):
        hs = [y for y in rows if y[0] == 'HSA']
        fs = [f for f in T if hs and 2 * sum(bool(hit(y, f, True)) for y in hs) >= len(hs)]
        if not fs: continue
        f = fs[0]; genes[f].append(g)
        for y in rows:
            if y[0] == 'HSA' or not any(r[0] == y[0] for r in T[f]): continue   # human, or a genome the table lacks (siamang)
            c = hit(y, f, True); n += 1; k += bool(c); ka += bool(hit(y, f, False)); per[f][0] += 1; per[f][1] += bool(c); seen |= {(f, i) for i in c}; scope.add((f, y[0]))
    ours = [(f, i) for f, t in scope for i, r in enumerate(T[f]) if r[0] == t and r[3] in ('member', 'whole')]; extra = [x for x in ours if x not in seen]
    ex = collections.Counter(f for f, _ in extra); tot = collections.Counter(f for f, _ in ours)
    print(f'families with a Yoo gene {len(genes)} of {len(T)}; Yoo genes {sum(map(len, genes.values()))}')
    print(f'T1 Yoo ape rows matched by a counted row {k} of {n} ({k / max(1, n):.3f}, bar 0.90); by a row of any kind {ka}')
    print(f'T2 counted rows with no Yoo row, where Yoo lists the gene {len(extra)} of {len(ours)} ({len(extra) / max(1, len(ours)):.3f}, bar 0.20)')
    for f in sorted(genes): print(f'  {f}\tgenes {",".join(genes[f])}\tYoo rows matched {per[f][1]} of {per[f][0]}\tour rows without a Yoo row {ex[f]} of {tot[f]}')

if __name__ == '__main__':
    assert match((0, 100), (40, 400)) and not match((0, 100), (60, 400)) and match((0, 1000), (10, 20))   # self-test
    if len(sys.argv) > 3: main(sys.argv[1:])
    else: print(__doc__)
