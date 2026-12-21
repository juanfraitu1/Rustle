#!/usr/bin/env python3
"""Shape label of an SD row without annotation (PREREG Amendment 2, B).
usage: rowshape.py fit PAIRS.tsv BED          thresholds on development pairs, score on held-out pairs
       rowshape.py label BED OUT.bed RULE L K   write the rows NOT labelled gene-shaped (segmental only); prints shares
"""
import sys, re, csv, hashlib, statistics as st
import sddiag as S

BIG = 200


def feats(cigar):
    """(aligned bp, gaps >= BIG on side 1, on side 2)"""
    m = d = i = 0
    for n, op in re.findall(r'(\d+)([MIDX=])', cigar):
        n = int(n)
        if op in 'M=X': m += n
        elif n >= BIG:
            if op == 'D': d += 1
            else: i += 1
    return m, d, i


def gene_shaped(f, rule, L, K):
    m, d, i = f
    short = m <= L
    stair = min(d, i) == 0 and max(d, i) >= K
    return short if rule == 'i' else stair if rule == 'ii' else (short or stair)


def fit(pairs, bed):
    genes, _ = S.load(); S._st['rows'] = S.load_rows(bed)
    dev, held = [], []
    seen = set()
    for r in csv.DictReader(open(pairs), delimiter='\t'):
        if r['cls'] not in ('exon', 'long') or (r['a'], r['b']) in seen:
            continue
        seen.add((r['a'], r['b']))
        A, B = genes[r['a']], genes[r['b']]
        h = S.row_hits(A, (A['s'], A['e']), B, (B['s'], B['e']))
        if not h:
            continue
        def ov(x):
            _, sw, (s1, e1, s2, e2), _ = x
            X, Y = (B, A) if sw else (A, B)
            return min(e1, X['e']) - max(s1, X['s']) + min(e2, Y['e']) - max(s2, Y['s'])
        best = max(h, key=ov)
        row = (r['cls'] == 'exon', feats(best[3][1]))
        key = f"{r['b']}|{r['a']}" if S.os.environ.get('ALT_SPLIT') else f"{r['a']}|{r['b']}"   # ALT_SPLIT=1: post hoc, a split not tied to the sampling order
        (dev if hashlib.md5(key.encode()).hexdigest()[0] in '01234567' else held).append(row)
    def pr(rows, rule, L, K):
        tp = sum(t and gene_shaped(f, rule, L, K) for t, f in rows); p = sum(gene_shaped(f, rule, L, K) for _, f in rows); t = sum(t for t, _ in rows)
        return tp / max(1, t), tp / max(1, p)
    for name, rows in (('development', dev), ('held-out', held)):
        print(name, 'pairs', len(rows), 'gene-shaped (nucmer exon)', sum(t for t, _ in rows),
              '| aligned bp median exon / long', st.median(f[0] for t, f in rows if t), st.median(f[0] for t, f in rows if not t))
    grid = [(rule, L, K) for rule in ('i', 'ii', 'iii') for L in ((0,) if rule == 'ii' else (1000, 1500, 2000, 3000, 5000, 8000, 12000))
            for K in ((0,) if rule == 'i' else (1, 2, 3))]
    for rule in ('i', 'ii', 'iii'):
        b = max((g for g in grid if g[0] == rule), key=lambda g: min(pr(dev, *g)))
        print(f'rule {rule}: best on development L={b[1]} K={b[2]}  development recall {pr(dev, *b)[0]:.3f} precision {pr(dev, *b)[1]:.3f}'
              f'  | held-out recall {pr(held, *b)[0]:.3f} precision {pr(held, *b)[1]:.3f}')


def label(bed, out, rule, L, K):
    n = g = bp = gbp = 0
    with open(out, 'w') as fh:
        for l in open(bed):
            f = l.rstrip('\n').split('\t')
            if f[0][0] == '#' or len(f) < 33:
                fh.write(l); continue
            ft = feats(f[32]); n += 1; bp += ft[0]
            if gene_shaped(ft, rule, int(L), int(K)): g += 1; gbp += ft[0]
            else: fh.write(l)
    print(f'{bed}: rows {n}, gene-shaped {g} ({g / n:.3f}), aligned bases gene-shaped {gbp / bp:.4f}')


if __name__ == '__main__':
    assert feats('100M300D100M10I100M250D5M') == (305, 2, 0) and gene_shaped((305, 2, 0), 'ii', 0, 2) and not gene_shaped((305, 1, 1), 'ii', 0, 1)
    fit(*sys.argv[2:4]) if sys.argv[1] == 'fit' else label(*sys.argv[2:7])
