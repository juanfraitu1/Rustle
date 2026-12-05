#!/usr/bin/env python3
"""Row 2151: does an independent annotation (CAT, exon lines only, no names) place a transcript on a copy-table row?

    cat_support.py TAG=CAT.gff3,... ROWS.tsv ...

Per kind of row: rows in the genomes that have a CAT file, and how many carry a CAT exon on the row's strand inside
the row's place. CAT has no gene names here, so this says "a gene model is there", not "it is this family".
"""
import sys, collections, bisect

def main(a):
    X = {}
    for x in a[0].split(','):
        t, p = x.split('='); d = collections.defaultdict(list)
        for l in open(p):
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon': d[f[0], f[6]].append((int(f[3]) - 1, int(f[4])))
        X[t] = {k: (sorted(v), max(e - s for s, e in v)) for k, v in d.items()}
    def hit(t, c, st, lo, hi):
        v, w = X[t].get((c, st), ([], 0)); i = bisect.bisect_left(v, (lo - w, 0))
        return any(s < hi and e > lo for s, e in v[i:bisect.bisect_left(v, (hi, 0))])
    T = collections.Counter()
    for p in a[1:]:
        K = collections.Counter()
        for c in (l.rstrip('\n').split('\t') for l in list(open(p))[1:]):
            if c[0] not in X: continue
            lo, hi = map(int, c[9].split('-')); K[c[12], 'n'] += 1; K[c[12], 'cat'] += hit(c[0], c[1], c[4], lo, hi)
        T.update(K); print(p, {k: f"{K[k, 'cat']} of {K[k, 'n']}" for k in ('member', 'whole', 'candidate', 'piece', 'fragment', 'partner') if K[k, 'n']})
    print('pooled', {k: f"{T[k, 'cat']} of {T[k, 'n']} ({T[k, 'cat'] / max(1, T[k, 'n']):.3f})" for k in ('member', 'whole', 'candidate', 'piece', 'fragment', 'partner')})

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        import tempfile, os
        d = tempfile.mkdtemp(); open(d + '/c.gff3', 'w').write('c1\tCAT\texon\t101\t200\t.\t+\t.\tParent=x\n')
        open(d + '/r.tsv', 'w').write('h\n' + '\n'.join('\t'.join(['T', 'c1', '0', '0', st, '.', '.', '.', '1', pl, '.', '0', k, '1']) for st, pl, k in (('+', '150-300', 'member'), ('-', '150-300', 'whole'), ('+', '200-300', 'candidate'))) + '\n')
        import io, contextlib; b = io.StringIO()
        with contextlib.redirect_stdout(b): main([f'T={d}/c.gff3', d + '/r.tsv'])
        assert "'member': '1 of 1'" in b.getvalue() and "'whole': '0 of 1'" in b.getvalue() and "'candidate': '0 of 1'" in b.getvalue(), b.getvalue(); print('cat_support selftest ok')
    else: main(sys.argv[1:])
