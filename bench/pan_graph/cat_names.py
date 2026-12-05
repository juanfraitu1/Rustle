#!/usr/bin/env python3
"""Row 2152: gene names of an independent annotation (CAT bed, name in column 13) on copy-table rows.

    cat_names.py TAG=CAT.bed=MAP.tsv,... ROWS.tsv=NAME_REGEX ...

MAP.tsv: CAT contig, genome contig. Per kind of row in the genomes that have a CAT file: silent (no CAT model
overlaps the row's place), family (a CAT model there has a name matching the regex), other (models, none matching).
"""
import sys, re, collections

def main(a):
    X = collections.defaultdict(list)
    for x in a[0].split(','):
        t, bed, mp = x.split('='); m = dict(l.split('\t')[:2] for l in open(mp))
        for f in (l.rstrip('\n').split('\t') for l in open(bed)): X[t, m.get(f[0], f[0])].append((int(f[1]), int(f[2]), f[12]))
    tags = {t for t, _ in X}; T = collections.Counter(); kinds = ('member', 'whole', 'candidate', 'piece', 'fragment', 'partner')
    for spec in a[1:]:
        p, rx = spec.split('=', 1); rx = re.compile(rx, re.I); K = collections.Counter(); ex = collections.Counter()
        for c in (l.rstrip('\n').split('\t') for l in list(open(p))[1:]):
            if c[0] not in tags: continue
            lo, hi = map(int, c[9].split('-')); nm = {n for s, e, n in X[c[0], c[1]] if s < hi and e > lo}
            call = 'silent' if not nm else 'family' if any(rx.search(n) for n in nm) else 'other'; K[c[12], call] += 1
            if c[12] == 'candidate' and call == 'other': ex.update(nm)
        T.update(K); print(p, {k: {x: K[k, x] for x in ('family', 'other', 'silent')} for k in kinds if sum(K[k, x] for x in ('family', 'other', 'silent'))}, 'other names on candidates:', [n for n, _ in ex.most_common(5)])
    print('pooled', {k: {x: T[k, x] for x in ('family', 'other', 'silent')} for k in kinds})

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        import tempfile, io, contextlib
        d = tempfile.mkdtemp(); open(d + '/m.tsv', 'w').write('CM1\tc1\t9\n'); open(d + '/c.bed', 'w').write('\t'.join(['CM1', '100', '200', 'x', '0', '+', '0', '0', '0', '1', '100', '0', 'FAMA2']) + '\n')
        open(d + '/r.tsv', 'w').write('h\n' + '\n'.join('\t'.join(['T', 'c1', '0', '0', '+', '.', '.', '.', '1', pl, '.', '0', k, '1']) for pl, k in (('150-300', 'member'), ('200-300', 'candidate'), ('50-150', 'whole'))) + '\n')
        b = io.StringIO()
        with contextlib.redirect_stdout(b): main([f'T={d}/c.bed={d}/m.tsv', d + '/r.tsv=^FAMA']); main([f'T={d}/c.bed={d}/m.tsv', d + '/r.tsv=^ZZ'])
        o = b.getvalue(); assert "'member': {'family': 1, 'other': 0, 'silent': 0}" in o and "'candidate': {'family': 0, 'other': 0, 'silent': 1}" in o and "'whole': {'family': 0, 'other': 1, 'silent': 0}" in o, o; print('cat_names selftest ok')
    else: main(sys.argv[1:])
