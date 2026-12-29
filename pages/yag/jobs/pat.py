from q import *
from full import annotated, isfull
import re
TX = {s: annotated(s) for s in G}; L = {n: load(n) for n in BAM}
for n, R in L.items():
    for r in R:
        r['f'] = isfull(r, TX[n[:3]]); x = [b - a for a, b in r['b']]; r['x'] = x[::-1] if G[n[:3]][r['g']]['strand'] == '-' else x
one = lambda R: list({r['m']: r for r in R}.values())
print('repeat exons per molecule: DAZ (72 b, 24 amino acids), RBMY (111 b, 37 amino acids); unique molecules with >= 6 exons (DAZ) / full length (RBMY)')
for fam, size in (('DAZ', 72), ('RBMY', 111)):
    for n, R in L.items():
        C = collections.defaultdict(collections.Counter)
        for r in one([r for r in R if r['fam'] == fam and (r['f'] if fam == 'RBMY' else len(r['x']) >= 6)]): C[r['g'] if r['u'] else 'tied'][sum(abs(e - size) <= 1 for e in r['x'][1:-1])] += 1
        print(fam, n, '; '.join(f'{g}: ' + ' '.join(f'{k}x{v}' for k, v in sorted(c.items())) for g, c in sorted(C.items(), key=lambda k: -sum(k[1].values()))[:9]))
print('\ncopies that differ between individuals of a species (unique molecules; >= 10 in one, <= 1/10 in the other after scaling to the family)')
def cnt(R): return collections.Counter(r['g'] for r in one([r for r in R if r['u']]))
for a, b in (('PTR_9423-1', 'PTR_8720-2'), ('HSA_A119c', 'HSA_A014a')):
    x, y_ = cnt(L[a]), cnt(L[b]); sp = a[:3]; u = cnt(L[sp + '_untargeted'])
    for g in sorted(set(x) | set(y_), key=lambda g: G[sp][g]['group']):
        f = G[sp][g]['group']; fa, fb = sum(v for k, v in x.items() if G[sp][k]['group'] == f), sum(v for k, v in y_.items() if G[sp][k]['group'] == f); s = x[g] / max(1, fa), y_[g] / max(1, fb)
        if max(x[g], y_[g]) >= 10 and min(s) <= max(s) / 5: print(a, b, g, f, G[sp][g]['biotype'], 'd', G[sp][g]['twin_distance'], x[g], y_[g], 'untargeted', u[g], 'replicates', [len({r['rep'] for r in L[k] if r['g'] == g and r['u']}) for k in (a, b)])
print('\npseudogenes: copies seen (>=5 unique molecules) coding / pseudogene; molecules on pseudogenes')
for n, R in L.items():
    p = lambda g: 'pseudo' in (G[n[:3]][g]['biotype'] or ''); s = seen(R); print(n, sum(not p(g) for g in s), sum(map(p, s)), 'of', sum(not p(g) for g in G[n[:3]]), sum(map(p, G[n[:3]])), '; unique molecules', sum(p(r['g']) for r in one([r for r in R if r['u']])), 'of', len(one([r for r in R if r['u']])))
print('\nNM per 100 bases of unique reads at each seen copy: does the individual carry this copy?')
for n in ('PTR_9423-1', 'PTR_8720-2', 'PTR_untargeted'):
    for g in ('LOC745547', 'LOC744070', 'LOC739157'): x = [r['nm'] / sum(b - a for a, b in r['b']) * 100 for r in L[n] if r['g'] == g and r['u']]; print(n, g, len(x), round(st.median(x), 3) if x else None)
