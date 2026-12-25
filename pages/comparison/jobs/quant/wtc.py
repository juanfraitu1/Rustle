#!/usr/bin/env python3
"""Row 2607 parts 2 and 3 on the three WTC11 replicates (setting P) -> out/wtc.json"""
import json, collections, itertools, os
import numpy as np, warnings; warnings.filterwarnings('ignore')
from scipy.stats import spearmanr
from score import SET, Loci, models, gtf, chain, key, J
# PAGES_LRGASP: the LRGASP Challenge 2 folder (row 2499): ref/v38_sirvs.gtf, figdata/, run/wtc{1,2,3}/x.bam
W = os.environ['PAGES_LRGASP']; T = gtf(W + '/ref/v38_sirvs.gtf')
truth = {l.split('\t')[0]: float(l.rstrip('\n').split('\t')[c]) for h in [open(W + '/figdata/Challenge2_Figures_Data/SIRV-set4_data/raw_data/IsoTools_WTC11_cDNA_PacBio.tsv').read().splitlines()] for c in [h[0].split('\t').index('truth')] for l in h[1:]}
spike = lambda c: c.startswith(('SIRV', 'ERCC')); by = {}
for t, (c, s, g, e) in T.items():
    if spike(c): by[t] = (c, s, e)
miss = [t for t in truth if t not in by]; assert not miss, miss[:5]
ck = collections.defaultdict(list)
for t in truth: c, s, e = by[t]; ck[key(c, s, chain(e)) if chain(e) else 'mono' + c].append(t)          # designed transcripts that share a chain are one item
kind = lambda t: 'ERCC' if by[t][0].startswith('ERCC') else 'long SIRV' if by[t][0] not in {f'SIRV{i}' for i in range(1, 8)} else 'spliced SIRV'
L = Loci({t: v for t, v in T.items() if not spike(v[0])}); out = {'spike': {}, 'rep': {}, 'spike_points': {}}; est = {}
for name, p, how in SET['P']:
    for i in (1, 2, 3):
        d = f'{J}/run/wtc{i}'
        if not os.path.exists(f'{d}/{p}') or (how.startswith('flP') and not os.path.exists(f'{d}/flP.quant.counts.tsv')): print('MISSING', name, i); continue
        M, _, n = models(d, p, how); S = collections.Counter(); lo = collections.Counter(); g = collections.Counter(); h = collections.Counter()
        for c, s, e, x in M:
            ch = chain(e)
            if spike(c):
                lo[c] += x
                if ch: S[key(c, s, ch)] += x
                else: S['mono' + c] += x
            else:
                q = L.at(c, s, e)
                if q: g[q] += x
                if ch: h[key(c, s, ch)] += x
        est.setdefault(name, []).append((S, lo, g, h))
        print(name, i, 'models', n, 'spike share', round(sum(lo.values()) / 1e6, 4), flush=True)
def fit(t, e):
    k = np.median(e[e > 0] / t[e > 0]) if (e > 0).any() else 1; lt, le = np.log2(t + 1), np.log2(e + 1); t1, e1 = t / t.sum() * 1e6, e / max(e.sum(), 1e-9) * 1e6
    return dict(n=len(t), quantified=float((e > 0).mean()), SCC=float(spearmanr(t, e).correlation) if t.std() else None, MRD=float(np.median(np.abs(e1 - t1) / t1)), within20rel=float((np.abs(e / k - t) <= .2 * t).mean()), within2x=float(((e / k <= 2 * t) & (2 * e / k >= t)).mean()),
                off=float(np.median(np.abs(e / k - t)[e > 0] / t[e > 0])) if (e > 0).any() else None)          # typical error of the found ones, after one scale factor per tool
loci = sorted({by[t][0] for t in truth}); lt = np.array([sum(truth[t] for t in truth if by[t][0] == c) for c in loci]); ks = sorted(ck); tt = np.array([sum(truth[t] for t in ck[k]) for k in ks]); kk = np.array([kind(ck[k][0]) for k in ks])
for name, R in est.items():
    r = {}
    for lab, f in (('loci', lambda x: (lt, np.array([x[1][c] for c in loci]))), ('transcripts', lambda x: (tt, np.array([x[0][k] for k in ks])))):
        V = [f(x) for x in R]; r[lab] = {m: np.mean([fit(*v)[m] for v in V if fit(*v)[m] is not None]).item() for m in ('quantified', 'SCC', 'MRD', 'within20rel', 'within2x', 'off')}; r[lab]['n'] = len(V[0][0])
        if lab == 'transcripts':
            for K in ('spliced SIRV', 'long SIRV', 'ERCC'): m = kk == K; r[K] = dict(n=int(m.sum()), **{x: float(np.mean([fit(v[0][m], v[1][m])[x] for v in V])) for x in ('quantified', 'within2x')})
        else: E = np.mean([v[1] for v in V], 0); out['spike_points'][name] = [[c, float(a), float(b)] for c, a, b in zip(loci, lt, E)]
    out['spike'][name] = dict(r, replicates=len(R))
    if len(R) == 3:
        o = {}
        for lab, j in (('loci', 2), ('transcripts', 3)):
            A = np.array([[x[j][k] for x in R] for k in set().union(*(x[j] for x in R))]); m = A.mean(1) >= 1; A = A[m]; B = np.log2(A + 1); cv = B.std(1, ddof=1) / B.mean(1)
            o[lab] = dict(n=int(m.sum()), IM=float(np.sqrt((cv ** 2).mean())), CM=float(np.mean([((A[:, a] >= 1) == (A[:, b] >= 1)).mean() for a, b in itertools.combinations(range(3), 2)])), all3=float((A > 0).all(1).mean()), off=float(np.mean([np.median(np.abs(x - y) / x) for a, b in itertools.permutations(range(3), 2) for m in [(A[:, a] > 0) & (A[:, b] > 0)] for x, y in [(A[m, a], A[m, b])]])), SCC=float(np.mean([spearmanr(A[:, a], A[:, b]).correlation for a, b in itertools.combinations(range(3), 2)])))
        out['rep'][name] = o
json.dump(out, open(J + '/out/wtc.json', 'w'))
for n in out['spike']: print(n, {k: {a: round(b, 3) for a, b in v.items()} for k, v in out['spike'][n].items() if isinstance(v, dict)})
for n in out['rep']: print('replicates', n, {k: {a: round(b, 3) for a, b in v.items()} for k, v in out['rep'][n].items()})
