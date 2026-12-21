#!/usr/bin/env python3
"""A1 (PREREG Amendment 3): damping arms off / all / long on one sample. usage: a1_score.py TAG"""
import sys, itertools, collections
t = sys.argv[1]
def pairs(arm):
    f = collections.defaultdict(set)
    for i, l in enumerate(open(f'a1_{t}_{arm}/x.fam.clusters.tsv')):
        c = l.split('\t')
        if i: f[c[0]].add((c[5], c[6], c[7].strip()))
    return {frozenset(p) for m in f.values() for p in itertools.combinations(sorted(m), 2)}, len(f), sum(map(len, f.values()))
def score(arm):
    ls = [l.rstrip('\n').split('\t') for l in open(f'a1_{t}_{arm}/pairscore.txt') if l.strip()]
    return dict(zip(ls[-2], ls[-1]))
P = {a: pairs(a) for a in ('off', 'all', 'long')}; S = {a: score(a) for a in P}
for a in P:
    print(t, a, f'families {P[a][1]} members {P[a][2]} pairs {len(P[a][0])}', '| precision', S[a].get('precision'), 'recall', S[a].get('recall'),
          'hits', S[a].get('hits', S[a].get('tp')), 'false', S[a].get('false', S[a].get('fp')))
k = lambda a, b: len(P[a][0] & P[b][0]) / max(1, len(P[a][0]))
print(t, f"all's pairs kept by long {k('all', 'long'):.4f} | long's pairs in all {k('long', 'all'):.4f} | all's pairs kept by off {k('all', 'off'):.4f} | off's pairs in all {k('off', 'all'):.4f}")
