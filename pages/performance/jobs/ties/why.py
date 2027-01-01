#!/usr/bin/env python3
"""why.py SET LOG.chains.tsv.gz OUT.json: why Rustle (today's run with ties, sets.txt) does not report annotated transcripts that >= 2 primary alignments show whole.
LOG = bench/improvement_log/chain_log.py (reads per chain, splice sites); the drop tables are those of the run in sets.txt. Per cause: annotated missed, other chains with >= 2 reads the same cause removed."""
import collections, gzip, json, os, sys
sys.path.insert(0, os.path.expanduser('~/Rustle/bench/improvement_log')); import chain_log as L
n, log, out = sys.argv[1:]; N = os.path.dirname(os.path.abspath(__file__))
_, kind, _, _, truth, keep, _, own = next(l.rstrip('\n').split('|') for l in open(f'{N}/sets.txt') if l.startswith(n + '|'))
run = own[:-len('.final.gtf')]; rep = L.chains(own, keep); drop = L.dropped(run, keep)
cs = L.chains(run + '.chainscore.gtf', keep) if os.path.exists(run + '.chainscore.gtf') else None
sub = collections.defaultdict(lambda: collections.defaultdict(list)); genes = set()
for c, S in rep.items():
    for s, ch in S:
        for x in ch: sub[c][s, x].append(ch)
def inside(c, s, ch): return any(any(r[i:i + len(ch)] == ch for i in range(len(r) - len(ch) + 1)) for r in sub[c].get((s, ch[0]), ()) if len(r) > len(ch))
B = lambda r: 0 if r < 5 else 1 if r < 10 else 2 if r < 50 else 3
H = None; C = collections.defaultdict(lambda: dict(annotated=[0] * 4, other=[0] * 4, inside=0, rep_gene=0, expressed=0, mapq0=0, ex=[])); tot = [0] * 4; got = [0] * 4; wrong = 0; rows = []; gg = set()
with gzip.open(log, 'rt') as h:
    H = {k: i for i, k in enumerate(next(h).rstrip('\n').split('\t'))}
    for l in h:
        f = l.rstrip('\n').split('\t'); r = int(f[H['exact_primary']]); ann = f[H['class']] in ('true', 'annotated_not_simulated')
        k = (f[1], tuple(tuple(map(int, x.split('-'))) for x in f[2].split(','))); has = k in rep.get(f[0], ())
        if ann and has: gg.add((f[0], f[H['gene']]))
        if r < 2: continue
        b = B(r)
        if ann: tot[b] += 1; got[b] += has
        elif has: wrong += 1
        if has: continue
        w = drop.get(f[0], {}).get(k)
        if w == 'after_polishing' and cs is not None: w = 'chain score' if k not in cs.get(f[0], ()) else 'final filters'
        if w is None: w = 'splice sites not GT-AG, GC-AG, AT-AC' if int(f[H['noncanonical_introns']]) else 'not made'
        rows.append((w, ann, b, f, k))
for w, ann, b, f, k in rows:
    c = C[w]; c['annotated' if ann else 'other'][b] += 1
    if ann:
        c['inside'] += inside(f[0], *k); c['rep_gene'] += (f[0], f[H['gene']]) in gg; c['expressed'] += f[H['class']] == 'true'; c['mapq0'] += int(f[H['exact_primary_mapq0']]) * 2 > int(f[H['exact_primary']])
        if b >= 2 and len(c['ex']) < 6: c['ex'].append(f'{f[0]}:{k[1][0][0]}-{k[1][-1][1]} {f[H["gene"]]} reads {f[H["exact_primary"]]} introns {len(k[1])}')
json.dump(dict(set=n, kind=kind, shown=tot, reported=got, wrong_reported=wrong, causes=C), open(out, 'w'))
