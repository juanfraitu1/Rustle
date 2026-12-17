#!/usr/bin/env python3
"""Where SEDEF's bases (pairs >= 0.90, >= 1 kb, as v1_compare) are lost in an sd-scan run (SDSCAN4).
    loss.py TRUTH.bed PREFIX   ->  share of truth bp: covered by ok pairs >= 90 / by ok pairs < 90 / by repeat / self /
    weak pairs / inside a block only / a candidate window only / nothing (first match in that order)."""
import collections, os, sys

def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out

def sub(a, b):
    """a minus b, both merged"""
    out, j = [], 0
    for s, e in a:
        cur = s
        while j < len(b) and b[j][1] <= cur: j += 1
        k = j
        while k < len(b) and b[k][0] < e:
            if b[k][0] > cur: out.append([cur, b[k][0]])
            cur = max(cur, b[k][1]); k += 1
        if cur < e: out.append([cur, e])
    return out

def tot(d): return sum(e - s for v in d.values() for s, e in v)

truth, pre = sys.argv[1], sys.argv[2]
T = collections.defaultdict(list)
for l in open(truth):
    f = l.split('\t')
    col = 20 if '.' in f[20] else 21   # identity column, as stage_recall.py reads it
    if float(f[col]) >= 0.9 and min(int(f[2]) - int(f[1]), int(f[5]) - int(f[4])) >= 1000:
        T[f[0]].append((int(f[1]), int(f[2]))); T[f[3]].append((int(f[4]), int(f[5])))
rest = {c: merge(v) for c, v in T.items()}
total = tot(rest)
cats = collections.OrderedDict((k, collections.defaultdict(list)) for k in ['ok>=90', 'ok<90', 'repeat', 'self', 'weak', 'block', 'candidate'])
# since sd-scan v6 the masked pass's kept pairs (genome coordinates) are in PREFIX.sd.masked.pairs.tsv and in the BED
for l in [l for p in (pre + '.sd.pairs.tsv', pre + '.sd.masked.pairs.tsv') if os.path.exists(p) for l in open(p)]:
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t')
    st, idn = f[10], float(f[8])
    k = ('ok>=90' if idn >= 90 else 'ok<90') if st == 'ok' else st
    if min(int(f[2]) - int(f[1]), int(f[5]) - int(f[4])) < 1000 and k == 'ok>=90': k = 'ok<90'
    cats[k][f[0]].append((int(f[1]), int(f[2]))); cats[k][f[3]].append((int(f[4]), int(f[5])))
for l in open(pre + '.sd.blocks.tsv'):
    if l.startswith('#'): continue
    f = l.split('\t'); cats['block'][f[0]].append((int(f[1]), int(f[2]))); cats['block'][f[3]].append((int(f[4]), int(f[5])))
for l in open(pre + '.sd.candidates.tsv'):
    if l.startswith('#'): continue
    f = l.split('\t'); cats['candidate'][f[0]].append((int(f[1]), int(f[2]))); cats['candidate'][f[3]].append((int(f[4]), int(f[5])))
print(f'truth bp {total}')
for k, d in cats.items():
    nxt = {c: sub(v, merge(d.get(c, []))) for c, v in rest.items()}
    print(f'{k}\t{(tot(rest) - tot(nxt)) / total:.4f}')
    rest = nxt
print(f'nothing\t{tot(rest) / total:.4f}')
