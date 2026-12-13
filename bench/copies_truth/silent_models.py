#!/usr/bin/env python3
"""Row 2000, part B: which planted loci of row 1909's set get a transcript, and what the labels say about it.

    silent_models.py COUNTS.tsv LOCI.gtf SCENARIO(G|P) NAME=LABELLED.gtf [...]

A transcript belongs to the planted locus it shares the most exon bases with (>= 50, same contig). Per set, role and
state (expressed / silent in the scenario): loci, loci with a transcript, loci whose transcripts are ALL homology_only
(= found not expressed later), loci with an exact model (same intron chain; one exon: >= 80% both ways)."""
import sys, re, collections

def ov(a, b):
    n = i = j = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if hi > lo: n += hi - lo
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return n
assert ov([(0, 10), (20, 30)], [(5, 25)]) == 10

def exact(a, b):
    if len(a) > 1 or len(b) > 1: return [(x[1], y[0]) for x, y in zip(a, a[1:])] == [(x[1], y[0]) for x, y in zip(b, b[1:])]
    o = ov(a, b); return o >= 0.8 * (a[0][1] - a[0][0]) and o >= 0.8 * (b[0][1] - b[0][0])
assert exact([(0, 10), (20, 30)], [(2, 10), (20, 33)]) and not exact([(0, 100)], [(0, 50)])

def load(p):
    ex = collections.defaultdict(list); meta = {}
    for l in open(p):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9: continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'exon': ex[t].append((int(f[3]) - 1, int(f[4])))
        if f[2] in ('exon', 'transcript'):
            m = re.search(r'copies_status "([^"]+)"', f[8]); g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            meta[t] = (f[0], g, m.group(1) if m else meta.get(t, (0, 0, '.'))[2])
    return {t: (meta[t][0], sorted(set(e)), meta[t][1], meta[t][2]) for t, e in ex.items()}

cnt, gtf, sc, *arms = sys.argv[1:]
rows = [l.rstrip('\n').split('\t') for l in open(cnt)]; ci = rows[0].index(sc)
state = {r[2]: (r[0], r[4], 'expressed' if int(r[ci]) > 0 else 'silent') for r in rows[1:] if r[ci] != 'NA'}
truth = {v[2]: (v[0], v[1]) for v in load(gtf).values() if v[2] in state}
by = collections.defaultdict(list)
for g, (c, e) in truth.items(): by[c].append(g)
print('arm\tset\trole\tstate\tloci\twith a transcript\tall homology_only\texact model\ttranscripts\thomology_only transcripts')
for a in arms:
    name, p = a.split('=', 1); at = collections.defaultdict(list)
    for t, (c, e, g, st) in load(p).items():
        best = max(((ov(e, truth[g][1]), g) for g in by.get(c, ()) if truth[g][1][-1][1] > e[0][0] and truth[g][1][0][0] < e[-1][1]), default=(0, None))
        if best[0] >= 50: at[best[1]].append((e, st))
    C = collections.defaultdict(collections.Counter)
    for g, k in state.items():
        if g not in truth: continue
        c = C[k]; c['loci'] += 1; v = at.get(g, [])
        c['tx'] += len(v); c['txh'] += sum(s == 'homology_only' for _, s in v)
        if v: c['with'] += 1; c['allh'] += all(s == 'homology_only' for _, s in v); c['exact'] += any(exact(e, truth[g][1]) for e, _ in v)
    for k in sorted(C): c = C[k]; print(name, *k, c['loci'], c['with'], c['allh'], c['exact'], c['tx'], c['txh'], sep='\t')
