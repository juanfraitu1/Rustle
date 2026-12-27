#!/usr/bin/env python3
"""effect.py final.gtf REFSEQ.gtf[.gz] OUT.json : what the family step adds to one assembly, against RefSeq (from bench/family_borrowing/effect.py).
Added = transcripts tagged rescued "family". exact = every intron of a RefSeq transcript, same strand. A model is on a gene when at least half
of its exon bases lie in that gene's exons, same strand; genes_new = genes on which only added models lie; primed = added ones with the label primed "1" (row 2652)."""
import gzip, json, re, sys
from collections import defaultdict
gid = lambda a, t: (re.search(r'(?:gene_name|gene_id|gene) "([^"]+)"', a) or [0, t])[1]
def load(p):
    T, ex = {}, defaultdict(list)
    for l in (gzip.open(p, 'rt') if p.endswith('gz') else open(p)):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('exon', 'transcript'): continue
        t = re.search(r'transcript_id "([^"]+)"', f[8])
        if not t: continue
        t = t[1]
        if f[2] == 'exon': ex[t].append((int(f[3]), int(f[4]))); T.setdefault(t, (f[0], f[6], gid(f[8], t), False))
        else: T[t] = (f[0], f[6], gid(f[8], t), 'rescued "family"' in f[8])
    return [(*v, sorted(ex[t])) for t, v in T.items() if ex[t]]
chain = lambda x: (x[0], x[1], tuple((x[4][i][1], x[4][i + 1][0]) for i in range(len(x[4]) - 1)))
def main(gtf, ref, out):
    R = load(ref); K = {chain(x) for x in R if len(x[4]) > 1}; G = defaultdict(list); U = {}; bins = defaultdict(list)
    for x in R: G[x[2], x[0], x[1]] += x[4]
    for k, v in G.items():
        m = []
        for a, b in sorted(v):
            if m and a <= m[-1][1] + 1: m[-1][1] = max(m[-1][1], b)
            else: m.append([a, b])
        U[k] = m
        for y in range(m[0][0] >> 16, (m[-1][1] >> 16) + 1): bins[k[1], k[2], y].append(k)
    def gene(x):
        c, s, e = x[0], x[1], x[4]; best = (0, None)
        for k in sorted({k for y in range(e[0][0] >> 16, (e[-1][1] >> 16) + 1) for k in bins.get((c, s, y), ())}):
            o = sum(max(0, min(b, y) - max(a, z) + 1) for a, b in e for z, y in U[k]); best = max(best, (o, k), key=lambda z: z[0])
        return best[1] if 2 * best[0] >= sum(b - a + 1 for a, b in e) else None
    F = load(gtf); r = {}; g = {}
    for lab, S in (('base', [x for x in F if not x[3]]), ('added', [x for x in F if x[3]])):
        sp = [x for x in S if len(x[4]) > 1]; gs = [gene(x) for x in S]; g[lab] = set(gs) - {None}
        r[lab] = dict(models=len(S), spliced=len(sp), exact=sum(chain(x) in K for x in sp), on_gene=sum(x is not None for x in gs), genes=len(g[lab]))
    r['added']['primed'] = sum('\ttranscript\t' in l and 'primed "1"' in l for l in open(gtf))
    r['genes_new'] = len(g['added'] - g['base']); json.dump(r, open(out, 'w')); print(gtf, r)
if __name__ == '__main__': main(*sys.argv[1:])
