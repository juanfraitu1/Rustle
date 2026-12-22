#!/usr/bin/env python3
"""For each single-exon family copy some arm models (sexcopies rule) but Rustle (18 Dec) does not: the polish rule that dropped a
Rustle single-exon transcript there (x.polish_reasons.tsv, same strand, reciprocal overlap >= 0.5), else 'not built' / other.
sexledger.py TARGETS RUSTLE_RUN_PREFIX LABEL=GTF ..."""
import sys, os, re, collections
sys.path.insert(0, os.environ['RUSTLE'] + '/bench/denovo_eval')
import famtruth as F
tfile, pre, arms = sys.argv[1], sys.argv[2], [a.split('=', 1) for a in sys.argv[3:]]
G = F.load_cat(); fam = {}
for l in list(open(tfile))[1:]:
    t, _, g = l.rstrip('\n').split('\t')[:3]
    if len(F._union(G[g]['exons'])) == 1: fam[g] = t
def recip(s, e, gs, ge):
    ov = min(e, ge) - max(s, gs); return ov > 0 and ov >= 0.5 * (ge - gs) and ov >= 0.5 * (e - s)
def mono(path):
    tx = collections.defaultdict(list); meta = {}
    for line in open(path):
        f = line.split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        m = re.search(r'transcript_id "([^"]+)"', f[8])
        if m: tx[m.group(1)].append((int(f[3]) - 1, int(f[4]))); meta[m.group(1)] = (f[0], f[6])
    return [(meta[t][0], meta[t][1], ex[0][0], ex[0][1]) for t, ex in tx.items() if len(ex) == 1]
def hits(ms):
    out = set()
    for g in fam:
        (gs, ge), = F._union(G[g]['exons']); c, st = G[g]['chrom'], G[g]['strand']
        if any(m[0] == c and m[1] == st and recip(m[2], m[3], gs, ge) for m in ms): out.add(g)
    return out
res = {l: hits(mono(p)) for l, p in arms}
rus = res['Rustle_default_1218']; other = set().union(*(v for k, v in res.items() if not k.startswith('Rustle')))
pr = [l.rstrip('\n').split('\t') for l in open(pre + '.polish_reasons.tsv')][1:]
ms_x = mono(pre + '.gtf'); built = hits(ms_x)
cause = collections.Counter(); rows = []
for g in sorted(other - rus):
    (gs, ge), = F._union(G[g]['exons']); c, st = G[g]['chrom'], G[g]['strand']
    rules = sorted({r[5] for r in pr if r[1] == c and r[2] == st and ',' not in r[3] and recip(int(r[3].split('-')[0]) - 1, int(r[3].split('-')[1]), gs, ge)})
    if rules: why = 'dropped: ' + '+'.join(rules)
    elif g in built: why = 'in x.gtf, lost after assembly'
    else:  # one-sided: a Rustle single exon (kept or dropped) covering >= half of the gene
        cov = lambda m: min(m[3], ge) - max(m[2], gs) >= 0.5 * (ge - gs)
        kept = [m for m in ms_x if m[0] == c and cov(m)]
        drop = [(r[2], r[5]) for r in pr if r[1] == c and ',' not in r[3] and cov((c, r[2], int(r[3].split('-')[0]) - 1, int(r[3].split('-')[1])))]
        same = [m for m in kept if m[1] == st] + [d for d in drop if d[0] == st]
        if same: why = 'built too long' + (' and dropped: ' + '+'.join(sorted({d[1] for d in drop if d[0] == st})) if any(d[0] == st for d in drop) else '')
        elif kept or drop: why = 'only on the other strand'
        else: why = 'no single-exon model'
    cause[why] += 1; rows.append(f"{fam[g]}\t{G[g]['name']}\t{c}:{gs+1}-{ge}{st}\t{why}\t" + ','.join(k for k, v in res.items() if g in v))
print('\n'.join(rows)); print('#', dict(cause), file=sys.stderr)
