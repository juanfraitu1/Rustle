"""summary.py SITES.tsv [GENETREES.tsv PARS.tsv SD.bed]: D = (HG - CG) / (HG + CG) with 5 Mb block jackknife"""
import sys, csv, math, collections, bisect
import numpy as np
rows = list(csv.DictReader(open(sys.argv[1]), delimiter='\t')); blk = lambda r: (r['chrom'], int(r['start']) // 5_000_000)
def D(items, lab):   # items: (block, hg, cg)
    b = collections.defaultdict(lambda: [0, 0])
    for k, h, c in items: b[k][0] += h; b[k][1] += c
    a = np.array([v for v in b.values() if sum(v)], float)
    if len(a) < 3: return
    t = a.sum(0); d = (t[0] - t[1]) / t.sum(); l = t - a; j = (l[:, 0] - l[:, 1]) / l.sum(1); n = len(a); se = math.sqrt((n - 1) / n * ((j - j.mean()) ** 2).sum())
    print(f'{lab:58s} HG {t[0]:7.0f}  CG {t[1]:7.0f}  D {d:+.4f}  se {se:.4f}  z {d / se:+.2f}  naive z {(t[0] - t[1]) / math.sqrt(t.sum()):+.2f}'); return d
g = lambda r, p, k: sum(int(r[f'{p}_{x}']) for x in k)
A = ('tv', 'ts', 'cpg'); auto = [r for r in rows if r['chrom'] not in ('chrX', 'chrY')]
print('== sites'); 
for lab, rr in (('all genes', rows), ('without X, Y', auto)): D([(blk(r), g(r, 'HG', A), g(r, 'CG', A)) for r in rr], lab)
D([(blk(r), g(r, 'ppa_HG', A), g(r, 'ppa_CG', A)) for r in rows], 'all genes, bonobo in place of chimpanzee')
for lab, k in (('transversions', ('tv',)), ('transitions outside CpG', ('ts',)), ('all outside CpG', ('tv', 'ts')), ('transitions at CpG', ('cpg',))): D([(blk(r), g(r, 'HG', k), g(r, 'CG', k)) for r in rows], lab)
if len(sys.argv) > 2:
    t = {r['gene']: r for r in csv.DictReader(open(sys.argv[2]), delimiter='\t')}; rt = [r for r in rows if r['gene'] in t and t[r['gene']]['trio_branch'] and float(t[r['gene']]['trio_branch']) > 1e-5]
    G = lambda rr: [(blk(r), int(t[r['gene']]['trio'] == 'human+gorilla'), int(t[r['gene']]['trio'] == 'chimp+gorilla')) for r in rr]
    print('== gene trees'); D(G(rt), 'resolved gene trees'); D(G([r for r in rt if r['chrom'] not in ('chrX', 'chrY')]), 'without X, Y')
    if len(sys.argv) > 3: p = {r['gene']: r for r in csv.DictReader(open(sys.argv[3]), delimiter='\t')}; D(G([r for r in rt if p[r['gene']]['trees_tied_best'] == '1']), 'one most parsimonious tree only')
    for m in (1e-4, 5e-4, 1e-3): D(G([r for r in rt if float(t[r['gene']]['trio_branch']) > m]), f'branch longer than {m}')
if len(sys.argv) > 4:
    sd = collections.defaultdict(list)
    for l in open(sys.argv[4]):
        c = l.split('\t'); 
        if c[0].startswith('chr'): sd[c[0]].append((int(c[1]), int(c[2])))
    mg = {}
    for c, v in sd.items():
        o = []
        for s, e in sorted(v):
            if o and s <= o[-1][1]: o[-1][1] = max(o[-1][1], e)
            else: o.append([s, e])
        mg[c] = o
    def insd(r):
        v = mg.get(r['chrom'], []); i = bisect.bisect_right([x[0] for x in v], int(r['end'])) - 1; return i >= 0 and v[i][1] >= int(r['start'])
    out = [r for r in rows if not insd(r)]; print('== genes outside segmental duplications', len(out), 'of', len(rows)); s = {r['gene'] for r in out}
    D([(blk(r), g(r, 'HG', A), g(r, 'CG', A)) for r in out], 'sites'); D(G([r for r in rt if r['gene'] in s]), 'gene trees'); D([(blk(r), g(r, 'HG', A), g(r, 'CG', A)) for r in rows if r['gene'] not in s], 'sites, genes touching a duplication'); D(G([r for r in rt if r['gene'] not in s]), 'gene trees, touching a duplication')
    print('== by who assembled the model (human-anchored set)'); src = {}
    import re
    for l in open(sys.argv[5]):
        if '\ttranscript\t' in l: src[re.search('transcript_id "([^"]+)"', l).group(1)] = re.search('from "([^"]*)"', l).group(1)
    for lab, f in (('human only', lambda x: x == 'HSA'), ('an orangutan, not human', lambda x: 'P' in x and ('PPY' in x or 'PAB' in x) and 'HSA' not in x), ('gorilla, not human', lambda x: 'GGO' in x and 'HSA' not in x), ('chimpanzee or bonobo, not human', lambda x: ('PTR' in x or 'PPA' in x) and 'HSA' not in x)):
        D([(blk(r), g(r, 'HG', A), g(r, 'CG', A)) for r in rows if f(src[r['gene']])], 'sites: ' + lab); D(G([r for r in rt if f(src[r['gene']])]), 'gene trees: ' + lab)
