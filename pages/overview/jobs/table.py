#!/usr/bin/env python3
"""table.py RUN_DIR COMPARISON_RUN: out/SET.json (tied.py) + locus.json (locus.py) + the Y copies (comparison/jobs/3c_mm_score.sh) -> ../tables/overview.json"""
import collections, json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); D, C = sys.argv[1:3]; sets = [l.split('|')[0] for l in open(os.environ['TIES_RUN'] + '/sets.txt')]
# ribosomal DNA arrays of CHM13 (censat v2.1, rDNA_*): their units are not gene copies
RDNA = dict(chr13=(5770548, 9348041), chr14=(2099537, 2817811), chr15=(2506442, 4707485), chr21=(3108298, 5612715), chr22=(4793794, 5720650))
R = {s: json.load(open(f'{D}/out/{s}.json')) for s in sets}; grid, sim, lib, n = collections.Counter(), collections.Counter(), [], 0
for s, r in R.items():
    if r['kind'] == 'real':
        g = [x for x in r['copies'] if x[0] >= 2]; lib.append([s, sum(x[2] for x in g), sum(x[2] for x in g if x[1] < x[0]), sum(x[2] for x in g if not x[1])])
        for a, b, k in g: grid[min(a, 5), min(b, 5)] += k     # 5 = five or more
        for a, b, k in g: grid['less' if b < a else 'all', 0] += k
    elif s.startswith('sim_'):
        n += r['sim']['transcripts']
        for k, v in r['sim']['sets']: sim[tuple(k)] += v
assert sum(sim.values()) == n and sum(x[1] for x in lib) == grid['less', 0] + grid['all', 0] and sum(x[2] for x in lib) == grid['less', 0]
E = [[c, (a + b) // 2, 2 if c in RDNA and RDNA[c][0] - 50000 < a < RDNA[c][1] + 50000 else s] for c, a, b, s in R['A119b']['extra']]
fa = next(l.split('|')[3] for l in open(os.environ['TIES_RUN'] + '/sets.txt') if l.startswith('A119b|')); chrom = [[f[0], int(f[1])] for f in (l.split('\t') for l in open(fa + '.fai')) if f[0] != 'chrM']
Y = {}
for d in ('a1', 'or'):
    S = collections.defaultdict(set)
    for l in list(open(f'{C}/mm/{d}/copies.sets.tsv'))[1:]: f, g, t = l.rstrip('\n').split('\t'); S[f, g].add(dict(Rustle_primary='primary', Rustle_default='ties').get(t, t.split('_')[0]))     # FLAIR, IsoQuant: found with or without the switch for multimappers
    tot = next(int(l.split('\t')[1]) for l in open(f'{C}/mm/{d}/copies.tsv') if l.startswith('ALL')); K = collections.Counter(tuple(sorted(v)) for v in S.values()); Y[d] = dict(members=tot, none=tot - len(S), sets=[[list(k), v] for k, v in K.most_common()])
L = []
for g in json.load(open(D + '/locus.json')):
    if g['name'] not in ('SSX4', 'CFC1'): continue
    P = []
    for p in g['places']:
        st, name, _ = max(p['ref'], key=lambda m: len(m[2])); ref = max((m[2] for m in p['ref'] if m[0] == st), key=len); a, b = ref[0][0] - 200, ref[-1][1] + 200
        rd = sorted(([k, B] for _, k, s, B in p['reads'] if s == st and len(B) > 1 and B[0][0] >= a and B[-1][1] <= b), key=lambda r: ({'tie': 0, 'own': 1, 'sec': 2}[r[0]], r[1]))
        P.append(dict(gene=name, chrom=p['chrom'], strand=st, ref=ref, reads=rd, primary=[m[2] for m in p['primary'] if m[0] == st], ties=[m[2] for m in p['ties'] if m[0] == st]))
    L.append(P)
json.dump(dict(libraries=lib, grid=[[*k, v] for k, v in sorted(x for x in grid.items() if isinstance(x[0][0], int))], sim=dict(transcripts=n, sets=[[list(k), v] for k, v in sim.most_common()]), extra=E, other=R['A119b']['other_in_sd'], chrom=chrom, y=Y, loci=L), open(f'{H}/../tables/overview.json', 'w'), separators=(',', ':'))
print(lib, sorted(grid.items(), key=str), collections.Counter(e[2] for e in E), [[(p['gene'], collections.Counter(r[0] for r in p['reads']), len(p['primary']), len(p['ties'])) for p in g] for g in L], sep='\n')
