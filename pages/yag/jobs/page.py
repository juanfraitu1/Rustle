"""page.py: every table of the tab -> tab/yag.json, PAGE.txt. Spliced molecules throughout (amendment 2); 'all' = unspliced included."""
import re, hashlib, pysam
from q import *
from full import annotated, isfull
random.seed(1229); L = {n: load(n) for n in BAM}; TX = {s: annotated(s) for s in G}; tot = {n: json.load(open(f'{O}/tab/{n}.total.json')) for n in BAM}
ps = lambda s, g: 'pseudo' in (G[s][g]['biotype'] or ''); mols = lambda R: list({r['m']: r for r in sorted(R, key=lambda r: r['len'])}.values())   # the longest read stands for its molecule
for n, R in L.items():
    for r in R: r['len'] = sum(b - a for a, b in r['b']); r['f'] = isfull(r, TX[n[:3]])
S = {n: [r for r in R if r['c']] for n, R in L.items()}; NAME = dict(PTR='Chimpanzee 8720-2', PPA='Bonobo 5013', PAB='Sumatran orangutan 1991-51', PPY='Bornean orangutan 3405')
D = dict(name=NAME, pair=PAIR, bins=[b[0] for b in BINS], fam=FAM, lib={}, curve={}, match={}, share={}, daz={}, loci={})
for n, R in L.items():
    s = n[:3]; x = S[n]; a = seen(x); f = seen([r for r in x if r['f']], 3); twin = lambda g: bin_(G[s][g]['twin_distance'])
    D['lib'][n] = dict(reads=tot[n]['reads'], yag=len(R), sreads=len(x), mol=nmol(x), genes=len(G[s]), pseudo=sum(ps(s, g) for g in G[s]), seen=len(a), full=len(f), all=len(seen(R)), seen_pseudo=sum(ps(s, g) for g in a), chains=chains(x),
        twin=[(sum(twin(g) == b[0] for g in G[s]), sum(twin(g) == b[0] for g in a)) for b in BINS], med=st.median(r['len'] for r in x), fullshare=nmol([r for r in x if r['f']]) / nmol(x),
        tie=[(len(v), sum(not r['u'] for r in v)) for lo, hi in ((0, 300), (300, 600), (600, 1000), (1000, 1500), (1500, 2500), (2500, 10**9)) for v in [[r for r in x if lo <= r['len'] < hi]]],
        hist={k: [sum(i * 200 <= r['len'] < (i + 1) * 200 for r in v) for i in range(20)] for k in ('TSPY', 'RBMY', 'DAZ', 'CDY') for v in [[r for r in x if r['fam'] == k]]}, share=[len({r['m'] for r in x if r['fam'] == k}) for k in FAM])
D['bio'] = {n: 1 for n in ()}
for sp, n in PAIR.items():
    u, t = S[sp + '_untargeted'], S[n]; a, b = seen(u), seen(t); fa, fb = (seen([r for r in v if r['f']], 3) for v in (u, t)); assert not a - b and not fa - fb, (n, a - b, fa - fb)
    for k in (sp + '_untargeted', n):
        D['curve'][k] = [(0, 0)]
        for f in (1/128, 1/64, 1/32, 1/16, 1/8, 1/4, 1/2, 1): d = [random.sample(S[k], round(len(S[k]) * f)) for _ in range(20 if f < 1 else 1)]; D['curve'][k].append((round(st.mean(map(nmol, d)), 1), round(st.mean(len(seen(x)) for x in d), 2)))
    M = nmol(u); d = []
    for _ in range(100):
        x = t[:]; random.shuffle(x); ms = set()
        for i, r in enumerate(x):
            ms.add(r['m'])
            if len(ms) == M: break
        d.append(len(seen(x[:i + 1])))
    d.sort(); D['match'][n] = dict(mol=M, unt=len(a), drawn=st.mean(d), lo=d[2], hi=d[97])
# DAZ repeats in the read itself
for n in BAM:
    s = n[:3]
    if s in ('PAB', 'PPY'): continue
    y = next(iter(G[s].values()))['chrom']; want = {}
    for r in mols([r for r in S[n] if r['fam'] == 'DAZ']):
        x = [b - a for a, b in r['b']]; k = [i for i, e in enumerate(x) if abs(e - 72) <= 1]
        if len(k) >= 3 and (len(x) - 1 - k[-1] if G[s][r['g']]['strand'] == '-' else k[0]) >= 3: want[r['q']] = (r['b'][k[0]][0], r['b'][k[-1]][1])
    C = collections.Counter(); off = 0
    for r in pysam.AlignmentFile(BAM[n]).fetch(y):
        if r.flag & 0x900 or r.query_name not in want: continue
        a, b = want[r.query_name]; p, k = r.reference_start, 0
        for op, l in r.cigartuples:
            if op in (0, 7, 8): k += max(0, min(p + l, b) - max(p, a)); p += l
            elif op in (2, 3): p += l
            elif op == 1 and a <= p <= b: k += l
        if abs(k / 72 - round(k / 72)) <= .11: C[round(k / 72)] += 1
        else: off += 1
    D['daz'][n] = dict(n=[C[i] for i in range(21)], off=off)
def rep72(s): # repeat exons in the annotated genes: apes from their RefSeq models
    return sorted(max(sum(abs(b - a - 72) <= 1 for a, b in x) for _, x in TX[s][g]) for g in G[s] if G[s][g]['group'] == 'DAZ')
D['daz_ref'] = {s: rep72(s) for s in ('PTR', 'PPA', 'GGO')}
# the three CDY copies of the chimpanzees
c = {n: collections.Counter(r['g'] for r in mols([r for r in L[n] if r['u'] and r['fam'] == 'CDY'])) for n in BAM if n[:3] == 'PTR'}; D['cdy'] = {g: [c[n][g] for n in ('PTR_untargeted', 'PTR_8720-2', 'PTR_9423-1')] for g in ('LOC739157', 'LOC744070', 'LOC745547')}
# browser: unique molecules at every copy seen in one of the animals; the 24 longest are drawn
for sp in NAME:
    libs = [sp + '_untargeted', PAIR[sp]] + (['PTR_9423-1'] if sp == 'PTR' else []); B = {k: collections.defaultdict(list) for k in libs}
    for k in libs:
        for r in mols([r for r in S[k] if r['u']]): B[k][r['g']].append(r)
    for g in sorted(set().union(*(seen(S[k]) for k in libs))):
        d = G[sp][g]; ref = max(TX[sp][g])[1]; D['loci'][f'{sp}|{g}'] = dict(fam=d['group'], pseudo=ps(sp, g), chrom=d['chrom'], s=int(d['start']), e=int(d['end']), strand=d['strand'], twin=int(d['twin_distance']), ref=ref,
            libs=[(k, len(B[k][g]), [r['b'] for r in sorted(B[k][g], key=lambda r: -r['len'])[:24]]) for k in libs])
new = sorted((f'{sp}|{g}' for sp, n in PAIR.items() for g in seen(S[n]) - seen(S[sp + '_untargeted'])), key=lambda k: hashlib.md5(k.encode()).hexdigest()); D['first'] = new[0]
A6 = json.load(open(f'{O}/tab/asm.json')) if __import__('os').path.exists(f'{O}/tab/asm.json') else {}
D['asm'] = {n: {t: {k: A6[n][t]['full'][k] for k in ('copies', 'chains', 'ref')} for t in ('rustle', 'st') if 'full' in A6[n][t]} for n in A6}
del D['bio']; json.dump(D, open(f'{O}/tab/yag.json', 'w'), separators=(',', ':'))
for n, d in D['lib'].items(): print(n.ljust(16), {k: (round(v, 3) if isinstance(v, float) else v) for k, v in d.items() if k not in ('hist',)})
print(D['match']); print(D['curve']); print({n: ([(i, v) for i, v in enumerate(d['n']) if v], d['off']) for n, d in D['daz'].items()}); print(D['daz_ref'], D['cdy'], D['first'], len(D['loci']), len(new))
