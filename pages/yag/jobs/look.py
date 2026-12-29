from q import *
import numpy as np
L = {n: load(n) for n in BAM}
def rank(v): o = np.argsort(np.argsort(v)); return o
def rho(a, b): return round(float(np.corrcoef(rank(a), rank(b))[0, 1]), 2) if len(a) > 2 else None
print('family share of molecules (%), reads per molecule')
for n in BAM:
    R = L[n]; T = nmol(R); print(n.ljust(16), *[f'{f}:{100*len({r["m"] for r in R if r["fam"]==f})/T:.1f}({sum(r["fam"]==f for r in R)/max(1,len({r["m"] for r in R if r["fam"]==f})):.1f}) tied{100*np.mean([not r["u"] for r in R if r["fam"]==f] or [0]):.0f}' for f in FAM])
def cnt(R): 
    c = collections.defaultdict(set); [c[r['g']].add(r['m']) for r in R if r['u']]; return {g: len(m) for g, m in c.items()}
print('\nper copy counts of unique molecules, agreement: replicate 1 v 2, targeted v untargeted; other individual')
for n in TARGETED:
    reps = sorted({r['rep'] for r in L[n]}); a, b = (cnt([r for r in L[n] if r['rep'] == p]) for p in reps); g = sorted(set(a) | set(b)); u = cnt(L[n[:3] + '_untargeted']); t = cnt(L[n]); h = sorted(set(t) | set(u))
    print(n, 'replicates rho', rho([a.get(x, 0) for x in g], [b.get(x, 0) for x in g]), 'reads per replicate', [sum(r['rep'] == p for r in L[n]) for p in reps], '| untargeted rho', rho([t.get(x, 0) for x in h], [u.get(x, 0) for x in h]), len(h))
print('\ncopies by unique molecules, targeted | untargeted')
for sp in 'HSA GGO PTR PPA PAB PPY'.split():
    libs = [n for n in BAM if n[:3] == sp]; C = {n: cnt(L[n]) for n in libs}; print('\n##', sp, libs)
    for f in FAM:
        g = [x for x in G[sp] if G[sp][x]['group'] == f]; g.sort(key=lambda x: -sum(C[n].get(x, 0) for n in libs))
        print(f, len(g), 'copies;', '; '.join(f'{x}[{G[sp][x]["biotype"][:4] if G[sp][x]["biotype"] else ""},d{G[sp][x]["twin_distance"]}] ' + '/'.join(str(C[n].get(x, 0)) for n in libs) for x in g if any(C[n].get(x, 0) for n in libs)))
