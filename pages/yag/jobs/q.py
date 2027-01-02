"""q.py: Q1-Q5 of PLAN.txt from tab/*.reads.tsv.gz -> tab/q.json + text"""
import gzip, json, csv, random, collections, statistics as st
from lib import *
BINS = [('0', 0, 0), ('1-10', 1, 10), ('11-100', 11, 100), ('>100', 101, 10**9)]; FAM = 'TSPY RBMY DAZ CDY HSFY BPY2 VCY PRY XKRY'.split()
G = {s: {r['gene']: r for r in csv.DictReader(open(f'{O}/tab/{s}.genes.tsv'), delimiter='\t')} for s in 'HSA GGO PTR PPA PAB PPY'.split()}
bin_ = lambda d: next(b for b, lo, hi in BINS if lo <= int(d) <= hi)
def load(n):
    R = []
    for l in gzip.open(f'{O}/tab/{n}.reads.tsv.gz', 'rt'):
        q, g, fam, mq, nm, ln, ex = l.rstrip('\n').split('\t'); b = [tuple(map(int, x.split('-'))) for x in ex.split(',')]
        R.append(dict(q=q, rep=q.split('.')[0], g=g, fam=fam, u=int(mq) > 0, nm=int(nm), c=chain(b), s=b[0][0], e=b[-1][1], b=b))
    U = collections.defaultdict(list); T = collections.defaultdict(list)
    for r in R: (U[r['g']] if r['u'] else T[r['fam']]).append(r)
    for g, v in U.items():
        for r, m in zip(v, molecules([(r['c'], r['s'], r['e']) for r in v])): r['m'] = (g, m)
    for f, v in T.items():   # tied: the copy is arbitrary, so the place is left out: inner exon lengths, and the two end exons within 3
        X = []
        for r in v:
            x = [e - s for s, e in r['b']]; x = x[::-1] if G[n[:3]][r['g']]['strand'] == '-' else x; X.append((tuple(x[1:-1]) + (len(x),), x[0], x[-1]))
        for r, m in zip(v, molecules(X)): r['m'] = ('tied', f, m)
    return R
def seen(R, k=5):
    c = collections.defaultdict(set)
    for r in R:
        if r['u']: c[r['g']].add(r['m'])
    return {g for g, m in c.items() if len(m) >= k}
def chains(R, k=2):
    c = collections.defaultdict(set)
    for r in R:
        if r['u'] and r['c']: c[r['g'], r['c']].add(r['m'])
    return sum(len(m) >= k for m in c.values())
nmol = lambda R: len({r['m'] for r in R})
if __name__ == '__main__':
    random.seed(1229); L = {n: load(n) for n in BAM}; tot = {n: json.load(open(f'{O}/tab/{n}.total.json')) for n in BAM}; out = dict(lib={}, draw={}, match={}, twin={})
    print('library', 'reads', 'YAG reads', 'per million', 'molecules', 'reads/molecule', 'tied reads', 'tied molecules', 'seen', 'chains>=2', 'any unique', sep='\t')
    for n, R in L.items():
        t = tot[n]['reads']; m = nmol(R); tm = len({r['m'] for r in R if not r['u']})
        d = out['lib'][n] = dict(reads=t, yag=len(R), mol=m, tied=sum(not r['u'] for r in R) / len(R), tiedm=tm / m, seen=len(seen(R)), seen1=len(seen(R, 1)), chains=chains(R), genes=len(G[n[:3]]),
            fam={f: (sum(r['fam'] == f for r in R), len({r['m'] for r in R if r['fam'] == f}), len({g for g in seen(R) if G[n[:3]][g]['group'] == f}), sum(g['group'] == f for g in G[n[:3]].values())) for f in FAM})
        print(n, t, len(R), round(len(R) / t * 1e6), m, round(len(R) / m, 2), round(d['tied'], 3), round(d['tiedm'], 3), d['seen'], d['chains'], d['seen1'], sep='\t')
    print('\nby twin distance: copies / seen in the library')
    for n, R in L.items():
        s = seen(R); g = G[n[:3]]; out['twin'][n] = {b: (sum(bin_(x['twin_distance']) == b for x in g.values()), sum(bin_(g[x]['twin_distance']) == b for x in s)) for b, _, _ in BINS}; print(n, out['twin'][n])
    print('\nsame animal: seen in both / only untargeted / only targeted; targeted drawn down to the untargeted molecules')
    for sp, n in PAIR.items():
        u, t = L[sp + '_untargeted'], L[n]; a, b = seen(u), seen(t); M = nmol(u); D = []
        for _ in range(20):
            x = t[:]; random.shuffle(x); k, ms = 0, set()
            for r in x:
                ms.add(r['m']); k += 1
                if len(ms) >= M: break
            D.append((len(seen(x[:k])), k, chains(x[:k])))
        out['match'][n] = dict(unt=len(a), tar=len(b), both=len(a & b), only_unt=sorted(a - b), only_tar=sorted(b - a), mol=M, reached=len(ms), drawn=st.mean(d[0] for d in D), lo=min(d[0] for d in D), hi=max(d[0] for d in D), chains_unt=chains(u), chains_drawn=st.mean(d[2] for d in D), chains_tar=chains(t))
        print(n, {k: v if not isinstance(v, list) else len(v) for k, v in out['match'][n].items()}); print('   only untargeted', out['match'][n]['only_unt'])
    print('\ndraws: share of reads -> molecules, copies seen, chains, tied share')
    for n, R in L.items():
        out['draw'][n] = []
        for f in (1/64, 1/32, 1/16, 1/8, 1/4, 1/2, 1):
            D = [random.sample(R, round(len(R) * f)) for _ in range(20 if f < 1 else 1)]
            out['draw'][n].append([f, len(D[0])] + [round(st.mean(h(d) for d in D), 2) for h in (nmol, lambda d: len(seen(d)), chains, lambda d: sum(not r['u'] for r in d) / len(d))])
        print(n, *out['draw'][n], sep='\n   ')
    json.dump(out, open(f'{O}/tab/q.json', 'w'))
