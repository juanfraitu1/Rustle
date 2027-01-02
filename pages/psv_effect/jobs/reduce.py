#!/usr/bin/env python3
"""reduce.py RUN_FOLDER_OF_ROW_2611 OUT.json: per-read tables (cpsv.py reads) -> the numbers of the tab "Reads by number of PSVs".
Unit: reads whose primary and best-scoring rival lie on two different genes of the panel table. Intervals: 95 %, genes of origin resampled 1,000 times."""
import collections, csv, json, random, sys
R, OUT = sys.argv[1:]; K = 'q set truth A B id lead leadAS nref nhold mref mhold okP okR verdict okm'.split()
BINS = [(0, 0), (1, 1), (2, 2), (3, 3), (4, 5), (6, 10), (11, 20), (21, 10**9)]
SETS = {'own': ('SIM', 'B'), 'hg002': ('SIM', 'H'), 'other': ('FRESH', None), 'real': ('REAL', None)}
def load(f, s):
    for l in open(f'{R}/{f}.tsv'):
        r = dict(zip(K, l.rstrip('\n').split('\t')))
        if (s is None or r['set'] == s) and (r['id'] == 'lt0.98' or r['id'][0] in '01'):
            for k in ('lead', 'nref', 'nhold', 'mref', 'mhold', 'okP', 'okR', 'okm'): r[k] = int(r[k])
            r['idy'] = 0 if r['id'] == 'lt0.98' else float(r['id']); yield r
def share(v, seed=2611):
    if not v: return None
    g = collections.defaultdict(lambda: [0, 0])
    for r in v: g[r['truth']][0] += r['okP']; g[r['truth']][1] += 1
    G = list(g.values()); rnd = random.Random(seed); b = []
    for _ in range(1000):
        s = rnd.choices(G, k=len(G)); b.append(sum(x for x, _ in s) / sum(n for _, n in s))
    b.sort(); return {'n': len(v), 'genes': len(G), 'ok': sum(r['okP'] for r in v), 'lo': round(b[25], 4), 'hi': round(b[974], 4)}
D = {'bins': {}, 'rule': {}, 'move': {}, 'tied': {}}
for k, a in SETS.items():
    V = list(load(*a))
    for c, lo in (('all', 0), ('copies', .995)):
        v = [r for r in V if r['idy'] >= lo]
        D['bins'][f'{k}|{c}'] = [dict(share(z) or {'n': 0}, tied=sum(r['lead'] == 0 for r in z)) for z in ([r for r in v if x <= r['nref'] <= y] for x, y in BINS)]
        lead = [r for r in v if r['lead'] >= 10]
        D['rule'][f'{k}|{c}'] = {'n': len(v), 'all': share(v), 'lead': share(lead), 'fixed': share([r for r in lead if r['mhold'] >= 1]), 'rest': share([r for r in lead if r['mhold'] < 1])}
        nt = [r for r in v if r['lead'] != 0]   # not tied; the same reads for both rules
        ref = [r for r in nt if r['mref'] < 0]; pan = [r for r in nt if r['verdict'] == 'moved']
        D['move'][f'{k}|{c}'] = {'n': len(nt), 'wrong': sum(not r['okP'] for r in nt), 'ref': [sum(not r['okP'] and r['okR'] for r in ref), sum(r['okP'] and not r['okR'] for r in ref)],
                                 'panel': [sum(not r['okP'] and r['okm'] for r in pan), sum(r['okP'] and not r['okm'] for r in pan)]}
        t = [r for r in v if r['lead'] == 0]; x = [r for r in t if r['nref']]   # tied for the best score
        def moved(z, to):   # [to the true copy, away from it, genes of origin of the first]
            f = [r for r in z if not r['okP'] and r[to]]; return [len(f), sum(r['okP'] and not r[to] for r in z), len({r['truth'] for r in f})]
        D['tied'][f'{k}|{c}'] = {'n': len(t), 'none': len(t) - len(x), 'even': sum(r['mref'] == 0 for r in x), 'one': sum(r['mref'] != 0 for r in x), 'ok': sum(r['okP'] for r in t),
                                 'untied': [sum(r['okP'] for r in nt), len(nt)], 'ref': moved([r for r in t if r['mref'] < 0], 'okR'), 'panel': moved([r for r in t if r['verdict'] == 'moved'], 'okm')}
best = {}; hold = [0, 0]
for r in csv.DictReader(open(f'{R}/pairs.tsv'), delimiter='\t'):
    i, p = float(r['identity']), int(r['psv'])
    if i < .995: continue
    if r['thin'] == '0': hold[0] += int(r['psv_hold']); hold[1] += p
    for g in (r['a'], r['b']):
        if g not in best or (i, -p) > best[g]: best[g] = (i, -p)
c = collections.Counter(min(-p, 3) for _, p in best.values()); D['partner'] = [c[i] for i in range(4)]; D['hold'] = hold
json.dump(D, open(OUT, 'w'), indent=1)
