"""locus.py SET (after score.py planted SET): scores with the locus as unit of the truth. Locus = annotated or simulated genes linked by a shared splice site on one strand.
A called locus: found = holds a planted switch; 'names' = several gene names, no planted switch, and the simulated reads really change the proportion of one of its isoforms by >= 0.1 (neither found nor false);
false = the rest. joined = false and the tool's own gene holds tested transcripts of two or more loci."""
import sys, os, collections, json; import st, score; from score import *
def truth(D, d):
    L = ['A1', 'A2', 'A3', 'B1', 'B2', 'B3']; T = rows(f'{D}/deal.{d}.tsv'); P = {}
    def r(x):
        while P.setdefault(x, x) != x: P[x] = P[P[x]]; x = P[x]
        return x
    first = {}
    for t in T:
        t['n'] = [int(t[l]) for l in L]; t['reads'] = sum(t['n']); k = t['key']; r(t['gene'])
        if k == 'mono' or not t['reads']: continue
        i = next(i for i, c in enumerate(k) if c in '+-' and k[i + 1:i + 2].isdigit())
        for y in k[i + 1:].split(','):
            a, b = y.split('-')
            for s in ((k[:i + 1], 'e', a), (k[:i + 1], 's', b)):
                if s in first: P[r(t['gene'])] = r(first[s])
                else: first[s] = t['gene']
    loc = {t['gene']: r(t['gene']) for t in T}; ids = collections.defaultdict(set); by = collections.defaultdict(list)
    for t in T:
        if t['reads']: ids[loc[t['gene']]].add(t['gene']); by[loc[t['gene']]].append(t['n'])
    sw = {loc[g['gene']] for g in rows(f'{D}/genes.{d}.tsv') if g['switch'] == '1'}; moved = set()
    for l, v in by.items():
        tot = [sum(x) for x in zip(*v)]
        if len(ids[l]) > 1 and l not in sw and min(tot) and any(abs(sum(x[i] / tot[i] for i in (3, 4, 5)) - sum(x[i] / tot[i] for i in (0, 1, 2))) / 3 >= .1 for x in v): moved.add(l)
    return Truth(T), loc, sw, moved
def one(D, U, d, labels, tests):
    tr, loc, sw, moved = truth(D, d); out = {}
    for a in labels:
        g = f'{D}/{a}.gtf'; M = one.M.setdefault(g, None) or st.models(g if os.path.exists(g) else D + '/rustle.gtf'); one.M[g] = M; w = lambda t: loc.get(tr.gene(M[t])[0]); hold = collections.defaultdict(set)
        for x in rows(f'{U}/u.{d}/{a}.table.tsv'): hold[x['gene_id']].add(w(x['transcript_id']))
        for q in tests:
            c = called(f'{U}/u.{d}/{a}', q)
            if c is None: continue
            G = collections.defaultdict(set); [G[w(x) or 'none:' + g].add(g) for x, g in c]; F = [l for l in G if l not in sw and l not in moved]
            out[a, q] = dict(found=len(G.keys() & sw), false=len(F), names=len(G.keys() & moved), joined=sum(any(len(hold[g] - {None}) > 1 for g in G[l]) for l in F), switched=len(sw))
    return out
one.M = {}
def rescore(s):       # tables/planted.SET.json of score.py planted -> the same table with loci as the unit
    D = f'{N}/sets/{s}'; J = json.load(open(f'{N}/tables/planted.{s}.json'))
    for d in ('d0', 'd10', 'd30'):
        for (a, q), v in one(D, D, d, TOOLS, list(TESTS)).items(): assert v.pop('switched') == J[d]['switched']; v['calls'] = J[d]['tools'][a]['tests'][q]['calls']; J[d]['tools'][a]['tests'][q] = v
    dump('planted.' + s, J)
if __name__ == '__main__': rescore(sys.argv[1])
