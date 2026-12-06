#!/usr/bin/env python3
"""Row 2193: the copies of a family in six apes grouped with at most one copy per species, by correlation clustering.

    copy_groups.py COPY_AGE_OUT_DIR OUT_DIR      (the OUT_DIR of copy_age.py: FAMILY/{copies.tsv,pairs.paf}, genes.pkl, ctl_* controls)
    copy_groups.py --selftest

Sign of a pair: different species +1 when the distance (copy_age.distances) is <= K x the median control distance of the
two species, else -1; one species -1. CC = fewest disagreements (pivot, RUNS random orders, then single-copy moves).
Baseline RBH = reciprocal nearest copies of two species, connected components. Truth = same place: two copies share
>= SHARE of their FLANK nearest named genes per side. Writes OUT_DIR/groups.tsv, pairs.tsv, summary.tsv."""
import sys, os, pickle, random, functools, statistics, bisect, collections, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import copy_age
K, RUNS, FLANK, SHARE, JUDGE, SEED = 2.0, 200, 10, 3, 5, 2193

def cost(groups, names, sign):
    g = {n: i for i, c in enumerate(groups) for n in c}
    return sum(1 for a, b in itertools.combinations(names, 2) if (sign(a, b) > 0) != (g[a] == g[b]))

def cc(names, sign, rng):
    best = None
    for _ in range(RUNS):
        left = names[:]; rng.shuffle(left); G = []
        while left:
            p = left.pop(0); c = [p] + [x for x in left if sign(p, x) > 0]
            # shortcut: a pivot's group may hold two copies of one species (both near the pivot); the moves below split them
            left = [x for x in left if x not in c]; G.append(c)
        moved = True
        while moved:
            moved = False
            for n in names:
                cur = next(c for c in G if n in c); gain = lambda c: sum(sign(n, y) for y in c if y != n)
                tgt = max(G + [[]], key=gain)
                if gain(tgt) > gain(cur):
                    cur.remove(n); tgt.append(n); moved = True
                    if tgt not in G: G.append(tgt)
                    G = [c for c in G if c]
        k = cost(G, names, sign)
        if best is None or k < best[0]: best = (k, [sorted(c) for c in G])
    return sorted(best[1])

def rbh(names, dist):
    sp = lambda n: n.split('|')[0]; near = {}
    for a in names:
        for b in names:
            if sp(a) != sp(b) and dist(a, b) is not None and (near.get((a, sp(b)), (9, ''))[0] > dist(a, b)): near[(a, sp(b))] = (dist(a, b), b)
    par = {n: n for n in names}
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for (a, s), (_, b) in near.items():
        if near.get((b, sp(a)), (0, ''))[1] == a: par[find(a)] = find(b)
    G = collections.defaultdict(list)
    for n in names: G[find(n)].append(n)
    return sorted(sorted(c) for c in G.values())

def flanks(genes, members):
    """{(tag, gene id): set of the FLANK nearest named non-member genes on each side}"""
    out = {}
    for tag, g in genes.items():
        by = collections.defaultdict(list)
        for i, x in g.items():
            if x['tx'] and not x['symbol'].startswith('LOC') and (tag, i) not in members: by[x['contig']].append((min(s for t in x['tx'].values() for s, _ in t), x['symbol']))
        for c in by.values(): c.sort()
        for (t, i) in members:
            if t != tag or i not in g or not g[i]['tx']: continue
            c = by.get(g[i]['contig'], []); k = bisect.bisect_left(c, (min(s for tx in g[i]['tx'].values() for s, _ in tx), ''))
            out[(t, i)] = {s for _, s in c[max(0, k - FLANK):k + FLANK]}
    return out

def score(groups, names, place):
    sp = lambda n: n.split('|')[0]; g = {n: i for i, c in enumerate(groups) for n in c}
    ok = {n for n in names if len(place.get(n, ())) >= JUDGE}; same = lambda a, b: len(place[a] & place[b]) >= SHARE
    pairs = [(a, b) for c in groups for a, b in itertools.combinations(c, 2) if sp(a) != sp(b) and a in ok and b in ok]
    cells = hit = 0
    for a in ok:
        for s in {sp(n) for n in names} - {sp(a)}:
            there = [b for b in ok if sp(b) == s and same(a, b)]
            if there: cells += 1; hit += any(g[b] == g[a] for b in there)
    twice = sum(1 for c in groups if len({sp(n) for n in c}) < len(c))
    return len(pairs), sum(same(a, b) for a, b in pairs), cells, hit, twice

def main(src, out):
    os.makedirs(out, exist_ok=True); genes = pickle.load(open(os.path.join(src, 'genes.pkl'), 'rb')); rng = random.Random(SEED)
    fams = sorted(d for d in os.listdir(src) if os.path.exists(os.path.join(src, d, 'pairs.paf'))); D = {}; N = {}
    for f in fams:
        D[f] = {k: v[0] / v[1] for k, v in copy_age.distances(os.path.join(src, f, 'pairs.paf')).items() if v[1]}
        N[f] = sorted(l.split('\t')[1] + '|' + l.split('\t')[2] for l in list(open(os.path.join(src, f, 'copies.tsv')))[1:])
    dist = lambda f: (lambda a, b: D[f].get((a, b), D[f].get((b, a))))
    ctl = collections.defaultdict(list)
    for f in fams:
        if f.startswith('ctl_'):
            for a, b in itertools.combinations(N[f], 2):
                if dist(f)(a, b) is not None: ctl[frozenset((a.split('|')[0], b.split('|')[0]))].append(dist(f)(a, b))
    e = {k: statistics.median(v) for k, v in ctl.items()}
    place = {t + '|' + i: s for (t, i), s in flanks(genes, {tuple(n.split('|', 1)) for f in fams for n in N[f]}).items()}
    tot = collections.defaultdict(collections.Counter)
    with open(os.path.join(out, 'groups.tsv'), 'w') as wg, open(os.path.join(out, 'summary.tsv'), 'w') as ws:
        wg.write('family\tmethod\tgroup\tcopies\n'); ws.write('family\tcopies\tjudgeable\tmethod\tgroups\tpairs\tpairs_same_place\tcells\tcells_reached\tgroups_two_of_a_species\n')
        for f in fams:
            d = dist(f)
            @functools.lru_cache(maxsize=None)
            def sign(a, b, d=d):
                sa, sb = a.split('|')[0], b.split('|')[0]
                if sa == sb: return -1
                x = d(a, b); return 1 if x is not None and x <= K * e[frozenset((sa, sb))] else -1
            for m, G in (('cc', cc(N[f], sign, rng)), ('rbh', rbh(N[f], d))):
                for i, c in enumerate(G): wg.write(f'{f}\t{m}\t{i}\t{",".join(c)}\n')
                r = score(G, N[f], place); ws.write(f'{f}\t{len(N[f])}\t{sum(len(place.get(n, ())) >= JUDGE for n in N[f])}\t{m}\t{len(G)}\t' + '\t'.join(map(str, r)) + '\n')
                tot[('ctl' if f.startswith('ctl_') else 'fam', m)].update(dict(zip('psCHt', r)))
        for (k, m), c in sorted(tot.items()):
            line = f'{k} {m}: precision {c["s"]} of {c["p"]} ({c["s"] / max(1, c["p"]):.3f}), reach {c["H"]} of {c["C"]} ({c["H"] / max(1, c["C"]):.3f}), groups with two copies of a species {c["t"]}'
            print(line); ws.write('# ' + line + '\n')
    print('expected control distance per species pair:', {'-'.join(sorted(k)): round(v, 4) for k, v in sorted(e.items(), key=lambda x: x[1])})

def selftest():
    names = ['A|1', 'A|2', 'B|1', 'B|2', 'C|1']; d = {('A|1', 'B|1'): .01, ('A|2', 'B|2'): .01, ('A|1', 'B|2'): .2, ('A|2', 'B|1'): .2, ('A|1', 'C|1'): .01, ('B|1', 'C|1'): .01, ('A|2', 'C|1'): .2, ('B|2', 'C|1'): .2}
    dist = lambda a, b: d.get((a, b), d.get((b, a)))
    sign = lambda a, b: -1 if a[0] == b[0] else (1 if (dist(a, b) or 9) <= .02 else -1)
    assert cc(names, sign, random.Random(1)) == [['A|1', 'B|1', 'C|1'], ['A|2', 'B|2']] == rbh(names, dist)
    assert cost([['A|1', 'B|1', 'C|1'], ['A|2', 'B|2']], names, sign) == 0 and cost([names], names, sign) > 0
    place = {n: {f'g{n[2]}{k}' for k in range(6)} for n in names}
    assert score([['A|1', 'B|1', 'C|1'], ['A|2', 'B|2']], names, place) == (4, 4, 8, 8, 0)
    assert score([['A|1', 'B|2'], ['A|2'], ['B|1'], ['C|1']], names, place)[:2] == (1, 0)
    print('copy_groups selftest ok')

if __name__ == '__main__':
    selftest() if sys.argv[1:] == ['--selftest'] else main(sys.argv[1], sys.argv[2])
