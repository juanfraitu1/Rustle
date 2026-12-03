#!/usr/bin/env python3
"""Row 2087 follow-up: which junctions make a copy splice like its lineage. Lists them with coordinates.

    lineage_junctions.py SPECIES.tsv COPY_AGE_OUT GRAPHS_OUT FAMILY[,FAMILY...]  > table.tsv
    lineage_junctions.py --selftest

A lineage (ortholog group) = a connected set of copies linked by reciprocal nearest copies between two species
(distances of copy_age.py). A junction of the family graph is listed for a group when, in >= 2 species, a copy of the
group uses it while a spliced copy of the same species outside the group has the site and does not use it.
`strict` counts the species where such an outside copy uses another junction from the same donor node or into the
same acceptor node (it splices there, differently: not a matter of depth).
Coordinates: the intron on one using copy per species (first occurrence of the two nodes on the copy's path).
shortcut: reciprocal nearest copies, no reconciliation; junction use is binary (see family_splicing.py)."""
import sys, os, pickle, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import copy_age
sp = lambda n: n.split('.')[0]

def groups(names, D):                                           # -> {copy: group id}, reciprocal nearest copies across species
    near = {}
    for c in names:
        for o in names:
            if sp(o) != sp(c) and (c, o) in D and ((c, sp(o)) not in near or D[c, o][0] / D[c, o][1] < D[c, near[c, sp(o)]][0] / D[c, near[c, sp(o)]][1]): near[c, sp(o)] = o
    root = {c: c for c in names}
    def find(c):
        while root[c] != c: c = root[c]
        return c
    for (c, x), o in near.items():
        if near.get((o, sp(c))) == c: root[find(c)] = find(o)
    return {c: find(c) for c in names}

def listed(S, G):                                               # -> [(junction, group, {species: (users, outside non-users, strict?)})]
    spliced = [c for c in S if 'used' in S[c].values()]; out = []
    for j in next(iter(S.values())):
        for g in sorted({G[c] for c in spliced if S[c][j] == 'used'}):
            per = {}
            for x in sorted({sp(c) for c in spliced}):
                users = [c for c in spliced if sp(c) == x and G[c] == g and S[c][j] == 'used']
                rivals = [c for c in spliced if sp(c) == x and G[c] != g and S[c][j] == 'site']
                strict = any(S[c][k] == 'used' and k != j and (k[0] == j[0] or k[1] == j[1]) for c in rivals for k in S[c])
                if users and rivals: per[x] = (users, rivals, strict)
            if len(per) >= 2: out.append((j, g, per))
    return out

def intron(steps, length, j):                                   # offsets on the copy's path of the bases around the junction
    off, pos = 0, {}
    for s in steps:
        if s == j[0] and 'd' not in pos: pos['d'] = off + length[s[:-1]]
        if s == j[1] and 'd' in pos and 'a' not in pos: pos['a'] = off
        off += length[s[:-1]]
    return (pos['d'], pos['a']) if len(pos) == 2 else None

def selftest():
    u, s = 'used', 'site'; j1, j2, j3 = ('1+', '5+'), ('5+', '7+'), ('5+', '9+')
    S = {'X.a1': {j1: u, j2: u, j3: s}, 'Y.a1': {j1: u, j2: u, j3: s}, 'X.a2': {j1: u, j2: s, j3: u}, 'Y.a2': {j1: u, j2: s, j3: u}}
    near, far = (2, 1000), (60, 1000); D = {}
    for p, q, v in [('X.a1', 'Y.a1', near), ('X.a2', 'Y.a2', near), ('X.a1', 'X.a2', far), ('Y.a1', 'Y.a2', far), ('X.a1', 'Y.a2', far), ('X.a2', 'Y.a1', far)]: D[p, q] = D[q, p] = v
    G = groups(list(S), D); assert G['X.a1'] == G['Y.a1'] != G['X.a2'] == G['Y.a2'], G
    L = listed(S, G); assert [(j, sorted(per), all(v[2] for v in per.values())) for j, g, per in L] == [(j2, ['X', 'Y'], True), (j3, ['X', 'Y'], True)], L
    assert intron(['1+', '5+', '6+', '7+'], {'1': 10, '5': 20, '6': 100, '7': 5}, j2) == (30, 130)
    print('selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    table, cao, gout, fams = sys.argv[1:5]; PAD = 2000
    A = pickle.load(open(os.path.join(cao, 'genes.pkl'), 'rb'))
    size = {l.split('\t')[0]: {m.split('\t')[0]: int(m.split('\t')[1]) for m in open(l.rstrip('\n').split('\t')[1] + '.fai')} for l in open(table) if l.strip()}
    print('family\tjunction\tgroup\tgroup_copies\tspecies\tstrict_species\tper_species(users/outside_non_users)\tintrons')
    for fam in fams.split(','):
        d = os.path.join(gout, fam); rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(d, 'junctions.tsv'))]; head = rows[0][3:]
        S = {c: {(r[0], r[1]): r[3 + i] for r in rows[1:]} for i, c in enumerate(head)}
        D = {(a.replace('|', '.'), b.replace('|', '.')): v for (a, b), v in copy_age.distances(os.path.join(cao, fam, 'pairs.paf')).items()}
        G = groups(head, D); length, P = {}, {}
        for l in open(os.path.join(d, 'spliced.gfa')):
            c = l.rstrip('\n').split('\t')
            if c[0] == 'S': length[c[1]] = len(c[2])
            elif c[0] == 'P' and c[1] in S: P[c[1]] = c[2].split(',')
        n = collections.Counter(G.values()); L = listed(S, G)
        for j, g, per in sorted(L, key=lambda r: (-len(r[2]), -sum(v[2] for v in r[2].values()))):
            where = []
            for x, (users, _, _) in per.items():
                c = users[0]; tag, gene = c.split('.', 1); v = A[tag][gene]; io = intron(P[c], length, j)
                if not io: where.append(f'{c}:?'); continue
                a = max(0, min(s for ex in v['tx'].values() for s, _ in ex) - PAD); b = min(size[tag][v['contig']], max(e for ex in v['tx'].values() for _, e in ex) + PAD)
                lo, hi = (a + io[0], a + io[1]) if v['strand'] != '-' else (b - io[1], b - io[0])
                where.append(f"{tag}:{v['symbol']}:{v['contig']}:{lo + 1}-{hi}:{v['strand']}")
            print(fam, f'{j[0]}>{j[1]}', g, n[g], len(per), sum(v[2] for v in per.values()), ' '.join(f'{x}={len(v[0])}/{len(v[1])}' for x, v in per.items()), ' '.join(where), sep='\t')
        print(f'# {fam}: {len(head)} copies, {len(n)} groups ({sum(1 for v in n.values() if v > 1)} with > 1 copy), junctions listed {len({r[0] for r in L})} of {len(rows) - 1}, in >= 3 species {len({r[0] for r in L if len(r[2]) >= 3})}, strict in >= 2 species {len({r[0] for r in L if sum(v[2] for v in r[2].values()) >= 2})}', file=sys.stderr)
