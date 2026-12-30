#!/usr/bin/env python3
"""2_summary.py SNAP SITES_DIR PEOPLE_DIR TOOLS_DIR C.txt OUT.json : the three charts under the browser and the numbers in the fold-out text.
people = every call testable in two or more other people: PSI difference in the first person (points of the deepest site) v mean difference in the others
sites  = the pooled verdicts per genome (A.txt); tools = the junctions one paralog uses and the other does not (T.txt), four assemblers"""
import csv, json, re, sys
SNAP, A, B, T, C_, OUT = sys.argv[1:]; sys.path[:0] = [f'{SNAP}/bench/crosscopy', f'{SNAP}/tools', f'{SNAP}/bench/famwise_eval']
import calls as K
P = []
for s, run in (('A119b', 'A119b'), ('HG002', 'HG002_kinnex.t2t')):
    f = f'{A}/run/{run}/x.fam.psi.tsv'; cp = K.copies(f); C = {tuple(map(str, c[:4])): c for c in K.load_calls(f)}
    for r in csv.DictReader(open(f'{B}/{s}.calls.tsv'), delimiter='\t'):
        if r['cls'] == 'SMALL': continue
        k = (r['family'], r['anchor'], r['col_anchor'], r['col_other']); c = C[k]; u, v = (cp[k][m].point for m in (c.u, c.s))
        P.append([s, r['cls'], round(u - v, 3), float(r['effect']), int(float(r['fdr']) <= .05)])
n = {(s, k): sum(p[0] == s and p[1] == k for p in P) for s in ('A119b', 'HG002') for k in ('LARGE', 'SAME')}
one = lambda p, t: [int(v) for v in re.search(p, t, re.S).groups()]; txt = {s: open(f'{B}/{s}.score.txt').read() for s in ('A119b', 'HG002')}   # the drawn calls must be the scored ones
for s in txt:
    for k in ('LARGE', 'SAME'): assert n[s, k] == one(rf'\n{k}: testable (\d+) of (\d+)', txt[s])[0], (s, k, n)
    assert [sum(p[0] == s and p[1] == 'LARGE' and p[4] and p[3] > 0 for p in P), n[s, 'LARGE']] == one(r'R1 [^:]*: (\d+) of (\d+)', txt[s])
t = open(f'{A}/A.txt').read(); G = [[g, *map(int, v)] for g, *v in re.findall(r'^    (\w+)\t(\d+)\t(\d+)\t(\d+)\t(\d+)\t(\d+)\t(\d+)$', t, re.M)]
a, o = one(r'A1 .*?AGREES (\d+) / (\d+)', t); assert len(G) == 5 and [sum(g[i] for g in G) for i in (1, 2, 3)] == [one(r'LARGE (\d+), SAME', t)[0], a, o - a]
T_ = {m[0]: [int(m[1]), int(m[2]), int(m[3])] for m in re.findall(r'^(\w+)\t10\t(\d+)\t(\d+) = [\d.]+\t(\d+) = ', open(f'{T}/T.txt').read(), re.M)}
json.dump(dict(people=P, sites=G, same=one(r'A2 .*?SAME (\d+) / (\d+)', t), large=one(r'A2 .*?LARGE (\d+) / (\d+)', t), called=one(r'\nLARGE: testable (\d+) of (\d+)', txt['A119b']), own=one(r'C2 +\w+ (\d+) / (\d+)', open(C_).read()), tools=[[n, *T_[k]] for n, k in (('FLAIR', 'flair'), ('IsoQuant', 'isoquant'), ('Rustle', 'rustle_final'), ('StringTie', 'stringtie'))]), open(OUT, 'w'), separators=(',', ':'))
print(n, G, T_)
