#!/usr/bin/env python3
"""build.py OUT.html: the tab "People and species" from template.html and ../tables/graph.json. Stops when a typed sentence no longer fits the table."""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); D = json.load(open(f'{H}/../tables/graph.json')); s = open(f'{H}/template.html').read()
G = D['gene']; APE = ['PTR', 'PPA', 'GGO', 'PPY', 'PAB']; alt = lambda k: {n for n, w in G['walk'].items() if w[k]}; people = {n for n in G['walk'] if n not in APE and n != 'CHM13'}
assert alt(5) == set(APE) | {'HG03050_h1', 'HG03579_h1'} and len(people) == 12, 'two of twelve haplotypes carry the G'
assert [alt(k) for k in (1, 3, 7, 9, 11)] == [{'PPY', 'PAB'}] * 3 + [{'GGO', 'PPY', 'PAB'}, set(APE)], 'what the other branches separate'
assert all(G['reads'][n][0] == 0 for n in ('HSA', 'HG002', 'HG00673', 'HG00741', 'HG02027')) and all(.45 < G['reads'][n][0] / G['reads'][n][1] < .55 for n in ('HG03050', 'HG03579')) and round(G['panel'], 2) == .37
S = D['copies']['side']; d = [sum(x[i] for x in S.values()) for i in range(3)]; assert .32 < d[1] / sum(d) < .36, 'a third inside the human range'
t = D['junctions']['tree']; assert t[0] > 4 * t[2] and t[0] > .7, t
assert D['run']['families'] - D['run']['on_graph'] == 1, 'one family is above 200 copies'
assert s.count('/*DATA*/') == 1; open(sys.argv[1], 'w').write(s.replace('/*DATA*/', json.dumps(D, separators=(',', ':')).replace('</', '<\\/')))
print('people and species', d, t, D['run'], D['fold'])
