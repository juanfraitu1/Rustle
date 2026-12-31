#!/usr/bin/env python3
"""build.py OUT.html: template.html with /*DATA*/ replaced by tables/primary.json. Recomputes every hash and every primary of the drawn reads; stops at the first difference."""
import json, os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, f'{H}/../jobs'); sys.dont_write_bytecode = True
from mm_hash import read_number, tie_number
s = open(f'{H}/template.html').read(); assert s.count('/*DATA*/') == 1
t = open(f'{H}/../tables/primary.json').read().strip(); D = json.loads(t)
def win(o, name, seed=11):
    k = read_number(name, o[1], seed); v = [(h[1], tie_number(int(h[3]), int(h[4]), h[5], k)) for h in o[7]]; return v, '0' if v[0] > v[1] else '1'
for o in D['pairs']:
    v, w = win(o, o[0]); assert [x[1] for x in v] == [h[2] for h in o[7]] and w == o[2], o[0]
    assert all(win(o, f'read{o[5]:04d}_{j:02d}')[1] == c for j, c in enumerate(o[3])) and all(win(o, o[0], j + 1)[1] == c for j, c in enumerate(o[4])), o[0]
assert all(a == b for a, b in D['counts'].values()) and D['moved'] == dict(name_tied=D['tied'], noname_tied=0, name_single=0)   # "every", "none" on the page
assert all((o[7][0][1] > o[7][1][1]) == (o[2] == '0') for o in D['pairs'] if o[7][0][1] != o[7][1][1])   # the higher score wins, right plot
g = [o for o in D['pairs'] if o[6]]; assert (len(g), sum(o[2] == '0' for o in g), D['same']) == (8, 5, 1337) and all(h[6] == 0 and h[7] == 6 for o in g for h in o[7])   # typed in the template
S = json.load(open(f'{H}/../tables/share.json')); assert s.count('/*SHARE*/') == 1 and all(r[1] < min(r[2], r[3]) for v in S.values() for r in v)   # "a larger error", section #share
s = s.replace('/*SHARE*/', json.dumps(S))
R = json.load(open(f'{H}/../tables/repeat.json')); assert s.count('/*REPEAT*/') == 1 and all(round(x[1], 2) >= .99 for v in R.values() for x in v['all'])   # "99 %", section #repeat
s = s.replace('/*REPEAT*/', json.dumps(R))
open(sys.argv[1], 'w').write(s.replace('/*DATA*/', t.replace('</', '<\\/')))
