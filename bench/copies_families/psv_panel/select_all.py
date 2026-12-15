#!/usr/bin/env python3
"""row 2444 step 11: select_all.py TIES.tsv.gz OUTDIR [CAP]  ALL near-tied reads (rival 1-10, none exact) in sha256 order, at most CAP
-> names.txt, class.tsv (the order of row 2440's select.py, so its 12,000 are the first 12,000 here)"""
import collections, gzip, hashlib, sys
g = collections.defaultdict(dict)
for l in gzip.open(sys.argv[1], 'rt'):
    if l[0] == '#' or l.startswith('read\t'): continue
    f = l.split('\t'); d = g[f[0]]; d[f[1]] = min(d.get(f[1], 99), int(f[2]))
near = [q for q, d in g.items() if sum(x == 0 for x in d.values()) < 2 and any(0 < x <= 10 for x in d.values())]
pick = sorted(near, key=lambda q: hashlib.sha256(q.encode()).hexdigest())[:int(sys.argv[3]) if len(sys.argv) > 3 else None]
open(sys.argv[2] + '/names.txt', 'w').write(''.join(q + '\n' for q in pick))
open(sys.argv[2] + '/class.tsv', 'w').write(''.join(f'{q}\tnear\n' for q in pick))
print('near-tied reads', len(near), '-> picked', len(pick))
