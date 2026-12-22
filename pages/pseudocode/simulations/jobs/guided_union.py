#!/usr/bin/env python3
"""union.py REF PREFIX GTF...: number of hidden chains (guide_proto.py score definition, GUIDE_HIDE=tx) found by at least one of the GTFs."""
import sys, re, gzip, hashlib
op = lambda p: gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
def load(path):
    T = {}
    for l in op(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        t = re.search(r'transcript_id "([^"]*)"', f[8]).group(1)
        T.setdefault(t, (f[0], f[6], []))[2].append((int(f[3]), int(f[4])))
    for v in T.values(): v[2].sort()
    return T
chain = lambda e: tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1))
hidden = lambda g: int(hashlib.md5(g.encode()).hexdigest()[-1], 16) < 5
cs = lambda T: {(c, s, chain(e)) for c, s, e in T.values() if len(e) > 1}
ref = load(sys.argv[1])
hid = {(c, s, chain(e)) for t, (c, s, e) in ref.items() if len(e) > 1 and hidden(t)} - cs(load(sys.argv[2] + '.guide.gtf'))
u = set()
for p in sys.argv[3:]:
    f = cs(load(p)) & hid; u |= f; print(len(f), p, file=sys.stderr)
print(len(hid), len(u))
