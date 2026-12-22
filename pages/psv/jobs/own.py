#!/usr/bin/env python3
"""own.py TPL.pkl OUT.tsv HAP=SAM ... : error-free H molecules on HG002's own haplotypes. Does the molecule also sit, base for base over its whole length,
at a place that is not its own gene's counterpart? Columns: read, perfect at own gene, perfect elsewhere, elsewhere only on a haplotype where the own gene has no counterpart."""
import sys, json, pickle, collections, pysam
from sweep import F, blocks, ov
T = pickle.load(open(sys.argv[1], 'rb')); own = collections.defaultdict(dict)
for l in list(open(F + '/counterparts.tsv'))[1:]:
    g, h, c, st, iso = l.rstrip('\n').split('\t'); ex = sorted(tuple(e) for v in json.loads(iso).values() for e in v); own[g][h] = (c, ex[0][0], max(b for _, b in ex))
D = collections.defaultdict(lambda: [0, 0, 0])
for a in sys.argv[3:]:
    h, p = a.split('=', 1)
    for r in pysam.AlignmentFile(p, check_sq=False):
        if r.is_supplementary: continue
        g = T[int(r.query_name.split('.')[0])][1]; d = D[r.query_name]
        if r.is_unmapped or r.get_tag('NM') or any(op in (4, 5) for op, _ in r.cigartuples): continue
        o = own[g].get(h)
        if o is None: d[2] = 1
        elif r.reference_name == o[0] and r.reference_start < o[2] and o[1] < r.reference_end: d[0] = 1
        else: d[1] = 1
with open(sys.argv[2], 'w') as w:
    w.write('read\town\telsewhere\tunclear\n'); w.writelines(f'{q}\t{a}\t{b}\t{c}\n' for q, (a, b, c) in D.items())
