#!/usr/bin/env python3
"""table.py WORKSPACE > tables/same_reads.json: row 2475, the same reads on a genome without and with the copy (simulated by distance; 16 real places of an orangutan)."""
import json, statistics as st, sys
R = f'{sys.argv[1]}/r2475_absent_copy_hallmarks'; U = {}
for s in 2, 3:   # seeds judged; seed 1 set the rule
    L = [l.rstrip('\n').split('\t') for l in open(f'{R}/e1/s{s}/units.tsv')]; ix = {k: i for i, k in enumerate(L[0])}
    for l in L[1:]:
        if l[ix['unit']] in ('P', 'h2'): U.setdefault((l[ix['DIV']], l[ix['unit']], l[ix['genome']]), []).append((float(l[ix['div']]), float(l[ix['on_donor']]), float(l[ix['on_own']]), float(l[ix['unmapped']])))
med = lambda k, i: round(st.median(x[i] for x in U[k]), 2); mean = lambda k, i: round(st.mean(x[i] for x in U[k]), 4)
sim = [dict(d=float(d), n=len(U[d, 'P', 'absent']), absent=med((d, 'P', 'absent'), 0), present=med((d, 'P', 'present'), 0), allele=med((d, 'h2', 'absent'), 0), donor=mean((d, 'P', 'absent'), 1), own=mean((d, 'P', 'present'), 2), unmapped=mean((d, 'P', 'absent'), 3)) for d in sorted({k[0] for k in U}, key=float)]
real = []
for l in open(f'{R}/judged.e2.txt'):
    if l.startswith('## CHROM-ABSENT'): break
    f = l.split('\t')
    if f[0][:4] in ('alt:', 'pri:'): real.append([int(f[3])] + [float(x) for x in f[4].split('/')])
assert len(real) == 16
json.dump(dict(sim=sim, real=sorted(real, key=lambda r: -r[1])), sys.stdout)
