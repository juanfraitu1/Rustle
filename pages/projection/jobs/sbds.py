"""sbds.py OUT.json (run in PROJECTION_DIR): SBDS and its extra copies in the copies-mode lifts of pseudo.sbatch; both lifts must agree"""
import json, sys
from collections import defaultdict
import pysam
COMP = str.maketrans('ACGTN', 'TGCAN'); at = lambda s: dict(x.split('=', 1) for x in s.rstrip(';\n').split(';') if '=' in x)
def rep(fa, gff):
    tx, P, q, out = {}, defaultdict(lambda: defaultdict(list)), {}, []
    for l in open(gff):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t'); a = at(f[8])
        if a.get('gene_name') != 'SBDS': continue
        if f[2] == 'gene': q[a['ID']] = a.get('sequence_ID')
        elif f[2] == 'transcript': tx[a['ID']] = (f[0], f[6], a['Parent'])
        elif f[2] in ('exon', 'CDS'): P[a['Parent']][f[2]].append((int(f[3]), int(f[4])))
    F = pysam.FastaFile(fa)
    for t, (c, s, g) in tx.items():
        r = lambda x: x.translate(COMP)[::-1] if s == '-' else x
        e, cd = sorted(P[t]['exon']), sorted(P[t]['CDS']); 
        if not cd: continue
        d = r(''.join(F.fetch(c, a - 1, b) for a, b in cd).upper()); stop = next(i // 3 + 1 for i in range(0, len(d) - 2, 3) if d[i:i + 3] in ('TAA', 'TAG', 'TGA'))
        site = [r((F.fetch(c, a[1], a[1] + 2) + F.fetch(c, b[0] - 3, b[0] - 1)).upper()) for a, b in zip(e, e[1:])]; pos = [p for a, b in cd for p in range(a, b + 1)]; pos = pos[::-1] if s == '-' else pos
        out.append(dict(place=[c, e[0][0], e[-1][1], s], exons=e, cds=cd, len=len(d), stop=stop, stop_pos=pos[3 * stop - 2], sites=site[::-1] if s == '-' else site, id=q[g] and round(float(q[g]), 3)))
    return out
res = [dict(sp='Human', **x) for x in rep('in/human.fa', 'in/human.gff3')]
for T in ('PTR', 'GGO', 'PAB'):
    a, b = (rep(f'in/{T}.fa', f'runs/pseudo/{T}/{x}.gff3') for x in ('liftoff', 'rustle')); assert [{**x, 'id': 0} for x in a] == [{**x, 'id': 0} for x in b], T
    res += [dict(sp=T, **x) for x in b]
json.dump(res, open(sys.argv[1], 'w'), separators=(',', ':'))
for r in res: print({k: v for k, v in r.items() if k not in ('exons', 'cds')})
