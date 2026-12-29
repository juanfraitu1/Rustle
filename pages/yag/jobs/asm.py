"""Q6: copies with a spliced transcript, chains equal to the annotation, per library and draw -> tab/asm.json, ASM.txt"""
import re
from q import *
def txs(p, y):
    ex, s = collections.defaultdict(list), {}
    for f in Y.lines(p, y):
        if f[2] == 'exon': t = re.search('transcript_id "([^"]+)"', f[8])[1]; ex[t].append((int(f[3]) - 1, int(f[4]))); s[t] = f[6]
    return [(s[t], sorted(b)) for t, b in ex.items()]
out = {}; import os
for n in BAM:
    sp = n[:3]; y, GG = genes(sp); known = {(s, chain(b)) for s, b in txs(f'{A}/ref/{sp}.gtf', y) if len(b) > 1}
    for t in ('rustle', 'st'):
        D = {}
        for d in sorted(os.listdir(f'{O}/run/{n}')) if os.path.isdir(f'{O}/run/{n}') else []:
            p = f'{O}/run/{n}/{d}/{t}.gtf'
            if not os.path.exists(p): continue
            T = [(s, b, Y.best(GG, s, b)) for s, b in txs(p, y) if len(b) > 1]; T = [x for x in T if x[2]]; C = {(s, chain(b)) for s, b, _ in T}; h = {x[2] for x in T}
            D[d] = dict(copies=len(h), copies_twin0=sum(G[sp][g]['twin_distance'] == '0' for g in h), chains=len(C), ref=len(C & known), who=sorted(h))
        out.setdefault(n, {})[t] = D
        by = collections.defaultdict(list); [by[d.split('.s')[0]].append(v) for d, v in D.items()]
        print(n, t, *[f'{k}: ' + '/'.join(str(round(st.mean(v[m] for v in V), 1)) for m in ('copies', 'chains', 'ref')) for k, V in sorted(by.items())], sep='  ')
for sp, n in PAIR.items():
    for t in ('rustle', 'st'):
        a, b = (set(out[k][t].get('full', dict(who=[]))['who']) for k in (sp + '_untargeted', n)); print(n, t, 'copies with a spliced transcript: untargeted', len(a), 'targeted', len(b), 'both', len(a & b), 'only untargeted', [(g, G[sp][g]['group'], G[sp][g]['twin_distance']) for g in sorted(a - b)][:12])
json.dump(out, open(f'{O}/tab/asm.json', 'w'))
