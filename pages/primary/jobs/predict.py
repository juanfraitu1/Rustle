"""Print-build numbers of every read -> reads.json; checks the Python hash; writes renamed.fq and the predictions BEFORE stock minimap2 runs."""
import json, os
from mm_hash import *
R = []; ctg = [l.split('\t')[0] for l in open(os.environ['FAI'])]
for l in open('print.err'):
    f = l.rstrip('\n').split('\t')
    if f[0] == 'READ': R.append(dict(name=f[1], len=int(f[2]), num=int(f[3]), anc=[], sort=[]))
    elif f[0] == 'ANCHOR': R[-1]['anc'].append(tuple(map(int, f[1:])))
    elif f[0] == 'SORT':
        if f[1] == '0': R[-1]['sort'] = []
        R[-1]['sort'].append(tuple(map(int, f[1:])))
n = 0
for r in R:
    assert r['num'] == read_number(r['name'], r['len'])
    for x, y, c, h in r['anc']: assert tie_number(x, y, c, r['num']) == h; n += 1
print('Python = minimap2 on', len(R), 'read numbers and', n, 'tie numbers')
out = []
for r in R:
    A = {(h, x >> 32 & 0x7fffffff): (x, y, c) for x, y, c, h in r["anc"]}
    r['hits'] = [dict(chrom=ctg[rid], start=rs, end=re, score=sc, hash=h, x=str(A[h, rid][0]), y=str(A[h, rid][1]), cnt=A[h, rid][2], rev=A[h, rid][0] >> 63) for _, rid, rs, re, sc, h, key in r['sort']]
    if not r['hits']: continue               # one alignment: nothing to sort
    top = [h for h in r['hits'] if h['score'] == r['hits'][0]['score']]
    r['ties'] = len(top); del r['anc'], r['sort']; out.append(r)
json.dump(out, open('reads.json', 'w'))
def win(r, name, seed=11, use=True):
    k = read_number(name, r['len'], seed, use); t = r['hits'][:r['ties']]
    h = max(t, key=lambda h: tie_number(int(h['x']), int(h['y']), h['cnt'], k)); return f"{h['chrom']}:{h['start']+1}"
fq = open('reads.fq').read().split('\n'); S = {fq[i][1:]: (fq[i+1], fq[i+3]) for i in range(0, len(fq) - 3, 4)}
with open('renamed.fq', 'w') as g, open('predictions.tsv', 'w') as p:
    for i, r in enumerate(out):
        s, q = S[r['name']]
        for j in range(100):
            nm = f"read{i:04d}_{j:02d}"; g.write(f'@{nm}\n{s}\n+\n{q}\n')
            print('rename', r['name'], nm, r['ties'], win(r, nm), sep='\t', file=p)
        print('default', r['name'], r['name'], r['ties'], win(r, r['name']), sep='\t', file=p)
        for sd in range(1, 21): print(f'seed{sd}', r['name'], r['name'], r['ties'], win(r, r['name'], sd), sep='\t', file=p)
        print('nohash', r['name'], 'any', r['ties'], win(r, '', 11, False), sep='\t', file=p)
