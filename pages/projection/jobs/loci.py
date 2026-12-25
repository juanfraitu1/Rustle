"""loci.py OUT.json T TAXID TOOL=out.gff3 ...: genes to draw for one target, after score.py. Chosen by rule: symbol known, 6 to 15 exons,
gene span under 80 kb; per outcome pattern of the tools (genes.tsv + chain of the drawn transcript) the first by md5 of the GeneID:
3 where every tool equals RefSeq, then 1 for each of the 5 most frequent patterns in which the tools differ.
Drawn transcript = the gene's coding transcript with most exons (first on a tie)."""
import hashlib, json, os, sys
from collections import Counter, defaultdict
A = sys.argv; out, T, TAX = A[1:4]; tools = dict(a.split('=', 1) for a in A[4:]); D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.argv = ['score.py', T, TAX, f'{D}/runs/{T}/loci_tmp'] + A[4:]; os.makedirs(sys.argv[3], exist_ok=True)
import contextlib, io
G = {'__name__': 'score', '__file__': f'{D}/jobs/score.py'}
with contextlib.redirect_stdout(io.StringIO()): exec(open(f'{D}/jobs/score.py').read(), G)
src, gtx, pairs, tx, tp, chain, chains, state = (G[k] for k in 'src gtx pairs tx tp chain chains state'.split())
M = {t: G['models'](p)[0] for t, p in tools.items()}
sym = {}
for l in open(f'{D}/in/human.gff3'):
    f = l.split('\t')
    if len(f) > 8 and f[2] == 'gene': a = G['at'](f[8]); sym[a['ID']] = a['Name']
byg = defaultdict(list)
for p, (c, s, g) in tx.items(): byg[g].append((c, s, sorted(tp[p]), p))
pat = defaultdict(list)
for g in sorted(pairs, key=lambda g: hashlib.md5(g.encode()).hexdigest()):
    ts = [t for t in gtx[g] if src[t][0][3]]; t = max(ts, key=lambda t: len(src[t][0][2])); c, s, e, cd = src[t][0]
    if sym[g].startswith('LOC') or not 6 <= len(e) <= 15 or e[-1][1] - e[0][0] > 80000: continue
    key = []
    for x in tools:
        k = M[x].get(t, []); key.append('none' if not k else 'same' if any((a, b, chain(z)) in chains for a, b, z, _ in k) else state[x][g] if state[x][g] == 'elsewhere' else 'other')
    pat[tuple(key)].append((g, t))
cnt = Counter({k: len(v) for k, v in pat.items()}); names = list(tools)
print('patterns', names, cnt.most_common(20))
pick = pat[('same',) * len(names)][:3] + [pat[k][0] for k, _ in cnt.most_common() if len(set(k)) > 1][:5]
key_of = {v: k for k, vs in pat.items() for v in vs}; L = []
for g, t in pick:
    c, s, e, cd = src[t][0]; rows = {x: [[a, b, z] for a, b, z, _ in M[x].get(t, [])] for x in names}
    want = {chain(z) for r in rows.values() for _, _, z in r}; wi = Counter(i for w in want for i in w)
    r = max(byg[pairs[g]], key=lambda r: (chain(r[2]) in want, sum(wi[i] for i in chain(r[2])), -len(r[2])))
    L.append(dict(gene=sym[g], tx=t, human=[c, s, e], ref=[r[0], r[1], r[2], r[3].replace('rna-', '')], rows=rows, out=key_of[g, t]))
json.dump(dict(T=T, tools=names, patterns=[[list(k), n] for k, n in cnt.most_common()], loci=L), open(out, 'w'), separators=(',', ':'))
for l in L: print(T, l['gene'], l['tx'], l['out'])
