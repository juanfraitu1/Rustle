"""three example genes by the rule at the end of PLAN.txt, but from the calls at the default FDR (changed after the results were seen, see HOWTO.txt) -> tables/examples.json"""
import json, re, score, st, collections
from score import N, rows, num, introns, called
R = '/anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/lrgasp/data/ref/v38.gtf'; S = ['h1_1', 'h1_2', 'h1_3', 'de1', 'de2', 'de3']
A = {}; T = {}
for l in open(R):
    f = l.split('\t')
    if len(f) < 9 or f[2] != 'exon': continue
    t = st.at(f[8], 'transcript_id'); T.setdefault(t, [f[0], f[6], (st.at(f[8], 'gene_name'), st.at(f[8], 'gene_type')), []])[3].append((int(f[3]), int(f[4])))
for t, v in T.items(): v[3].sort(); A.setdefault((v[0] + v[1], introns(v[3])), (t, *v[2]))
M = st.models(N + '/real/rustle.gtf'); p = N + '/real/h1de/rustle'; tab = {r['transcript_id']: r for r in rows(p + '.table.tsv')}; res = {r['transcript_id']: r for r in rows(p + '.rustle.tsv')}; best = json.load(open(N + '/real/best.rustle.json')); by = collections.defaultdict(list)
for t, r in tab.items(): by[r['gene_id']].append(t)
C = called(p, 'rustle usage, plain FDR'); D = called(p, 'rustle usage'); out = []
for g in {g for _, g in D}:
    if g not in best: continue
    d, c, kind, a, b, q, e, _ = best[g]
    if not (q <= .05 and abs(e) >= .1 and d * e > 0) or kind == 'RI': continue
    ann = {t: A.get((M[t][0] + M[t][1], introns(M[t][3]))) for t in by[g]}; has = lambda t, f: all(tuple(x) in introns(M[t][3]) for x in f)
    u = lambda t: num(res[t]['usage_diff']); X = [t for t in by[g] if has(t, a) and ann[t]]; Y = [t for t in by[g] if has(t, b) and ann[t] and t not in X]
    if not X or not Y: continue
    x, y = max(X, key=lambda t: abs(u(t))), max(Y, key=lambda t: abs(u(t)))
    if ann[x][1] != ann[y][1] or ann[x][2] != 'protein_coding' or u(x) * u(y) >= 0 or not ((x, g) in C or (y, g) in C): continue
    tot = [sum(num(tab[t][s]) for t in by[g]) for s in S]; one = lambda t: dict(annotated=ann[t][0], exons=M[t][3], share=[num(tab[t][s]) / n for s, n in zip(S, tot)], reads=[num(tab[t][s]) for s in S], change=u(t), fdr=num(res[t]['regular_FDR']), default_fdr=num(res[t]['empirical_FDR']))
    out.append((min(max(abs(u(x)), abs(u(y))), abs(e)), dict(gene=ann[x][1], chrom=c[:-1], strand=c[-1], event=kind, form1=a, form2=b, long=d, short=e, short_fdr=q, total=tot, isoforms=[one(x), one(y)], default_call=any((t, g) in D for t in (x, y)))))
out.sort(key=lambda x: -x[0]); seen = set(); out = [o for _, o in out if not (o['gene'] in seen or seen.add(o['gene']))]
print(len(out), 'genes fit the rule'); [print(o['gene'], o['event'], round(o['long'], 2), round(o['short'], 2), [round(i['change'], 2) for i in o['isoforms']], [int(x) for x in o['total']], o['default_call']) for o in out[:8]]; score.dump('examples', dict(fit=len(out), genes=out[:3]))
