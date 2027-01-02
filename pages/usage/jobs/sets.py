"""sets.py REAL (the folder with h1de/ and junctions/; run from WORKSPACE/jobs like splice.py): three figures of H1 stem cells v endoderm -> tables/sets.json
volcano: every tested transcript of Rustle: change of its share x plain FDR, and whether the default (empirical) FDR also passes.
genes:   annotated genes with a call (plain FDR of satuRn, the model inside Rustle; change >= 0.1) for the four assemblers, and genes with a changed event in the short reads (rMATS, FDR <= 0.05, change >= 0.1),
         as sets. A call counts for the GENCODE gene that owns most of the transcript's introns; calls without one are counted apart. tested = the genes each assembler could test.
psi:     the splicing events that change in the short reads and have >= 10 long reads in every library (those of splice.json): share of the upper path, 6 short-read and 6 long-read libraries."""
import collections, json, math, multiprocessing as mp, os, re, sys
import st; from score import called, introns, num, rows
from splice import KIND, counts, diff, offset, rmats, share
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); W = '/anvme/workspace/v138da13-rustle'; GTF = f'{W}/pages_runs_2026-12-29c/lrgasp/data/ref/v38.gtf'; U = f'{W}/usage_page_2026-12-29/sr/rmats'; TOOLS = ['flair', 'isoquant', 'rustle', 'stringtie']
def A(s, k): m = re.search(k + r' "([^"]+)"', s) or re.search(r'gene_id "([^"]+)"', s); return m[1]     # spike-ins have no gene_name
def owner(I, by):      # gene with most of the introns
    c = collections.Counter(g for x in I for g in by.get(x, ())); return min(c, key=lambda g: (-c[g], g)) if c else None
assert owner([1, 2, 3], {1: ['a'], 2: ['a', 'b'], 3: ['c']}) == 'a' and owner([9], {}) is None
REAL = sys.argv[1]; by, E, nm = collections.defaultdict(set), collections.defaultdict(list), {}
for l in open(GTF):
    f = l.split('\t')
    if len(f) > 8 and f[2] == 'exon': E[f[0] + f[6], A(f[8], 'transcript_id')].append((int(f[3]), int(f[4]))); nm[A(f[8], 'transcript_id')] = (A(f[8], 'gene_id'), A(f[8], 'gene_name'))
for (cs, t), e in E.items(): [by[cs, x].add(nm[t][0]) for x in introns(sorted(e))]
sym = {g: n for g, n in nm.values()}; S, tested, out = {}, {}, {}
for t in TOOLS:
    M = st.models(f'{REAL}/{t}.gtf'); own = lambda x: owner([(M[x][0] + M[x][1], i) for i in introns(M[x][3])], by); c = called(f'{REAL}/h1de/{t}', 'satuRn, plain FDR')
    S[t] = {own(x) for x, _ in c}; out[t] = dict(calls=len(c), no_gene=sum(own(x) is None for x, _ in c)); S[t].discard(None); tested[t] = {own(r['transcript_id']) for r in rows(f'{REAL}/h1de/{t}.table.tsv')} - {None}
ev, sr = {}, set()
for k in KIND + ['RI']:
    for r in rows(f'{U}/{k}.MATS.JC.txt'):
        if r['IncLevelDifference'] == 'NA' or num(r['FDR']) > .05 or abs(num(r['IncLevelDifference'])) < .1: continue
        sr.add(r['GeneID'])
        if k == 'RI': continue
        f1, f2, g = rmats(k, r); s = [[num(x) for x in r[c].split(',')] for c in ('IncLevel2', 'IncLevel1')]; ev.setdefault((r['chr'] + r['strand'], k, tuple(f1), tuple(f2)), (r['geneSymbol'], [x if g > 0 else 1 - x for v in s for x in v]))
assert len(sr & set(sym)) > .9 * len(sr), ('gene ids of rMATS and GENCODE differ', list(sr)[:3])
S['short'] = sr; G = collections.Counter(tuple(k for k in S if g in S[k]) for g in set().union(*S.values())); every = set.intersection(*tested.values()); G4 = collections.Counter(tuple(k for k in S if g in S[k]) for g in every)
short = {t: [len(S[t] & sr), len(S[t])] for t in TOOLS}
def main():
    nmz = {r['transcript_id']: r['gene_id'] for r in rows(f'{REAL}/h1de/rustle.table.tsv')}; M = st.models(f'{REAL}/rustle.gtf'); V = []
    for r in rows(f'{REAL}/h1de/rustle.rustle.tsv'):
        q, e, d = (num(r[k]) for k in ('regular_FDR', 'empirical_FDR', 'usage_diff'))
        if math.isnan(q) or math.isnan(d): continue
        m = M[r['transcript_id']]; g = owner([(m[0] + m[1], i) for i in introns(m[3])], by); V.append([round(d, 3), round(-math.log10(max(q, 1e-300)), 2), 2 if e <= .05 and abs(d) >= .1 else 1 if q <= .05 and abs(d) >= .1 else 0, sym.get(g, '')])
    P = [f'{REAL}/h1de/junctions/{s}.introns.tsv' for s in ('h1_1', 'h1_2', 'h1_3', 'de1', 'de2', 'de3')]
    if not os.path.exists(P[0]): P = [f'{JX}/junctions/{s}.introns.tsv' for s in ('h1_1', 'h1_2', 'h1_3', 'de1', 'de2', 'de3')]
    with mp.Pool(6) as pool: C = counts(P, {(e[0], *x) for e in ev for f in e[2:] for x in f}, offset(P[0], [(m[0] + m[1], introns(m[3])) for m in M.values()]), pool)
    H = []
    for (cs, k, f1, f2), (g, lev) in ev.items():
        s = share(C, cs, f1, f2)
        if s and min(s[0]) >= 10: H.append([g, KIND.index(k), [None if math.isnan(x) else round(x, 2) for x in lev], [round(x, 2) for x in s[1]]])
    json.dump(dict(volcano=V, genes=dict(order=list(S), all=[[list(k), v] for k, v in G.most_common()], tested_by_all=len(every), within=[[list(k), v] for k, v in G4.most_common()], calls=out, confirmed=short, tested={t: len(v) for t, v in tested.items()}), psi=dict(kinds=KIND, rows=H)), open(HERE + '/tables/sets.json', 'w'), separators=(',', ':'))
    print(len(V), collections.Counter(v[2] for v in V), len(H), collections.Counter(h[1] for h in H)); print(out, short); print(len(every)); [print(k, v) for k, v in G.most_common()]; print('within', *G4.most_common(), sep='\n')
if __name__ == '__main__': JX = sys.argv[2]; main()
