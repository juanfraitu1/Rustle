"""splice.py OUT SETS REAL (after 7_splice.sh OUT; SETS = folder with testis, cells; REAL = junction usage of H1 v endoderm, 6_real.sbatch): alternative splicing one event at a time -> tables/splice.json
Event = two forms, each a list of introns: SE skipped exon (form 1 has the exon), A5SS, A3SS (form 1 has the longer exon), MXE. Reads of a form = mean over its introns; share = form 1 / (form 1 + form 2), per library.
Real: the events of rMATS on short reads (FDR <= 0.05, change >= 0.1). Simulated: genes with a planted switch (3 in 10) whose two switching isoforms differ by exactly one such event; true share = molecules of all isoforms with the introns of each form.
Table: events with 10 or more reads in every library. Retained introns are left out: no junction read shows them.
Examples (rule set before looking), 20 or more reads in every library. Real: a site of the event is called at the default FDR with a change >= 0.1, short reads change the same way, gene not among examples.json; the largest min(|long|, |short|).
Simulated: both isoforms annotated; the gene with the median error of its type."""
import collections, json, multiprocessing as mp, os, statistics, sys
import st; from score import introns, num, rows
KIND = ['SE', 'A5SS', 'A3SS', 'MXE']; diff = lambda u: sum(u[3:]) / 3 - sum(u[:3]) / 3; HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def event(p, q, strand):       # two intron chains -> (kind, form 1, form 2) when they differ by exactly one event, else None
    a, b = sorted(set(p) - set(q)), sorted(set(q) - set(p))
    if (len(a), len(b)) == (1, 2): a, b, p, q = b, a, q, p
    if (len(a), len(b)) == (2, 1): return ('SE', a, b) if a[0][0] == b[0][0] and a[1][1] == b[0][1] and p.index(a[1]) == p.index(a[0]) + 1 else None
    if (len(a), len(b)) == (2, 2): 
        if a[0][0] != b[0][0] or a[1][1] != b[1][1]: return None
        if a[0][1] > b[0][1]: a, b = b, a          # form 1 has the left exon, as in rmats()
        return ('MXE', a, b) if a[1][0] <= b[0][1] else None
    if (len(a), len(b)) != (1, 1): return None
    (s, e), (t, f) = a[0], b[0]
    if (s == t) == (e == f): return None
    left = e == f; i, j = p.index(a[0]), q.index(b[0])      # the changed end: left end of the intron, or right
    if left and not (i and j) or not left and not (i + 1 < len(p) and j + 1 < len(q)): return None   # no intron beyond it: could be another first or last exon
    if (left and s < t) or (not left and e > f): a, b = b, a      # form 1 has the longer exon
    return ('A5SS' if left == (strand == '+') else 'A3SS', a, b)
def rmats(kind, r):
    i = lambda k: int(r[k])
    if kind == 'SE': return [(i('upstreamEE'), i('exonStart_0base')), (i('exonEnd'), i('downstreamES'))], [(i('upstreamEE'), i('downstreamES'))], 1
    if kind == 'MXE':       # rMATS: form 1 = first exon on the + strand, second on the - strand; here form 1 = the left exon
        f = lambda x: [(i('upstreamEE'), i(x + 'ExonStart_0base')), (i(x + 'ExonEnd'), i('downstreamES'))]
        return f('1st'), f('2nd'), 1 if r['strand'] == '+' else -1
    ls, le, ss, se, fs, fe = (i(k) for k in ('longExonStart_0base', 'longExonEnd', 'shortES', 'shortEE', 'flankingES', 'flankingEE'))
    return ([(le, fs)], [(se, fs)], 1) if fs >= le else ([(fe, ls)], [(fe, ss)], 1)
def load(a):     # reads per intron of one library
    path, want = a; out = {}
    with open(path) as f:
        h = next(f).rstrip('\n').split('\t'); w = h.index('placed_w')
        for l in f:
            x = l.rstrip('\n').split('\t'); k = (x[0] + x[1], int(x[2]), int(x[3]))
            if k in want: out[k] = float(x[w])
    return out
def share(C, cs, f1, f2):      # six libraries -> (reads of both forms, share of form 1), None under one read
    n = [[sum(c.get((cs, *x), 0) for x in f) / len(f) for c in C] for f in (f1, f2)]; tot = [a + b for a, b in zip(*n)]
    return (tot, [a / t for a, t in zip(n[0], tot)]) if min(tot) > 0 else None
def offset(path, chains):      # introns.tsv against (exon end, next exon start - 1)
    K = set(); f = open(path); next(f)
    for l in f: x = l.split('\t'); K.add((x[0] + x[1], int(x[2]), int(x[3])))
    I = {(cs, *x) for cs, c in chains for x in c}; best = max((len({(c, a + i, b + j) for c, a, b in I} & K), i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)); assert best[0] > 1000, best; return best[1:]
def counts(paths, need, off, pool):
    m = {(c, a + off[0], b + off[1]): (c, a, b) for c, a, b in need}; return [{m[k]: v for k, v in o.items()} for o in pool.map(load, [(p, set(m)) for p in paths], 1)]
def real(REAL, pool, U='/anvme/workspace/v138da13-rustle/usage_page_2026-12-29/sr/rmats'):
    E = {}
    for k in KIND:
        for r in rows(f'{U}/{k}.MATS.JC.txt'):
            if r['IncLevelDifference'] == 'NA' or num(r['FDR']) > .05 or abs(num(r['IncLevelDifference'])) < .1: continue
            f1, f2, g = rmats(k, r); lev = [[float(x) for x in r[c].split(',') if x != 'NA'] for c in ('IncLevel2', 'IncLevel1')]; lev = [sum(v) / len(v) for v in lev]      # condition 2 = stem cells
            assert abs(lev[1] - lev[0] - num(r['IncLevelDifference'])) < .02; E.setdefault((r['chr'] + r['strand'], k, tuple(f1), tuple(f2)), (r['geneSymbol'], [x if g > 0 else 1 - x for x in lev]))
    M = [(m[0] + m[1], introns(m[3])) for m in st.models(REAL + '/../x.final.gtf').values()]; P = [f'{REAL}/junctions/{s}.introns.tsv' for s in ('h1_1', 'h1_2', 'h1_3', 'de1', 'de2', 'de3')]; off = offset(P[0], M); C = counts(P, {(e[0], *x) for e in E for f in e[2:] for x in f}, off, pool)
    hit = {(r['chrom'] + r['strand'], int(r['start']) - off[0], int(r['end']) - off[1]) for r in rows(REAL + '/junctions.B_vs_A.tsv') if num(r['usage_empirical_FDR']) <= .05 and abs(num(r['psi_diff'])) >= .1}
    old = {g['gene'] for g in json.load(open(HERE + '/tables/examples.json'))['genes']}; tab = {}; ex = {}
    for k in KIND:
        V = []
        for (cs, kind, f1, f2), (g, lev) in E.items():
            if kind != k: continue
            s = share(C, cs, f1, f2)
            if s and min(s[0]) >= 10: V.append((diff(s[1]), lev[1] - lev[0], g, cs, f1, f2, s, lev))
        tab[k] = dict(changed=sum(e[1] == k for e in E), measured=len(V), same=sum(v[0] * v[1] > 0 for v in V))
        ok = [v for v in V if min(v[6][0]) >= 20 and v[0] * v[1] > 0 and v[2] not in old and any((v[3], *x) in hit for f in v[4:6] for x in f)]; tab[k]['candidates'] = len({v[2] for v in ok})
        if ok: v = max(ok, key=lambda v: (min(abs(v[0]), abs(v[1])), v[2])); ex[k] = dict(gene=v[2], chrom=v[3][:-1], strand=v[3][-1], form1=v[4], form2=v[5], reads=v[6][0], share=v[6][1], short=v[7])
    return tab, ex
def sim(OUT, SETS, pool):
    L = ['A1', 'A2', 'A3', 'B1', 'B2', 'B3']; V = collections.defaultdict(list); n = collections.Counter()
    for s in ('testis', 'cells'):
        D = f'{SETS}/{s}'; sw = {g['gene'] for g in rows(D + '/genes.d30.tsv') if g['switch'] == '1'}; mol = collections.defaultdict(lambda: [0] * 6); by = collections.defaultdict(dict); name = {}; chains = []
        for t in rows(D + '/deal.d30.tsv'):
            if t['key'] == 'mono': continue
            i = next(i for i, c in enumerate(t['key']) if c in '+-' and t['key'][i + 1:i + 2].isdigit()); cs = t['key'][:i + 1]; c = tuple(tuple(map(int, x.split('-'))) for x in t['key'][i + 1:].split(',')); v = [int(t[l]) for l in L]; chains.append((cs, c))
            for x in c: mol[(cs, *x)] = [a + b for a, b in zip(mol[(cs, *x)], v)]
            if t['gene'] in sw: by[t['gene']][cs, c] = [a + b for a, b in zip(by[t['gene']].get((cs, c), [0] * 6), v)]; name.setdefault((t['gene'], c), t['transcript'])
        ev = []
        for g, T in by.items():
            tot = [sum(v) for v in zip(*T.values())]
            if min(tot) == 0: continue
            d = {k: diff([a / b for a, b in zip(v, tot)]) for k, v in T.items()}; hi, lo = max(d, key=lambda k: (d[k], k)), min(d, key=lambda k: (d[k], k)); e = event(hi[1], lo[1], hi[0][-1]) if hi[0] == lo[0] else None
            if e: ev.append((g, hi[0], *e, all(not name[g, k[1]].startswith('novel') for k in (hi, lo)))); n[e[0]] += 1
        P = [f'{OUT}/{s}/u/junctions/d30{l}.introns.tsv' for l in L]; C = counts(P, {(e[1], *x) for e in ev for f in e[3:5] for x in f}, offset(P[0], chains), pool); M = [{k: v[i] for k, v in mol.items()} for i in range(6)]
        for g, cs, k, f1, f2, ann in ev:
            m, t = share(C, cs, f1, f2), share(M, cs, f1, f2)
            if m and t and min(m[0]) >= 10: V[k].append((abs(diff(m[1]) - diff(t[1])), g, s, cs, f1, f2, m, t[1], ann))
    tab, ex = {}, {}
    for k in KIND:
        v = V[k]; tab[k] = dict(switched=n[k], measured=len(v), same=sum(diff(x[6][1]) * diff(x[7]) > 0 for x in v), median_error=statistics.median(x[0] for x in v) if v else None)
        ok = sorted((x for x in v if x[8] and min(x[6][0]) >= 20), key=lambda x: x[:2]); tab[k]['candidates'] = len(ok)
        if ok: x = ok[len(ok) // 2]; ex[k] = dict(gene=x[1], set=x[2], chrom=x[3][:-1], strand=x[3][-1], form1=x[4], form2=x[5], reads=x[6][0], share=x[6][1], true=x[7])
    return tab, ex
def selftest():
    a = ((5, 8), (10, 20), (30, 40), (50, 60)); assert event(a, ((5, 8), (10, 40), (50, 60)), '+') == ('SE', [(10, 20), (30, 40)], [(10, 40)]); assert event(((5, 8), (10, 40), (50, 60)), a, '+')[0] == 'SE'
    assert event(a, ((5, 8), (10, 20), (33, 40), (50, 60)), '+') == ('A5SS', [(33, 40)], [(30, 40)]) and event(a, ((5, 8), (10, 20), (33, 40), (50, 60)), '-')[0] == 'A3SS'; assert event(a, ((6, 8),) + a[1:], '+') is None
    assert event(a, ((5, 8), (10, 32), (35, 40), (50, 60)), '+') == ('MXE', [(10, 20), (30, 40)], [(10, 32), (35, 40)]); assert event(a, a, '+') is None and event(a, a[1:], '+') is None
    assert share([{('c+', 1, 2): 6, ('c+', 3, 4): 10, ('c+', 1, 4): 8}], 'c+', [(1, 2), (3, 4)], [(1, 4)]) == ([16], [.5]); print('ok')
if __name__ == '__main__':
    selftest()
    if sys.argv[1:] == ['selftest']: sys.exit()
    OUT, SETS, REAL = sys.argv[1:4]
    with mp.Pool(12) as pool: (rt, re_), (stab, se) = real(REAL, pool), sim(OUT, SETS, pool)
    G = {e['gene'] for e in se.values() if e['gene'].startswith('ENSG')}; nm = {}
    if G:
        for l in open('/anvme/workspace/v138da13-rustle/pages_runs_2026-12-29b/lrgasp/data/ref/v38.gtf'):
            if '\tgene\t' in l and st.at(l.split('\t')[8], 'gene_id') in G: nm[st.at(l.split('\t')[8], 'gene_id')] = st.at(l.split('\t')[8], 'gene_name')
    for e in se.values(): e['gene'] = nm.get(e['gene'], e['gene']).replace('gene-', '')
    for k in KIND: print(k, 'real', rt[k], 'sim', stab[k])
    f = lambda v: [round(x, 2) for x in v]
    for k in KIND:
        for w, X in (('real', re_), ('sim', se)):
            if k in X: e = X[k]; print(k, w, e['gene'], e.get('set', ''), e['chrom'], e['strand'], e['form1'], e['form2'], [round(x) for x in e['reads']], f(e['share']), 'ref', f(e.get('short') or e['true']))
    json.dump(dict(real=rt, sim=stab, examples=dict(real=re_, sim=se)), open(HERE + '/tables/splice.json', 'w'), indent=1)
