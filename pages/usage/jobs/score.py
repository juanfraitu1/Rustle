"""scores of PLAN.txt -> tables/*.json.   score.py planted SET | events | sequins SET | null | selftest"""
import collections, csv, glob, json, math, os, sys
import st
N = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); TOOLS = ['flair', 'isoquant', 'rustle', 'stringtie']; FDR, DIFF = .05, .1
TESTS = {'DEXSeq': ('DEXSeq', 'FDR'), 'DRIMSeq': ('DRIMSeq', 'FDR'), 'edgeR': ('edgeR', 'FDR'), 'satuRn': ('satuRn', 'FDR'), 'satuRn, plain FDR': ('satuRn', 'regular_FDR'),
         'rustle usage': ('rustle', 'empirical_FDR'), 'rustle usage, plain FDR': ('rustle', 'regular_FDR')}
rows = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
num = lambda x: float(x) if x not in ('', 'NA', 'nan', 'NaN') else math.nan
introns = lambda E: tuple((a[1], b[0] - 1) for a, b in zip(E, E[1:]) if b[0] - 1 > a[1])
def names(prefix):      # the packages read a table with ':' written as '_'
    return {t['transcript_id'].replace(':', '_'): (t['transcript_id'], t['gene_id']) for t in rows(prefix + '.table.tsv')}
def called(prefix, test):
    f, c = TESTS[test]; p = f'{prefix}.{f}.tsv'
    if not os.path.exists(p): return None
    nm = names(prefix); return {nm[r['transcript_id'].replace(':', '_')]: num(r['usage_diff']) for r in rows(p) if num(r[c]) <= FDR and abs(num(r['usage_diff'])) >= DIFF}
def dump(n, x): os.makedirs(N + '/tables', exist_ok=True); json.dump(x, open(f'{N}/tables/{n}.json', 'w'), indent=1); print(n, 'written')

class Truth:
    def __init__(s, T):   # transcript, gene, key, reads
        s.exact, s.by = {}, collections.defaultdict(collections.Counter)
        for t in T:
            if t['key'] == 'mono': continue
            i = next(i for i, c in enumerate(t['key']) if c in '+-' and t['key'][i + 1:i + 2].isdigit()); cs = t['key'][:i + 1]; I = [tuple(map(int, x.split('-'))) for x in t['key'][i + 1:].split(',')]
            s.exact[cs, tuple(I)] = (t['gene'], t['transcript'])
            for x in I: s.by[cs, x][t['gene']] += t['reads']
    def gene(s, m):       # model -> (truth gene or None, truth transcript or None)
        cs = m[0] + m[1]; I = introns(m[3])
        if (cs, I) in s.exact: return s.exact[cs, I]
        c, w = collections.Counter(), collections.Counter()
        for x in I:
            for g, n in s.by.get((cs, x), {}).items(): c[g] += 1; w[g] += n
        return (max(c, key=lambda g: (c[g], w[g], g)), None) if c else (None, None)

def planted(s):
    D = f'{N}/sets/{s}'; out = {}
    M = {t: st.models(f'{D}/{t}.gtf') for t in TOOLS if os.path.exists(f'{D}/{t}.gtf')}
    for d in ('d0', 'd10', 'd30'):
        T = rows(f'{D}/deal.{d}.tsv'); L = ['A1', 'A2', 'A3', 'B1', 'B2', 'B3']; tot = collections.defaultdict(lambda: [0] * 6)
        for t in T: t['n'] = [int(t[l]) for l in L]; t['reads'] = sum(t['n']); tot[t['gene']] = [a + b for a, b in zip(tot[t['gene']], t['n'])]
        true = {}
        for t in T:
            u = [a / b if b else math.nan for a, b in zip(t['n'], tot[t['gene']])]; true[t['transcript']] = sum(u[3:]) / 3 - sum(u[:3]) / 3
        G = {g['gene']: (int(g['eligible']), int(g['switch'])) for g in rows(f'{D}/genes.{d}.tsv')}; tr = Truth(T); sw = {g for g, v in G.items() if v[1]}; out[d] = dict(switched=len(sw), eligible=sum(v[0] for v in G.values()), tools={})
        for t in M:
            p = f'{D}/u.{d}/{t}'; where = {x: tr.gene(m) for x, m in M[t].items()}; tab = rows(p + '.table.tsv'); tg = {where[x['transcript_id']][0] for x in tab}
            o = out[d]['tools'][t] = dict(tested_transcripts=len(tab), tested_genes=len({x['gene_id'] for x in tab}), switched_tested=len(sw & tg), tests={})
            e = []; r = {k: x for x in rows(p + '.rustle.tsv') for k in [x['transcript_id']]}
            for k, x in r.items():
                g, tt = where[k]
                if tt and G[g][0] and not math.isnan(true[tt]): e.append((num(x['usage_diff']), true[tt]))
            o['usage'] = dict(n=len(e), mean_error=sum(abs(a - b) for a, b in e) / max(1, len(e)))
            for k in TESTS:
                c = called(p, k)
                if c is None: continue
                g = {where[x][0] or 'none:' + gi for x, gi in c}; good = g & sw; none = sum(x.startswith('none:') for x in g)
                o['tests'][k] = dict(calls=len(c), genes=len(g), found=len(good), false=len(g) - len(good), no_gene=none)
            print(s, d, t, {k: (v['found'], v['false']) for k, v in o['tests'].items()}, o['switched_tested'], o['usage'])
    dump('planted.' + s, out)

def events():
    E = {}; R = f'{N}/sr/rmats/'; i = int
    for k in ('SE', 'A5SS', 'A3SS', 'MXE', 'RI'):
        for r in rows(f'{R}{k}.MATS.JC.txt'):
            c = r['chr'] + r['strand']; up = lambda: (i(r['upstreamEE']), i(r['downstreamES']))
            if k == 'SE': a, b = [(i(r['upstreamEE']), i(r['exonStart_0base'])), (i(r['exonEnd']), i(r['downstreamES']))], [up()]
            elif k == 'MXE':
                f = lambda x: [(i(r['upstreamEE']), i(r[x + 'ExonStart_0base'])), (i(r[x + 'ExonEnd']), i(r['downstreamES']))]
                a, b = (f('1st'), f('2nd')) if r['strand'] == '+' else (f('2nd'), f('1st'))
            elif k == 'RI': a, b = 'RI', [up()]
            else:
                ls, le, ss, se, fs, fe = (i(r[x]) for x in ('longExonStart_0base', 'longExonEnd', 'shortES', 'shortEE', 'flankingES', 'flankingEE'))
                a, b = ([(le, fs)], [(se, fs)]) if fs >= le else ([(fe, ls)], [(fe, ss)])
            cov = [sum(x) for x in zip(*(map(i, r[f'{y}JC_SAMPLE_{z}'].split(',')) for y in 'IS' for z in '1'))] + [sum(x) for x in zip(*(map(i, r[f'{y}JC_SAMPLE_{z}'].split(',')) for y in 'IS' for z in '2'))]
            key = (c, k, tuple(a), tuple(b))
            if key not in E and r['IncLevelDifference'] != 'NA': E[key] = (num(r['FDR']), num(r['IncLevelDifference']), min(cov), k)
    print(len(E), 'events'); ch = {k for k, v in E.items() if v[0] <= .05 and abs(v[1]) >= .1}; flat = {k for k, v in E.items() if v[0] > .5 and abs(v[1]) < .05 and v[2] >= 20}
    S = ['h1_1', 'h1_2', 'h1_3', 'de1', 'de2', 'de3']; out = dict(events=len(E), changed=len(ch), flat=len(flat), changed_by_type=collections.Counter(E[k][3] for k in ch), tools={}); keep = {}
    def index(M, ids):
        by, ex = collections.defaultdict(set), collections.defaultdict(list)
        for t in ids:
            c, s, g, X = M[t]
            for x in introns(X): by[c + s, x].add(t)
            for a, b in X: ex[c + s].append((a - 1, b, t))
        for v in ex.values(): v.sort()
        return by, ex, {c: max(b - a for a, b, _ in v) for c, v in ex.items()}
    def psi(k, ix, C):     # usage difference of form 1, transcripts of both forms
        import bisect
        by, ex, wide = ix; c, kind, a, b = k; B = set.intersection(*(by.get((c, x), set()) for x in b))
        if not B: return None
        if kind == 'RI':
            u, v = b[0]; X = ex.get(c, []); A = set(); j = bisect.bisect_left(X, (u - wide.get(c, 0), 0, ''))
            while j < len(X) and X[j][0] < u:
                if X[j][1] > v: A.add(X[j][2])
                j += 1
        else: A = set.intersection(*(by.get((c, x), set()) for x in a))
        A = A - B
        if not A: return None
        p = [];
        for q in range(6):
            x, y = sum(C[t][q] for t in A), sum(C[t][q] for t in B); p.append(x / (x + y) if x + y >= 10 else None)
        h, d = [x for x in p[:3] if x is not None], [x for x in p[3:] if x is not None]
        return (sum(d) / len(d) - sum(h) / len(h), A, B) if len(h) >= 2 and len(d) >= 2 else None
    def pearson(v):
        mx, my = sum(x for x, _ in v) / len(v), sum(y for _, y in v) / len(v); return sum((x - mx) * (y - my) for x, y in v) / math.sqrt(sum((x - mx) ** 2 for x, _ in v) * sum((y - my) ** 2 for _, y in v))
    for t in TOOLS:
        M = st.models(f'{N}/real/{t}.gtf'); C = {r['transcript_id']: [num(r[x]) for x in S] for r in rows(f'{N}/real/{t}.counts.tsv')}; ix = index(M, C); P = {k: psi(k, ix, C) for k in ch | flat}; P = {k: v[0] for k, v in P.items() if v}; keep[t] = P
        a = [(P[k], E[k][1]) for k in ch if k in P]; f = [P[k] for k in flat if k in P]
        o = out['tools'][t] = dict(evaluable=len(a), same_direction=sum(x * y > 0 for x, y in a), r=pearson(a), points=[[round(x, 3), round(y, 3)] for x, y in a], flat=len(f), flat_moved=sum(abs(x) >= .1 for x in f), tests={})
        p = f'{N}/real/h1de/{t}'; tab = rows(p + '.table.tsv'); TC = {r['transcript_id']: [num(r[x]) for x in S] for r in tab}; gene = {r['transcript_id']: r['gene_id'] for r in tab}; ix = index(M, TC); best = {}
        for k in E:
            v = psi(k, ix, TC)
            if not v: continue
            for g in {gene[x] for x in v[1]} & {gene[x] for x in v[2]}:
                if g not in best or abs(v[0]) > abs(best[g][0]): best[g] = (v[0], k)
        def verdict(g):
            if g not in best: return 'no event'
            d, k = best[g]; q, e = E[k][:2]; return ('same' if d * e > 0 else 'opposite') if q <= .05 and abs(e) >= .1 else 'not significant'
        if t == 'rustle': json.dump({g: [d, k[0], k[1], k[2], k[3], *E[k][:3]] for g, (d, k) in best.items()}, open(N + '/real/best.rustle.json', 'w'))
        o['tested'] = len(tab); o['tested_genes'] = len(set(gene.values()))
        for q in TESTS:
            c = called(p, q)
            if c is None: continue
            g = {x[1] for x in c}; o['tests'][q] = dict(calls=len(c), genes=len(g), verdicts=collections.Counter(map(verdict, g)), rest=collections.Counter(map(verdict, set(gene.values()) - g)))
        print(t, {k: v for k, v in o.items() if k not in ('points', 'tests')}); [print('   ', q, v['genes'], dict(v['verdicts'])) for q, v in o['tests'].items()]
    both = [k for k in ch if all(k in keep[t] for t in TOOLS)]; out['common'] = dict(n=len(both), **{t: dict(r=pearson([(keep[t][k], E[k][1]) for k in both]), same=sum(keep[t][k] * E[k][1] > 0 for k in both)) for t in TOOLS}); print(out['common']); dump('events', out)

def sequins(s):
    Q = '/anvme/workspace/v138da13-rustle/r2345_usage_sequins/ref/'; I = [l.split() for l in list(open(Q + 'rnasequin_isoforms_2.4.tsv'))[1:]]; gn = lambda t: t.rsplit('_', 1)[0]; tot = collections.defaultdict(lambda: [0, 0])
    for n, _, a, b in I: tot[gn(n)][0] += float(a); tot[gn(n)][1] += float(b)
    D = collections.defaultdict(list); [D[gn(n)].append(abs(float(b) / tot[gn(n)][1] - float(a) / tot[gn(n)][0])) for n, _, a, b in I]; D = {g: v for g, v in D.items() if len(v) > 1}; sw = {g for g, v in D.items() if max(v) >= .1}; null = set(D) - sw
    span = {}
    for t, (c, x, g, X) in st.models(Q + 'rnasequin_annotation_2.4.gtf').items():
        o = span.get(gn(t), (x, 9e9, 0)); span[gn(t)] = (x, min(o[1], X[0][0]), max(o[2], X[-1][1]))
    def locus(m):
        if m[0] != 'chrIS': return None
        v = [(min(m[3][-1][1], b) - max(m[3][0][0], a), g) for g, (x, a, b) in span.items() if x == m[1]]; v = max(v, default=(0, None)); return v[1] if v[0] > 0 else None
    d = f'{N}/sets/{s}'; out = dict(switched=len(sw), unchanged=len(null), tools={})
    for t in TOOLS:
        M = st.models(f'{d}/{t}.gtf'); p = f'{d}/u/{t}'; tab = rows(p + '.table.tsv'); h = {locus(M[r['transcript_id']]) for r in tab}; o = out['tools'][t] = dict(tested=len(tab), switched_tested=len(h & sw), unchanged_tested=len(h & null), tests={})
        for q in TESTS:
            c = called(p, q)
            if c is None: continue
            g = {locus(M[x]) for x, _ in c}; o['tests'][q] = dict(found=len(g & sw), false=len(g & null), all_genes=len({y for _, y in c}))
        print(s, t, {k: v for k, v in o.items() if k != 'tests'}, {q: (v['found'], v['false']) for q, v in o['tests'].items()})
    dump('sequins.' + s, out)

def null():
    out = {}
    for t in TOOLS:
        out[t] = {}
        for d in sorted(glob.glob(N + '/real/null/*')):
            p = f'{d}/{t}'; g = len({r['gene_id'] for r in rows(p + '.table.tsv')}); out[t][os.path.basename(d)] = dict(tested_genes=g, **{q: (lambda c: None if c is None else len({x[1] for x in c}))(called(p, q)) for q in TESTS})
        print(t, {q: [v[q] for v in out[t].values()] for q in TESTS}, [v['tested_genes'] for v in out[t].values()])
    dump('null', out)
def selftest():
    T = Truth([dict(transcript='a', gene='G', key='c1+10-20,30-40', reads=5), dict(transcript='b', gene='H', key='c1+30-40,50-60', reads=9)])
    assert T.gene(['c1', '+', 'x', [(1, 10), (21, 30), (41, 50)]]) == ('G', 'a'); assert T.gene(['c1', '+', 'x', [(1, 10), (21, 25)]]) == ('G', None); assert T.gene(['c1', '-', 'x', [(1, 10), (21, 25)]]) == (None, None)
    assert T.gene(['c1', '+', 'x', [(1, 30), (41, 45)]]) == ('H', None); print('ok')
if __name__ == '__main__': {'planted': planted, 'events': events, 'sequins': sequins, 'null': null, 'selftest': selftest}[sys.argv[1]](*sys.argv[2:])
