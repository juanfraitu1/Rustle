"""junc.py : part 3 of PLAN.txt -> junc.json.  junc.py selftest"""
import sys, os, json, collections, math
U = '/anvme/workspace/v138da13-rustle/pages_runs/usage'; sys.path.insert(0, U + '/jobs'); import st; from score import rows, num, introns
N = '/anvme/workspace/v138da13-rustle/pages_runs/usage2'; READ = {'default': 'usage_empirical_FDR', 'plain FDR': 'usage_FDR', 'rMATS model': 'fdr_rmats'}
def sites(kind, r):
    """event -> [(side, position, intron of form 1, intron of form 2)]; side L = the introns share their start, R = their end (exon end, next exon start - 1)"""
    i = lambda k: int(r[k])
    if kind == 'SE': a, b, c, d = i('upstreamEE'), i('exonStart_0base'), i('exonEnd'), i('downstreamES'); return [('L', a, (a, b), (a, d)), ('R', d, (c, d), (a, d))]
    if kind == 'MXE':
        f = lambda x: ((i('upstreamEE'), i(x + 'ExonStart_0base')), (i(x + 'ExonEnd'), i('downstreamES'))); p, q = (f('1st'), f('2nd')) if r['strand'] == '+' else (f('2nd'), f('1st'))
        return [('L', p[0][0], p[0], q[0]), ('R', p[1][1], p[1], q[1])]
    ls, le, ss, se, fs, fe = (i(k) for k in ('longExonStart_0base', 'longExonEnd', 'shortES', 'shortEE', 'flankingES', 'flankingEE'))
    return [('R', fs, (le, fs), (se, fs))] if fs >= le else [('L', fe, (fe, ls), (fe, ss))]
def short():
    S = {}
    for k in ('SE', 'A5SS', 'A3SS', 'MXE'):
        for r in rows(f'{U}/sr/rmats/{k}.MATS.JC.txt'):
            if r['IncLevelDifference'] == 'NA': continue
            cov = min(sum(x) for z in '12' for x in zip(*(map(int, r[f'{y}JC_SAMPLE_{z}'].split(',')) for y in 'IS')))
            for side, pos, f1, f2 in sites(k, r): S.setdefault((r['chr'], r['strand'], side, pos), []).append((cov, num(r['FDR']), num(r['IncLevelDifference']), f1, f2, k))
    return S
def units(path): return [dict(c=r['chrom'], s=r['strand'], i=(int(r['start']), int(r['end'])), side='L' if (r['anchor'] == 'donor') == (r['strand'] == '+') else 'R', gene=r['gene_id'], d=num(r['psi_diff']), n=sum(int(x) for k in ('inc_a', 'inc_b') for x in r[k].split(',')), **{k: num(r[c]) for k, c in READ.items()}) for r in rows(path)]
def offset(T, gtf):
    I = {(m[0], m[1], x) for m in st.models(gtf).values() for x in introns(m[3])}; best = max(((sum((t['c'], t['s'], (t['i'][0] + a, t['i'][1] + b)) in I for t in T) / len(T), a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)))
    assert best[0] > .5, best; print('introns of the units found in the assembly', best); return best[1:]
sig = lambda t, k: t[k] <= .05 and abs(t['d']) >= .1
def compare(T, S, off):
    by = collections.defaultdict(dict)
    for t in T: x = (t['i'][0] + off[0], t['i'][1] + off[1]); by[t['c'], t['s'], t['side'], x[0] if t['side'] == 'L' else x[1]][x] = t
    P = []
    for site, V in by.items():
        E = [e for e in S.get(site, []) if e[3] in V or e[4] in V]
        if not E: continue
        cov, q, d, f1, f2, k = max(E, key=lambda e: (e[0], e[3], e[4])); u, g = max(((V[f], g) for f, g in ((f1, 1), (f2, -1)) if f in V), key=lambda x: x[0]['n']); P.append((u, g * u['d'], q <= .05 and abs(d) >= .1, d, k))
    out = dict(sites=len(by), matched=len(P), changed=sum(p[2] for p in P)); xy = [(p[1], p[3]) for p in P if p[2]]
    mx, my = (sum(v[i] for v in xy) / max(1, len(xy)) for i in (0, 1)); out['r'] = sum((x - mx) * (y - my) for x, y in xy) / math.sqrt(sum((x - mx) ** 2 for x, _ in xy) * sum((y - my) ** 2 for _, y in xy)) if len(xy) > 2 else None
    out['points'] = [[round(x, 3), round(y, 3)] for x, y in xy]; out['same_any'] = sum(x * y > 0 for x, y in xy)
    for k in READ:
        c = [p for p in P if sig(p[0], k)]; b = [p for p in c if p[2]]
        out[k] = dict(units=sum(sig(t, k) for t in T), genes=len({t['gene'] for t in T if sig(t, k)}), called_matched=len(c), both=len(b), same=sum(p[1] * p[3] > 0 for p in b), by_type=collections.Counter(p[4] for p in b))
    return out
def selftest():
    r = dict(strand='-', upstreamEE='100', exonStart_0base='200', exonEnd='250', downstreamES='300'); assert sites('SE', r) == [('L', 100, (100, 200), (100, 300)), ('R', 300, (250, 300), (100, 300))]
    u = lambda i, side, d, n: dict(c='c', s='+', i=i, side=side, gene='g', d=d, n=n, **{k: .01 for k in READ}); S = {('c', '+', 'L', 100): [(9, .01, .3, (100, 200), (100, 300), 'SE'), (5, .01, -.3, (100, 200), (100, 300), 'SE')]}
    o = compare([u((100, 200), 'L', .2, 5), u((100, 300), 'L', -.2, 50)], S, (0, 0)); assert (o['matched'], o['default']['both'], o['default']['same']) == (1, 1, 1), o
    o = compare([u((100, 300), 'L', .2, 50)], S, (0, 0)); assert (o['default']['both'], o['default']['same']) == (1, 0); assert compare([u((100, 300), 'R', .2, 50)], S, (0, 0))['matched'] == 0; print('ok')
if __name__ == '__main__':
    if sys.argv[1:] == ['selftest']: selftest(); sys.exit()
    T = units(N + '/real/h1de/junctions.B_vs_A.tsv'); off = offset(T, N + '/real/x.final.gtf'); out = dict(h1de=dict(tested=len(T), genes_tested=len({t['gene'] for t in T}), **compare(T, short(), off)), splits={})
    for c in ('wtc', 'h1', 'de'):
        for k in '123': V = units(f'{N}/real/{c}.{k}/junctions.B_vs_A.tsv'); out['splits'][f'{c}.{k}'] = dict(tested=len(V), genes_tested=len({t['gene'] for t in V}), **{q: [sum(sig(t, q) for t in V), len({t['gene'] for t in V if sig(t, q)})] for q in READ})
    json.dump(out, open(N + '/junc.json', 'w'), indent=1); h = out['h1de']; print({k: v for k, v in h.items() if k != 'points'}); [print(k, v) for k, v in out['splits'].items()]
