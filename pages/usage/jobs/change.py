"""change.py (after 5_test of testis and cells): true against measured change of isoform shares in the simulated reads, no test involved -> tables/change.json
Unit: a gene with a planted switch, its isoform (intron chain) with the largest true change, the same one for every tool. Share = reads of the chain / reads of the gene, per library; change = mean of B - mean of A.
Transcripts of one tool gene with the same chain are added up. A gene counts as not measured when the tool has no tested transcript with that chain.
Examples (rule set before looking), Rustle, 1 in 10 genes switching, both isoforms annotated and tested: per set the switched gene with the median error; and of the genes without a switch whose two main isoforms each hold 20 % or more
of the reads and that have 20 or more reads in every library, the one whose amount changes most."""
import collections, json, math, multiprocessing as mp, re, statistics, sys
import score, st
from score import N, TOOLS, introns, num, rows
GTF = '/anvme/workspace/v138da13-rustle/pages_runs_2026-12-29c/lrgasp/data/ref/v38.gtf'     # gene names of the cell-line set
L = ['A1', 'A2', 'A3', 'B1', 'B2', 'B3']; SETS = ['testis', 'cells']; DEALS = ['d10', 'd30']
diff = lambda u: sum(u[3:]) / 3 - sum(u[:3]) / 3
def shares(X):         # {gene: {chain: six counts}} -> the same with shares; genes without reads in a library are left out
    out = {}
    for g, C in X.items():
        tot = [sum(v) for v in zip(*C.values())]
        if min(tot) > 0: out[g] = {c: [a / b for a, b in zip(v, tot)] for c, v in C.items()}
    return out
def add(X, g, c, v): X[g][c] = [a + b for a, b in zip(X[g].get(c, [0] * 6), v)]
def pearson(v):
    a, b = (statistics.fmean(x) for x in zip(*v)); return sum((x - a) * (y - b) for x, y in v) / math.sqrt(sum((x - a) ** 2 for x, _ in v) * sum((y - b) ** 2 for _, y in v))
def truth(D, d):
    X = collections.defaultdict(dict); name = {}
    for t in rows(f'{D}/deal.{d}.tsv'):
        add(X, t['gene'], t['key'], [int(t[l]) for l in L]); name.setdefault((t['gene'], t['key']), t['transcript'])
    return X, name, {g['gene'] for g in rows(f'{D}/genes.{d}.tsv') if g['switch'] == '1'}
key = lambda m: m[0] + m[1] + ','.join(f'{a}-{b}' for a, b in introns(m[3]))
def measured(M, p):    # chain -> (shares, exons, tool gene); of several tool genes with the chain the one with most of its reads
    X = collections.defaultdict(dict); ex = {}
    for r in rows(p + '.table.tsv'):
        t = r['transcript_id']; v = [num(x) for k, x in r.items() if k not in ('transcript_id', 'gene_id')]; c = key(M[t]); add(X, r['gene_id'], c, v); ex.setdefault(c, (0, None)); ex[c] = max(ex[c], (sum(v), t))
    best = {}
    for g, C in shares(X).items():
        for c, u in C.items():
            n = sum(X[g][c])
            if c not in best or n > best[c][0]: best[c] = (n, u, g, [sum(v) for v in zip(*X[g].values())])
    return {c: dict(share=u, gene=g, total=tot, exons=M[ex[c][1]][3]) for c, (n, u, g, tot) in best.items()}
def job(a):
    s, tool = a; D = f'{N}/sets/{s}'; M = st.models(f'{D}/{tool}.gtf'); out, ex = {}, {}
    for d in DEALS:
        X, name, sw = truth(D, d); T = shares(X); m = measured(M, f'{D}/u.{d}/{tool}'); pts = []; cand = []; flat = []
        for g in sorted(sw & T.keys()):
            c = max(T[g], key=lambda c: (abs(diff(T[g][c])), c))
            if c in m: pts.append((diff(T[g][c]), diff(m[c]['share']))); cand.append((abs(pts[-1][0] - pts[-1][1]), g, c))
        e = [abs(a - b) for a, b in pts]
        out[d] = dict(switched=len(sw), measured=len(pts), same_direction=sum(a * b > 0 for a, b in pts), median_error=statistics.median(e), within_10=sum(x <= .1 for x in e), r=pearson(pts), points=[[round(a, 3), round(b, 3)] for a, b in pts])
        if tool != 'rustle' or d != 'd10': continue
        def show(g, two): return dict(gene=g, set=s, strand=M_strand(two[0]), true_total=[sum(v) for v in zip(*X[g].values())], total=m[two[0]]['total'], isoforms=[dict(annotated=name[g, c], exons=m[c]['exons'], true=T[g][c], share=m[c]['share']) for c in two])
        M_strand = lambda c: next(x for i, x in enumerate(c) if x in '+-' and c[i + 1:i + 2].isdigit())
        ann = lambda g, c: c in m and c != 'mono' and not name[g, c].startswith(('novel', 'un'))
        ok = []
        for err, g, c in cand:
            o = max((k for k in T[g] if diff(T[g][k]) * diff(T[g][c]) < 0), key=lambda k: abs(diff(T[g][k])), default=None)
            if o and ann(g, c) and ann(g, o) and m[c]['gene'] == m[o]['gene']: ok.append((err, g, c, o))
        ok.sort(); err, g, c, o = ok[len(ok) // 2]; ex['switch'] = dict(show(g, [c, o]), kind='switch', of=len(ok), error=err)
        for g in T.keys() - sw:
            two = sorted(X[g], key=lambda c: (-sum(X[g][c]), c))[:2]; tot = [sum(v) for v in zip(*X[g].values())]
            if len(two) == 2 and min(tot) >= 20 and all(sum(X[g][c]) >= .2 * sum(tot) and ann(g, c) for c in two) and m[two[0]]['gene'] == m[two[1]]['gene']: flat.append((abs(math.log2(sum(tot[3:]) / sum(tot[:3]))), g, two))
        fc, g, two = max(flat); ex['amount'] = dict(show(g, two), kind='amount', of=len(flat), log2=fc)
    return s, tool, out, ex
def selftest():
    X = collections.defaultdict(dict); add(X, 'g', 'c', [1] * 6); add(X, 'g', 'c', [1] * 6); add(X, 'g', 'k', [6, 6, 6, 2, 2, 2]); S = shares(X)['g']
    assert S['c'] == [.25] * 3 + [.5] * 3 and diff(S['c']) == .25 and abs(diff(S['k']) + .25) < 1e-9; assert key(['c1', '+', 'x', [(1, 10), (21, 30)]]) == 'c1+10-20'; print('ok')
if __name__ == '__main__':
    selftest()
    if sys.argv[1:] == ['selftest']: sys.exit()
    with mp.Pool(8) as p: R = p.map(job, [(s, t) for s in SETS for t in TOOLS], 1)
    out = {s: {d: {t: next(r[2][d] for r in R if r[:2] == (s, t)) for t in TOOLS} for d in DEALS} for s in SETS}; X = {r[0]: r[3] for r in R if r[1] == 'rustle'}
    for s in SETS:
        for d in DEALS:
            for t, v in out[s][d].items(): print(s, d, t, {k: round(x, 3) for k, x in v.items() if k != 'points'})
    for s in SETS:
        for x in X[s].values(): print(s, x['kind'], x['gene'], 'of', x['of'], x['total'], x['true_total'], [(i['annotated'], [round(v, 2) for v in i['true']], [round(v, 2) for v in i['share']]) for i in x['isoforms']])
    E = [X['testis']['switch'], X['cells']['switch'], X['testis']['amount']]
    for e in E:
        if e['gene'].startswith('ENSG'): e['gene'] = next(re.search('gene_name "([^"]+)', l)[1] for l in open(GTF) if e['gene'] in l)
        e['gene'] = e['gene'].replace('gene-', '')
        for i in e['isoforms']: i['annotated'] = i['annotated'].replace('rna-', '')
    score.dump('change', dict(sets=out, examples=E))
