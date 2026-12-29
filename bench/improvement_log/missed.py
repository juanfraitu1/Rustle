#!/usr/bin/env python3
"""missed.py OUTDIR [CAT_DIR] [dev|test|all]   |   missed.py --selftest
The register of missed transcripts: every spliced chain another tool reports and Rustle's default run does not (each tool with its own multimapper switch).
OUTDIR/SET.missed.tsv.gz  one row per chain: cause in Rustle, reads, the tools that report it, right by the reference (RefSeq, GENCODE or the planted truth), right by CAT
OUTDIR/MISSED.all.txt etc.  per cause: how many are right, against what Rustle reports, and the groups of reads x share that are right at least as often as Rustle's own"""
import collections, csv, glob, gzip, multiprocessing as mp, os, sys
O = ('StringTie.primary', 'FLAIR.secondary', 'IsoQuant.secondary')
SPLIT = dict(dev='A119b OR6737 PTR_mm PPA_PR00251_fib_mm PAB_AG06213_fib_mm heart wtc1 sim_HSA sim_GGO dme mmu'.split(),
             test='HG002_kinnex.t2t GGO_KB3781_fib_mm PTR_AG18354_lcl_mm PPA_mm PPY_mm PPY_AG05252_fib_mm PAB_mm es h1_1 de1 sim_PTR sim_PPA sim_PPY sim_PAB dre sce'.split())
SPECIES = dict(A119b='HSA', HG002='HSA', OR6737='GGO')
READS = ((0, 0), (1, 1), (2, 2), (3, 4), (5, 9), (10, 49), (50, 10 ** 9)); SHARE = (0, .02, .05, .1, .3, .6, 9)
Counter = collections.Counter
def band(e, w):
    """(reads group, share group) of a chain with e exact primary reads whose least covered intron has w reads"""
    s = e / max(e, w, 1); return next(i for i, (a, b) in enumerate(READS) if a <= e <= b), next(i for i in range(6) if SHARE[i] <= s < SHARE[i + 1])
def cat(p):
    X = collections.defaultdict(list)
    for l in open(p):
        f = l.split('\t')
        if f[2] == 'exon': X[f[0], f[6], f[8].split('transcript_id "')[1].split('"')[0]].append((int(f[3]), int(f[4])))
    return {(c, s, ','.join(f'{a[1]}-{b[0] - 1}' for a, b in zip(e, e[1:]))) for (c, s, _), v in X.items() for e in [sorted(v)] if len(e) > 1}
def one(a):
    d, s, cd = a; sp = SPECIES.get(s.split('_')[0], s[:3]); p = f'{cd}/{sp}.gtf'; K = cat(p) if cd and not s.startswith('sim') and os.path.exists(p) else None
    n = Counter(); out = []
    for r in csv.DictReader(gzip.open(f'{d}/{s}.chains.tsv.gz', 'rt'), delimiter='\t'):
        ref = r['class'] in ('true', 'annotated_not_simulated'); c = K is not None and (r['contig'], r['strand'], r['introns']) in K
        q = [x.split('.')[0] for x in O if r[x] == '1']
        for t in q: n['tool', t, ref, c] += 1
        if r['Rustle.secondary'] == '1': n['Rustle', ref, c] += 1; continue
        if not q: continue
        w = r['Rustle_why.secondary']; e = int(r['exact_primary']); b = band(e, int(r['reads_of_weakest_intron']))
        n['missed', w, len(q), ref, c] += 1; n.update(('by', t, w, ref, c) for t in q); n[('cell', w, *b, ref, c)] += 1
        if ref and 'Rustle.annotation' in r: n['guided', w, r['Rustle.annotation']] += 1
        if ref and e >= 10 and b[1] >= 4 and len(q) > 1: n['strong', w] += 1
        out.append('\t'.join([s, r['contig'], r['strand'], r['introns'], r['gene'], r['class'], '1' if ref else '0', '-' if K is None else str(int(c)), w, str(e), r['exact_secondary'], r['reads_of_weakest_intron'], '+'.join(q)]) + '\n')
    with gzip.open(f'{d}/{s}.missed.tsv.gz', 'wt', 4) as o: o.writelines(out)
    return s, n, K is not None
def tally(n, *k):
    """(all, right by the reference, right by CAT)"""
    v = [(x[len(k):], y) for x, y in n.items() if x[:len(k)] == k and len(x) == len(k) + 2]; return sum(y for _, y in v), sum(y for x, y in v if x[0]), sum(y for x, y in v if x[1])
sh = lambda a, b: a / b if b else 0
def main(d, cd, part):
    S = [s for s in (SPLIT['dev'] + SPLIT['test'] if part == 'all' else SPLIT[part]) if os.path.exists(f'{d}/{s}.chains.tsv.gz')]
    with mp.Pool(min(len(S), 16)) as P: R = {s: (n, c) for s, n, c in P.imap_unordered(one, [(d, s, cd) for s in S], 1)}
    with open(f'{d}/MISSED.{part}.txt', 'w') as o:
        p = lambda *a: print(*a, file=o); own = {s: tally(R[s][0], 'Rustle') for s in S}; N = {s: R[s][0] for s in S}
        p('datasets', len(S), *S); p('\n## share right of what each tool reports: by the reference / by CAT (- = no CAT annotation)'); p('set'.ljust(22), *(t.rjust(15) for t in ('Rustle', 'StringTie', 'FLAIR', 'IsoQuant')), 'missed'.rjust(9), 'right'.rjust(7))
        for s in S:
            f = lambda t: f'{sh(t[1], t[0]):.3f} / ' + (f'{sh(t[2], t[0]):.3f}' if R[s][1] else '-'); m = [sum(v for k, v in N[s].items() if k[0] == 'missed' and (i or k[3])) for i in (1, 0)]
            p(s.ljust(22), *(f(t).rjust(15) for t in (own[s], *(tally(N[s], 'tool', x) for x in ('StringTie', 'FLAIR', 'IsoQuant')))), str(m[0]).rjust(9), str(m[1]).rjust(7))
        def better(s, t): return t[0] > 0 and sh(t[1], t[0]) >= sh(own[s][1], own[s][0]) and (not R[s][1] or sh(t[2], t[0]) >= sh(own[s][2], own[s][0]))
        def line(name, get):
            T = {s: get(N[s]) for s in S}; U = [s for s in S if T[s][0] >= 20]; a = [sum(T[s][i] for s in S) for i in range(2)]
            r = [sh(T[s][1], T[s][0]) / sh(own[s][1], own[s][0]) for s in U]; return [name, a[0], a[1], f'{sh(a[1], a[0]):.3f}', f'{sorted(r)[len(r) // 2]:.2f}' if r else '-', f'{sum(better(s, T[s]) for s in U)} of {len(U)}'], (sum(better(s, T[s]) for s in U), len(U))
        def table(t, B):
            p(f'\n## {t}'); H = ['group', 'missed', 'right', 'share', 'v Rustle', 'as good in']; w = [max(len(str(x[i])) for x in [H, *B]) for i in range(6)] if B else [0] * 6
            for x in [H, *B]: p('  '.join(str(y).ljust(w[i]) if not i else str(y).rjust(w[i]) for i, y in enumerate(x)))
        W = [w for w, _ in sum((Counter({k[1]: v for k, v in N[s].items() if k[0] == 'missed' and k[3]}) for s in S), Counter()).most_common()]
        table('missed, by cause ("v Rustle" = median over the datasets of share right / share right of what Rustle reports; "as good in" = datasets with 20+ such chains where both annotations say at least as good)', [line(w, lambda n: tuple(map(sum, zip(*(tally(n, 'missed', w, q) for q in (1, 2, 3))))))[0] for w in W])
        table('missed, by cause and number of other tools that report it', [line(f'{w} / {q}', lambda n: tally(n, 'missed', w, q))[0] for w in W for q in (1, 2, 3)])
        table('missed, by the tool that reports it and cause', [line(f'{t} / {w}', lambda n: tally(n, 'by', t, w))[0] for t in ('IsoQuant', 'StringTie', 'FLAIR') for w in W])
        p('\n## right ones that Rustle finds when it is given the annotation (part of it is held back: 11 of 16 transcripts shown), and strong misses: right, 10+ exact reads, 0.3+ of the least covered intron, 2+ other tools')
        for w in W: g, m = (sum(N[s]['guided', w, x] for s in S) for x in '10'); p(w.ljust(24), f'{g:7} of {g + m:7}', f'{sh(g, g + m):.2f}   strong', sum(N[s]['strong', w] for s in S))
        B = []
        for w in W:
            for i in range(len(READS)):
                for j in range(6):
                    x, (g, u) = line(f'{w} / reads {READS[i][0]}-{READS[i][1] if READS[i][1] < 1e6 else ""} / share {SHARE[j]}-{SHARE[j + 1] if j < 5 else 1}', lambda n: tally(n, 'cell', w, i, j))
                    if u >= 3 and g >= .7 * u: B.append(x)
        table('groups by exact reads and share of the least covered intron that are as good as Rustle in 7 of 10 datasets or more (3 datasets at least)', B)
if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert band(0, 5) == (0, 0) and band(3, 10) == (3, 4) and band(50, 40) == (6, 5) and tally(Counter({('a', True, False): 2, ('a', False, True): 1, ('b', True, True): 5}), 'a') == (3, 2, 1); print('ok')
    elif len(sys.argv) > 1: main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else '', sys.argv[3] if len(sys.argv) > 3 else 'all')
    else: sys.exit(__doc__)
