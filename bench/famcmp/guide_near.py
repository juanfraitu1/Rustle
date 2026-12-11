#!/usr/bin/env python3
"""Guided mode: what do the reads at a guide chain look like when no read carries the chain exactly? (description, step 0 of the
row that follows 2327; docs/PREREG_guided_near_2026-12-10.md)

  guide_near.py collect BAM GUIDE_GTF HAVE_GTF OUT_TSV
      targets = multi-exon guide chains that HAVE_GTF (today's guided product) lacks. One pass over the primary alignments;
      per target the number of reads in each class below.
  guide_near.py junc BAM GUIDE_GTF OUT_TSV
      primary reads per guide intron (exact junction)
  guide_near.py score SET_DIR JUNC_TSV [--decoy] [NAME=PRODUCT_GTF[,PRODUCT_WITH_DECOY_GUIDE_GTF] ...]
      the registered arms of row 2328 against StringTie -G on guide chains without a full-chain read; NAME=...: a guided
      product of the binary scored as one more arm (row 2333)
  guide_near.py table OUT_TSV STRINGTIE_G_GTF [--truth TRUTH_GTF | --confirm FULL_SUPPORT_TSV SAMPLE_COLLECT_TSV]
      targets by their best class: how many, how many StringTie -G emits, share correct

A read intron MATCHES a guide intron when both ends lie within W bases (W = 10, the window of the junction snap); exact = 0.
Class of a (read, target) pair, read chain R, target chain G:
  FE  R = G exactly                       FW  R = G up to W (FW4: every offset <= 4)
  PE  R = a contiguous run of G exactly, read ends stay out of G's neighbouring introns (the `fits` of row 2327)
  PW  the same up to W
  SUP every intron of G matched, R has more introns outside G's span (G is a part of what the read shows)
  D1  all introns of G but at most one matched, at most one intron of R inside G's span unmatched (one event apart)
  O   anything else that shares an intron
Suffix x: R is an exact contiguous run of ANOTHER chain of the guide or of HAVE_GTF (the read has a home); n: it is not.
"""
import sys, re, gzip, bisect, collections
W = 10; TOL = 10
CL = ['FE', 'PE', 'FW4n', 'FWn', 'PWn', 'FW4x', 'FWx', 'PWx', 'SUPn', 'SUPx', 'D1n', 'D1x', 'O']   # also the priority of `table`
op = lambda p: gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
chain = lambda e: tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1))   # introns 0-based half-open
def load(path):
    T = {}
    for l in op(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        T.setdefault(re.search(r'transcript_id "([^"]*)"', f[8]).group(1), (f[0], f[6], []))[2].append((int(f[3]), int(f[4])))
    for v in T.values(): v[2].sort()
    return T
cs = lambda T: {(c, s, chain(e)) for c, s, e in T.values() if len(e) > 1}
def pair(R, G, m):
    """m: index in R -> (index in G, largest end offset). Returns (class without suffix, first matched G index, last) or None."""
    js = [m[i][0] for i in sorted(m)]
    if any(a >= b for a, b in zip(js, js[1:])): return 'O', js[0], js[-1]
    g0, g1 = G[0][0], G[-1][1]; ex = out = 0
    for i, (a, b) in enumerate(R):
        if i in m: continue
        if b <= g0 or a >= g1: out += 1
        else: ex += 1
    nm = len(js); inner = js[-1] - js[0] + 1 - nm; off = max(v[1] for v in m.values())
    if ex == 0 and inner == 0 and out == 0:
        if nm == len(G): return ('FE' if off == 0 else 'FW4' if off <= 4 else 'FW'), js[0], js[-1]
        return ('PE' if off == 0 else 'PW'), js[0], js[-1]
    if nm == len(G) and ex == 0: return 'SUP', js[0], js[-1]
    if nm >= len(G) - 1 and ex <= 1: return 'D1', js[0], js[-1]
    return 'O', js[0], js[-1]
# self-check on a toy target (runs at every start)
_G = ((10, 20), (30, 40), (50, 60))
assert pair(_G, _G, {0: (0, 0), 1: (1, 0), 2: (2, 0)})[0] == 'FE' and pair(_G, _G, {0: (0, 3), 1: (1, 0), 2: (2, 0)})[0] == 'FW4'
assert pair(_G[1:], _G, {0: (1, 0), 1: (2, 7)})[0] == 'PW' and pair(_G + ((70, 80),), _G, {0: (0, 0), 1: (1, 0), 2: (2, 0)})[0] == 'SUP'
assert pair(((10, 20), (30, 45), (50, 60)), _G, {0: (0, 0), 2: (2, 0)})[0] == 'D1' and pair(((10, 20), (50, 60)), _G, {0: (0, 0), 1: (2, 0)})[0] == 'D1'
assert pair(((10, 20), (22, 25), (26, 28), (30, 40)), _G, {0: (0, 0), 3: (1, 0)})[0] == 'O'

mode = sys.argv[1]
if mode == 'collect':
    import pysam
    gui = cs(load(sys.argv[3])); have = cs(load(sys.argv[4]))
    T = sorted(k for k in gui if k not in have); allp = sorted(gui | have)
    near = collections.defaultdict(list)          # contig -> sorted (intron start, intron end, target, index)
    for p, (c, s, g) in enumerate(T):
        for j, (a, b) in enumerate(g): near[c].append((a, b, p, j))
    for v in near.values(): v.sort()
    by = collections.defaultdict(list)            # exact home of a read: (contig, intron) -> (chain id, index) over guide + have
    for q, (c, s, g) in enumerate(allp):
        for j, i in enumerate(g): by[(c, i)].append((q, j))
    cnt = [collections.Counter() for _ in T]; cache = {}; n = 0
    for a in pysam.AlignmentFile(sys.argv[2], threads=4):
        if a.is_unmapped or a.is_supplementary or a.is_secondary or 'N' not in a.cigarstring: continue
        R = []; q = a.reference_start
        for o, m in a.cigartuples:
            if o == 3: R.append((q, q + m))
            if o in (0, 2, 3, 7, 8): q += m
        R = tuple(R); c = a.reference_name; key = (c, R); hit = cache.get(key)
        if hit is None:
            cand = collections.defaultdict(dict); v = near.get(c, ())
            for i, (x, y) in enumerate(R):
                k = bisect.bisect_left(v, (x - W, -1, -1, -1))
                while k < len(v) and v[k][0] <= x + W:
                    if abs(v[k][1] - y) <= W:
                        d = max(abs(v[k][0] - x), abs(v[k][1] - y)); old = cand[v[k][2]].get(i)
                        if old is None or d < old[1]: cand[v[k][2]][i] = (v[k][3], d)
                    k += 1
            homes = {allp[h][2] for h, j in by.get((c, R[0]), ()) if allp[h][2][j:j + len(R)] == R} if cand else set()
            hit = []
            for p, m in cand.items():
                G = T[p][2]; cl, j0, j1 = pair(R, G, m)
                lo = G[j0 - 1][1] if j0 else -10**12; hi = G[j1 + 1][0] if j1 + 1 < len(G) else 10**12
                hit.append((p, cl, lo, hi, 'x' if homes - {G} else 'n'))
            cache[key] = hit = tuple(hit)
        for p, cl, lo, hi, sfx in hit:
            if cl in ('PE', 'PW') and not (a.reference_start >= lo - TOL and q <= hi + TOL): cl = 'O'
            cnt[p][cl if cl in ('FE', 'PE', 'O') else cl + sfx] += 1
        n += bool(hit)
    with open(sys.argv[5] + '.tmp', 'w') as w:
        w.write(f'#targets {len(T)} of {len(gui)} guide chains; primary reads sharing an intron (within {W}) with a target {n}; classes ' + ' '.join(CL) + '\n')
        for p, (c, s, g) in enumerate(T):
            w.write(f"{c}\t{s}\t{','.join(f'{a}-{b}' for a, b in g)}\t" + '\t'.join(str(cnt[p][k]) for k in CL) + '\n')
    import os; os.replace(sys.argv[5] + '.tmp', sys.argv[5]); print(open(sys.argv[5]).readline().strip(), file=sys.stderr)
elif mode == 'junc':   # guide_near.py junc BAM GUIDE_GTF OUT_TSV: primary reads per guide intron (exact), introns with none are left out
    import pysam
    J = {(c, i): 0 for c, s, g in cs(load(sys.argv[3])) for i in g}
    for a in pysam.AlignmentFile(sys.argv[2], threads=4):
        if a.is_unmapped or a.is_supplementary or a.is_secondary or 'N' not in a.cigarstring: continue
        q = a.reference_start; c = a.reference_name
        for o, m in a.cigartuples:
            if o == 3 and (c, (q, q + m)) in J: J[(c, (q, q + m))] += 1
            if o in (0, 2, 3, 7, 8): q += m
    with open(sys.argv[4] + '.tmp', 'w') as w:
        for (c, (x, y)), n in sorted(J.items()):
            if n: w.write(f'{c}\t{x}\t{y}\t{n}\n')
    import os; os.replace(sys.argv[4] + '.tmp', sys.argv[4]); print(f'guide introns {len(J)}, with a primary read {sum(1 for n in J.values() if n)}', file=sys.stderr)
elif mode == 'score':
    # guide_near.py score SET_DIR JUNC_TSV [--decoy]   SET_DIR: collect.a6.tsv (guide_graph.py collect with the assembly), base/x.guided.gtf,
    # st_gd.gtf, truth.arg; --decoy: collect.a6.decoy.tsv with the same JUNC_TSV (made from the decoy guide, which holds the guide)
    D = sys.argv[2].rstrip('/') + '/'; J = {}
    for l in open(sys.argv[3]):
        c, x, y, n = l.split('\t'); J[(c, int(x), int(y))] = int(n)
    def feats(tsv, skip, d=0):   # guide chain -> features, for guide chains outside `skip` and without a full-chain primary read
        P = {}; nfit = collections.Counter(); nuq = collections.Counter(); samp = {}
        for l in open(tsv):
            f = l.rstrip('\n').split('\t')
            if f[0] == 'P': P[int(f[1])] = ((f[2], f[3], tuple(tuple(map(int, x.split('-'))) for x in f[4].split(','))), int(f[5]), f[9] == '1', f[11] == '1')
            elif f[0] == 'C':
                ps = f[1].split(',')
                for q in ps: nfit[int(q)] += int(f[2])
                if len(ps) == 1: nuq[int(ps[0])] += int(f[2])
        G = {}
        for q, (k, full, dec, extra) in P.items():
            samp[(k[0], k[2])] = full
            if extra or full or k in skip: continue
            js = [J.get((k[0], a, b), 0) for a, b in k[2]]
            G[k] = dict(jmin=min(js), fit=nfit[q], uq=nuq[q], dec=dec, k=k, d=d)
        return G, samp
    base = cs(load(D + 'base/x.guided.gtf')); st = cs(load(D + 'st_gd.gtf')); G, samp = feats(D + 'collect.a6.tsv', base)
    targ = open(D + 'truth.arg').read().split(); sim = targ[0] == '--truth'
    if sim: truth = cs(load(targ[1]))
    else:
        truth = set()
        for l in open(targ[1]):
            c, ch, pr, se = l.rstrip('\n').split('\t'); k = (c, tuple(tuple(map(int, x.split('-'))) for x in ch.split(',')))
            if int(pr) - samp.get(k, 0) >= 1: truth |= {(c, s, k[1]) for s in '+-'}
    ARMS = [('U   reads that fit it alone (RUSTLE_GUIDE_PARTIAL, row 2327)', lambda v: v['uq'] >= 1),
            ('J   every intron seen + a fitting read', lambda v: v['jmin'] >= 1 and v['fit'] >= 1),
            ('J+U (frozen arm)', lambda v: v['uq'] >= 1 or (v['jmin'] >= 1 and v['fit'] >= 1)),
            ('J2+U every intron in >= 2 reads', lambda v: v['uq'] >= 1 or (v['jmin'] >= 2 and v['fit'] >= 1)),
            ('J0+U every intron seen, no fitting read needed', lambda v: v['uq'] >= 1 or v['jmin'] >= 1)]
    GD = feats(D + 'collect.a6.decoy.tsv', base, 1)[0] if '--decoy' in sys.argv else None
    for a in sys.argv[4:]:   # a product of the binary as an arm: its chains with the guide, and with the decoy guide
        if '=' in a:
            n, ps = a.split('=', 1); X = [cs(load(x)) for x in ps.split(',')]; assert len(X) == 2 or not GD, 'a decoy product is needed with --decoy'
            ARMS.append((n, lambda v, X=X: v['k'] in X[v['d']]))
    sx = {k for k in G if k in st}; sc = len(sx & truth); f3 = lambda a, b: '%.3f' % (a / b) if b else 'NA'
    print(f'# {D}: correct = {"in the answer key" if sim else "full-chain primary read in the reads held back"}; guide chains without a full-chain primary read, outside today\'s guided product: {len(G)}, correct {len(set(G) & truth)}')
    print(f'StringTie -G\tadded {len(sx)}\tcorrect {sc}\tshare {f3(sc, len(sx))}' + (f'\tall chains {len(st)}, correct {len(st & truth)}, precision {f3(len(st & truth), len(st))}' if sim else ''))
    if sim: print(f'base (today\'s guided product)\tall chains {len(base)}, correct {len(base & truth)}, precision {f3(len(base & truth), len(base))}')
    print('arm\tadded\tcorrect\tshare correct\tC: correct >= StringTie -G\'s\tP: share >= StringTie -G\'s - 0.03' + ('\tall chains\tall correct\tprecision' if sim else '') + ('\tdecoys added (of %d)' % sum(v['dec'] for v in GD.values()) if GD else ''))
    for n, f in ARMS:
        a = {k for k, v in G.items() if f(v)}; ok = len(a & truth); r = [n, len(a), ok, f3(ok, len(a)), 'holds' if ok >= sc else 'FAILS', 'holds' if a and ok / len(a) >= sc / max(1, len(sx)) - 0.03 else 'FAILS']
        if sim: S = base | a; r += [len(S), len(S & truth), f3(len(S & truth), len(S))]
        if GD: r.append(sum(v['dec'] and f(v) for v in GD.values()))
        print(*r, sep='\t')
elif mode == 'table':
    key = lambda f: (f[0], f[1], tuple(tuple(map(int, x.split('-'))) for x in f[2].split(',')))
    rows = [(key(f), list(map(int, f[3:]))) for f in (l.rstrip('\n').split('\t') for l in open(sys.argv[2]) if l[0] != '#')]
    st = cs(load(sys.argv[3])); truth = None; what = ''
    if '--truth' in sys.argv: truth = cs(load(sys.argv[sys.argv.index('--truth') + 1])); what = 'in the answer key'
    elif '--confirm' in sys.argv:
        i = sys.argv.index('--confirm'); truth = set(); samp = {}; what = 'full-chain primary read in the reads held back'
        for l in open(sys.argv[i + 2]):
            f = l.rstrip('\n').split('\t')
            if f[0] == 'P': samp[(f[2], tuple(tuple(map(int, x.split('-'))) for x in f[4].split(',')))] = int(f[5])
        for l in open(sys.argv[i + 1]):
            c, ch, pr, se = l.rstrip('\n').split('\t'); k = (c, tuple(tuple(map(int, x.split('-'))) for x in ch.split(',')))
            if int(pr) - samp.get(k, 0) >= 1: truth |= {(c, s, k[1]) for s in '+-'}
    T = collections.defaultdict(lambda: [0, 0, 0, 0])
    for k, v in rows:
        best = next((CL[i] for i in range(len(CL)) if v[i]), 'none')
        for b in (best, 'all'):
            t = T[b]; s = k in st; r = truth is not None and k in truth
            t[0] += 1; t[1] += r; t[2] += s; t[3] += s and r
    f3 = lambda a, b: '%.3f' % (a / b) if b and truth is not None else 'NA'
    print(f'# targets = guide chains today\'s guided product lacks; correct = {what or "not scored"}')
    print('best class\ttargets\tcorrect\tshare correct\tStringTie -G emits\tshare of class\tits correct share')
    for b in CL + ['none', 'all']:
        n, r, s, sr = T[b]
        if n: print(b, n, r if truth is not None else 'NA', f3(r, n), s, '%.3f' % (s / n), f3(sr, s), sep='\t')
