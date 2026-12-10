#!/usr/bin/env python3
"""PREREG r2327 (docs/PREREG_guided_graph_2026-12-10.md): guided mode, read support on the guide's own paths. Prototype.

  guide_graph.py collect BAM GUIDE_GTF OUT_TSV [ASSEMBLY_GTF]
      one pass: per guide path its full-chain counts and covered introns, per set of paths the reads that fit exactly that set
      ASSEMBLY_GTF (Amendment 2): its chains that are no guide chain and that the guide does not explain are paths too (last column 1)
  guide_graph.py score COLLECT_TSV BASE_GUIDED_GTF FINAL_GTF STRINGTIE_G_GTF (--truth TRUTH_GTF | --confirm FULL_SUPPORT_TSV) [--decoy DECOY_COLLECT_TSV]
      the arms A1-A5 and E against today's guided product; correct = in TRUTH_GTF, or (real reads) confirmed by the reads held back

Path = a distinct (contig, strand, intron chain) of the guide. A spliced alignment FITS a path when its chain is a contiguous
run of the path and no read end runs more than TOL bases into the path's neighbouring intron (Amendment 1: TOL = 10).
Kinds of alignment: P primary; T secondary with ms >= the read's primary ms; N secondary within 3 ms below it.
"""
import sys, re, gzip, heapq, collections
TOL = 10
op = lambda p: gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
chain = lambda e: tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1))   # introns 0-based half-open, as guide_proto.py
def load(path):   # transcript -> (contig, strand, sorted exons, attributes of its first exon line)
    T = {}
    for l in op(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        T.setdefault(re.search(r'transcript_id "([^"]*)"', f[8]).group(1), (f[0], f[6], [], f[8]))[2].append((int(f[3]), int(f[4])))
    for v in T.values(): v[2].sort()
    return T
cs = lambda T: {(c, s, chain(e)) for c, s, e, a in T.values() if len(e) > 1}
def explainer(gui):   # is a chain a contiguous run or an ordered subset of a guide chain (rule G1d: fragment / retained)?
    by = collections.defaultdict(list)
    for c, s, g in gui:
        for i in g: by[(c, s, i)].append(g)
    def explained(k):
        c, s, ch = k
        if any((c, s, i) not in by for i in ch): return False
        for g in by[(c, s, ch[0])]:
            it = iter(g)
            if all(i in it for i in ch): return True
        return False
    return explained
def fit(cands, start, end):   # cands: (path, lowest start allowed, highest end allowed, full chain?) of one read chain
    return tuple(p for p, lo, hi, full in cands if start >= lo - TOL and end <= hi + TOL)
def parsimony(classes, kept, nint, K):
    """Greedy cover: classes = [(paths, reads)] fitting no kept path; add the path fitting the most reads while that is >= K."""
    un = [(f, n) for f, n in classes if n and not any(p in kept for p in f)]
    cnt = collections.Counter(); mem = collections.defaultdict(list)
    for i, (f, n) in enumerate(un):
        for p in f: cnt[p] += n; mem[p].append(i)
    alive = [True] * len(un); added = []; heap = [(-c, nint[p], p) for p, c in cnt.items() if c >= K]; heapq.heapify(heap)
    while heap:
        c, _, p = heapq.heappop(heap)
        if -c != cnt[p]:
            if cnt[p] >= K: heapq.heappush(heap, (-cnt[p], nint[p], p))
            continue
        added.append(p)
        for i in mem[p]:
            if alive[i]:
                alive[i] = False
                for q in un[i][0]: cnt[q] -= un[i][1]
    return added
# self-check: fit and the greedy cover on a three-path toy (run at every start; it is the unit test of the prototype)
_c = [(0, 100, 10**9, False), (1, 60, 10**9, False)]
_e = explainer({('c', '+', ((1, 2), (3, 4), (5, 6)))})
assert _e(('c', '+', ((1, 2), (5, 6)))) and _e(('c', '+', ((3, 4),))) and not _e(('c', '+', ((1, 2), (7, 8)))) and not _e(('c', '-', ((1, 2),)))
assert fit(_c, 95, 500) == (0, 1) and fit(_c, 80, 500) == (1,) and fit(_c, 40, 500) == ()
assert parsimony([((0, 1), 5), ((1, 2), 4), ((2,), 1), ((3,), 9)], {3}, {0: 2, 1: 2, 2: 2, 3: 2}, 2) == [1]
assert parsimony([((0, 1), 5), ((1, 2), 4), ((2,), 1)], set(), {0: 2, 1: 2, 2: 2}, 6) == [1]

mode = sys.argv[1]
if mode == 'collect':
    import pysam
    G = load(sys.argv[3]); ids = {}; dec = {}
    for t, (c, s, e, a) in sorted(G.items()):
        if len(e) > 1:
            k = (c, s, chain(e)); ids.setdefault(k, len(ids)); dec[ids[k]] = dec.get(ids[k], True) and t.startswith('DECOY_')
    nG = len(ids)
    if len(sys.argv) > 5:
        ex = explainer(set(ids))
        for k in sorted(cs(load(sys.argv[5]))):
            if k not in ids and not ex(k): ids[k] = len(ids); dec[ids[k]] = False
    P = sorted(ids, key=ids.get); by = collections.defaultdict(list)
    for p, (c, s, g) in enumerate(P):
        for j, i in enumerate(g): by[(c, i)].append((p, j))
    full = [[0, 0, 0] for _ in P]; cov = [0] * len(P); cls = collections.defaultdict(lambda: [0, 0, 0]); cache = {}
    pms = {}; stash = []; n = 0
    for a in pysam.AlignmentFile(sys.argv[2], threads=4):
        if a.is_unmapped or a.is_supplementary: continue
        if not a.is_secondary and a.mapping_quality < 20 and a.has_tag('ms'): pms[hash(a.query_name)] = a.get_tag('ms')   # only a low-quality primary can have a rival within 3 ms
        if 'N' not in a.cigarstring: continue
        ch = []; q = a.reference_start
        for o, m in a.cigartuples:
            if o == 3: ch.append((q, q + m))
            if o in (0, 2, 3, 7, 8): q += m
        ch = tuple(ch); c = a.reference_name; key = (c, ch); cands = cache.get(key)
        if cands is None:
            cands = []
            for p, j in by.get((c, ch[0]), ()):
                g = P[p][2]
                if g[j:j + len(ch)] == ch: cands.append((p, g[j - 1][1] if j else -10**12, g[j + len(ch)][0] if j + len(ch) < len(g) else 10**12, len(ch) == len(g)))
            cache[key] = cands = tuple(cands)
        if not cands: continue
        f = fit(cands, a.reference_start, q)
        if not f: continue
        fl = tuple(p for p, lo, hi, fu in cands if fu and p in f)
        if a.is_secondary:
            if a.has_tag('ms'): stash.append((hash(a.query_name), a.get_tag('ms'), f, fl))
            continue
        n += 1; cls[f][0] += 1
        for p in fl: full[p][0] += 1
        for p, lo, hi, fu in cands:   # introns of each fitted path that this read spans
            if p in f:
                j = P[p][2].index(ch[0]); cov[p] |= ((1 << len(ch)) - 1) << j
    unres = 0; best = dict(pms)
    for h, ms, f, fl in stash:
        if h in best: best[h] = max(best[h], ms)
    for h, ms, f, fl in stash:
        if h not in pms: unres += 1; continue
        d = best[h] - ms; k = 1 if ms >= pms[h] else 2 if d <= 3 else 0
        if not k: continue
        cls[f][k] += 1
        for p in fl: full[p][k] += 1
    with open(sys.argv[4], 'w') as w:
        w.write(f'#fitting primaries {n}; fitting secondaries {len(stash)}, of them without a low-quality primary (not counted) {unres}; paths {len(P)}, of them from the assembly {len(P) - nG}; TOL {TOL}\n')
        for p, (c, s, g) in enumerate(P):
            w.write(f"P\t{p}\t{c}\t{s}\t{','.join(f'{a}-{b}' for a, b in g)}\t{full[p][0]}\t{full[p][1]}\t{full[p][2]}\t{int(cov[p] == (1 << len(g)) - 1)}\t{int(dec[p])}\t{cov[p]:x}\t{int(p >= nG)}\n")
        for f, v in cls.items(): w.write('C\t' + ','.join(map(str, f)) + f'\t{v[0]}\t{v[1]}\t{v[2]}\n')
    print(open(sys.argv[4]).readline().strip(), file=sys.stderr)
elif mode == 'score':
    A = sys.argv[2:]; opt = {A[i]: A[i + 1] for i in range(4, len(A), 2)}
    def read(p):
        P = {}; C = []
        for l in open(p):
            f = l.rstrip('\n').split('\t')
            if f[0] == 'P': P[int(f[1])] = dict(k=(f[2], f[3], tuple(tuple(map(int, x.split('-'))) for x in f[4].split(','))), full=list(map(int, f[5:8])), cov=f[8] == '1', dec=f[9] == '1', extra=len(f) > 11 and f[11] == '1')
            elif f[0] == 'C': C.append((tuple(map(int, f[1].split(','))), list(map(int, f[2:5]))))
        return P, C
    def arms(P, C):   # arm -> list of paths added to the paths that have a full-chain primary read
        X = {p for p, v in P.items() if v['extra']}; P_all = P; P = {p: v for p, v in P.items() if p not in X}
        keptF = {p for p, v in P.items() if v['full'][0]}; nint = {p: len(v['k'][2]) for p, v in P_all.items()}; out = {}
        out['A1 pool, ties'] = [p for p, v in P.items() if not v['full'][0] and v['full'][1]]
        out['A1 pool, within 3 ms'] = [p for p, v in P.items() if not v['full'][0] and not v['full'][1] and v['full'][2]]
        out['A1 pool'] = out['A1 pool, ties'] + out['A1 pool, within 3 ms']
        for pool, tag in ((0, ''), (1, ' + pool reads (A5)')):
            w = lambda v: v[0] + (v[1] + v[2] if pool else 0); kf = keptF | (set(out['A1 pool']) if pool else set())
            uq = collections.Counter()
            for f, v in C:
                if len(f) == 1 and f[0] not in X: uq[f[0]] += w(v)
            for K in (1, 2, 3):
                a2 = [p for p, n in uq.items() if n >= K and p not in kf]
                out[f'A2 unique({K}){tag}'] = a2 + (out['A1 pool'] if pool else [])
                if pool: continue
                out[f'A3 unique + cover({K})'] = [p for p in a2 if P[p]['cov']]
                out[f'A4 parsimony({K})'] = a2 + parsimony([(f, w(v)) for f, v in C], kf | set(a2) | X, nint, K)
        return keptF, out
    P, C = read(A[0]); keptF, AR = arms(P, C); key = {p: v['k'] for p, v in P.items() if not v['extra']}; gui = set(key.values())
    base = cs(load(A[1])); st = cs(load(A[3])); fin = load(A[2])
    noF = {key[p] for p in key if p not in keptF}   # guide chains without a full-chain primary read
    if '--truth' in opt: truth = cs(load(opt['--truth'])); what = 'in the answer key'
    else:
        truth = set(); what = 'confirmed by the reads held back'; samp = {(v['k'][0], v['k'][2]): v['full'][0] for v in P.values()}
        for l in open(opt['--confirm']):
            c, ch, pr, se = l.rstrip('\n').split('\t'); k = (c, tuple(tuple(map(int, x.split('-'))) for x in ch.split(',')))
            if int(pr) - samp.get(k, 0) >= 1: truth |= {(c, s, k[1]) for s in '+-'}
    # arm E: de novo chains the read-end rule kept, that rule G1d drops as fragment / retained-intron version of a guide chain
    explained = explainer(gui)
    E = {k for k in ((c, s, chain(e)) for c, s, e, a in fin.values() if len(e) > 1 and re.search(r'rescued "ends_(ism|ret)"', a)) if k not in gui and k not in base and explained(k)}
    f3 = lambda a, b: '%.3f' % (a / b) if b else 'NA'
    print(f'# paths from the assembly in the graph: {sum(v["extra"] for v in P.values())}' + (' (the rows A2 are arm A6 of Amendment 2)' if any(v['extra'] for v in P.values()) else ''))
    print(f'# correct = {what}. base = today\'s guided product: chains {len(base)}, guide chains {len(base & gui)}, of them with a full-chain primary read in the collect pass {len(base & {key[p] for p in keptF})} of {len(keptF)}')
    if '--truth' in opt: print(f'base\tchains {len(base)}\tcorrect {len(base & truth)}\tprecision {f3(len(base & truth), len(base))}\toutside the guide: {len(base - gui)} chains, {len((base - gui) & truth)} correct, precision {f3(len((base - gui) & truth), len(base - gui))}')
    sx = (st & gui & noF)
    print(f'StringTie -G\tchains {len(st)}\tguide chains {len(st & gui)}\tguide chains without a full-chain primary read {len(sx)}, correct {len(sx & truth)}, precision {f3(len(sx & truth), len(sx))}' + (f'\tall: correct {len(st & truth)}, precision {f3(len(st & truth), len(st))}' if '--truth' in opt else ''))
    al = gui & noF; print(f'every guide chain without a full-chain primary read\t{len(al)}\tcorrect {len(al & truth)}\tshare {f3(len(al & truth), len(al))}')
    D = None
    if '--decoy' in opt: PD, CD = read(opt['--decoy']); kD, AD = arms(PD, CD); nd = sum(v['dec'] for v in PD.values() if not v['extra']); D = (PD, kD, AD, nd)
    print('arm\tadded\tadded correct\tadded precision\tcorrect\tgain\tprecision\tprecision - base' + ('\tdecoys added (of %d; with a full-chain primary read %d)' % (D[3], sum(PD[p]['dec'] for p in D[1])) if D else ''))
    rows = [(n, {key[p] for p in a} - base) for n, a in AR.items()] + [('E fragment kept by its read ends', E)]
    for n, add in rows:
        S = base | add; r = [n, len(add), len(add & truth), f3(len(add & truth), len(add))]
        r += [len(S & truth), '%+.1f%%' % (100 * (len(S & truth) / max(1, len(base & truth)) - 1)), f3(len(S & truth), len(S)), '%+.4f' % (len(S & truth) / len(S) - len(base & truth) / len(base))] if '--truth' in opt else ['', '%+.1f%% of base guide chains' % (100 * len(add) / max(1, len(base & gui))), '', '']
        if D and n in D[2]: r.append(sum(D[0][p]['dec'] for p in D[2][n]))
        print(*r, sep='\t')
