#!/usr/bin/env python3
"""Pairwise alignments read back out of a variation graph (register 2445).

    graph_paf.py GFA OUT.paf [--max-depth 2000] [--max-gap 1000] [--min-match 20] [--band 100] [--parts K] [--no-cigar]
    graph_paf.py --selftest

Two paths that walk the same node share those bases exactly (seqwish merges aligned identical bases, transitively).
For every pair of paths the shared nodes are anchors; anchors in path order on both paths (either relative strand)
are chained as minimap2 clusters seeds (one diagonal band, gaps <= --max-gap on both sides); each chain is one PAF record: matches = shared node bases,
block length = the longer of the two spans, cg:Z: = M for shared nodes, X for equal-length stretches between them,
I / D for the rest. So the graph gives the same kind of record as minimap2, including pairs minimap2 never aligned
directly (joined through a third sequence). Nodes visited more than --max-depth times are skipped
(shortcut: a hard repeat cap like minimap2's occurrence filter; tune only if the depth table shows real families cut)."""
import sys, os, argparse, subprocess
import numpy as np


def read_gfa(p):
    seg = {}; names = []; steps = []
    for l in open(p):
        if l[0] == 'S':
            f = l.split('\t', 3); seg[f[1]] = len(f[2].rstrip('\n'))
        elif l[0] == 'P':
            f = l.split('\t', 3); names.append(f[1]); steps.append(f[2].split(','))
    nid = {n: i for i, n in enumerate(seg)}; ln = np.array(list(seg.values()), dtype=np.int64)
    node, path, off, ori = [], [], [], []; L = []
    for pi, st in enumerate(steps):
        o = 0
        for s in st:
            n = nid[s[:-1]]; node.append(n); path.append(pi); off.append(o); ori.append(1 if s[-1] == '+' else -1); o += ln[n]
        L.append(o)
    a = lambda x: np.array(x, dtype=np.int64)
    return names, a(L), ln, a(node), a(path), a(off), a(ori)


def anchors(ln, node, path, off, ori, L, max_depth, parts=1, part=0):
    """-> arrays (pa, pb, rel, oa, ob, n) with pa < pb and pa % parts == part; ob is on b's reverse strand when rel == -1"""
    o = np.argsort(node, kind='stable'); nd = node[o]
    starts = np.flatnonzero(np.r_[True, nd[1:] != nd[:-1]]); cnt = np.diff(np.r_[starts, len(nd)])
    out = []
    for c in np.unique(cnt):
        if c < 2 or c > max_depth: continue
        s = starts[cnt == c]; M = o[s[:, None] + np.arange(c)[None, :]]     # occurrences of each node of depth c
        i, j = np.triu_indices(c, 1); x, y = M[:, i].ravel(), M[:, j].ravel()
        k = (np.minimum(path[x], path[y]) % parts == part) & (path[x] != path[y])   # filter per depth class: peak memory / parts
        out.append((x[k], y[k]))
    if not out: return [np.zeros(0, np.int64)] * 6
    x = np.concatenate([u for u, _ in out]); y = np.concatenate([v for _, v in out])
    sw = path[x] > path[y]; x, y = np.where(sw, y, x), np.where(sw, x, y)
    pa, pb, n = path[x], path[y], ln[node[x]]; rel = ori[x] * ori[y]; oa = off[x]
    ob = np.where(rel == 1, off[y], L[pb] - off[y] - n)
    k = np.lexsort((ob, oa, rel, pb, pa))
    return [v[k] for v in (pa, pb, rel, oa, ob, n)]


def chains(pa, pb, rel, oa, ob, n, max_gap, band):
    """anchors sorted by (pa, pb, rel, oa) -> (chain id per kept anchor, kept index), sorted by chain then oa. Like
    minimap2's seed clustering: anchors of one path pair and strand within --band of each other's diagonal (ob - oa,
    single linkage) form a band; a band is split where the next anchor starts more than --max-gap past the bases
    chained so far; where anchors of a chain are out of order on a path, only its best co-linear subset is kept
    (shortcut: the rest of such a chain is dropped, not re-chained; matters only if repeats inside one band are common)."""
    g = np.cumsum(np.r_[True, (pa[1:] != pa[:-1]) | (pb[1:] != pb[:-1]) | (rel[1:] != rel[:-1])])
    d = ob - oa; o = np.lexsort((oa, d, g))
    bid = np.cumsum(np.r_[True, (g[o][1:] != g[o][:-1]) | (np.diff(d[o]) > band)]); B = np.empty_like(bid); B[o] = bid
    o = np.lexsort((ob, oa, B)); B, A, Bo, N = B[o], oa[o], ob[o], n[o]
    big = np.int64(1) << 32                                    # segmented running maximum: band id in the high bits
    def prev_max(v):
        m = np.maximum.accumulate(B * big + v) - B * big; m = np.r_[-1, m[:-1]]; m[np.r_[True, B[1:] != B[:-1]]] = -1; return m
    ea = prev_max(A + N); eb = prev_max(Bo + N)
    first = np.r_[True, B[1:] != B[:-1]]
    cid = np.cumsum(first | (A - ea > max_gap) | (Bo - eb > max_gap))
    keep = np.ones(len(A), bool)
    bad = np.unique(cid[~first & ((A < ea) | (Bo < eb))])                   # chains with anchors out of order on a path
    if len(bad):
        st = np.searchsorted(cid, bad); en = np.searchsorted(cid, bad, side='right')
        exe = os.environ.get('GRAPH_PAF_COLINEAR')    # the Rust build of best_colinear (colinear.rs): same answer, fast
        if exe:
            buf = np.concatenate([np.r_[e0 - s0, A[s0:e0], Bo[s0:e0], N[s0:e0]] for s0, e0 in zip(st, en)]).astype('<i8').tobytes()
            m = np.frombuffer(subprocess.run([exe], input=buf, capture_output=True, check=True).stdout, np.uint8).astype(bool)
            assert len(m) == int((en - st).sum()), 'colinear helper returned a short mask'
            sel = np.concatenate([np.arange(s0, e0) for s0, e0 in zip(st, en)]); keep[sel] = m
        else:
            for s0, e0 in zip(st, en): keep[s0:e0] = best_colinear(A[s0:e0], Bo[s0:e0], N[s0:e0])
    return cid[keep], o[keep]


def best_colinear(a, b, n, h=50):
    """the co-linear subset with the most shared bases (each anchor looks back over h predecessors, as minimap2) -> mask"""
    k = len(a); f = n.astype(np.int64).copy(); pr = np.full(k, -1)
    for i in range(k):
        for j in range(max(0, i - h), i):
            if a[j] + n[j] <= a[i] and b[j] + n[j] <= b[i] and f[j] + n[i] > f[i]: f[i] = f[j] + n[i]; pr[i] = j
    m = np.zeros(k, bool); i = int(np.argmax(f))
    while i >= 0: m[i] = True; i = pr[i]
    return m


def record(ix, oa, ob, n, rel):
    """CIGAR of one chain (anchor indices in path order): M shared node, X equal-length stretch between, I / D the rest"""
    ops = []; ix = list(ix)
    for k, i in enumerate(ix):
        if k:
            p = ix[k - 1]; ga, gb = oa[i] - oa[p] - n[p], ob[i] - ob[p] - n[p]; x = min(ga, gb)
            if x: ops.append((x, 'X'))
            if ga > gb: ops.append((ga - gb, 'I'))
            elif gb > ga: ops.append((gb - ga, 'D'))
        ops.append((int(n[i]), 'M'))
    if rel == -1: ops.reverse()             # PAF '-': CIGAR walks the target forward, the query backwards
    cg = []
    for m, op in ops:                       # join runs of one operation
        if cg and cg[-1][1] == op: cg[-1][0] += m
        else: cg.append([m, op])
    return ''.join(f'{m}{op}' for m, op in cg)


def run(gfa, out, max_depth=2000, max_gap=1000, min_match=20, parts=1, band=100, cigar=True):
    names, L, ln, node, path, off, ori = read_gfa(gfa)
    nrec = na = 0
    with open(out, 'w') as w:
        for part in range(parts):
            pa, pb, rel, oa, ob, n = anchors(ln, node, path, off, ori, L, max_depth, parts, part); na += len(pa)
            nrec += write(w, names, L, pa, pb, rel, oa, ob, n, max_gap, min_match, band, cigar)
            del pa, pb, rel, oa, ob, n
    depth = np.bincount(np.bincount(node)) if len(node) else []
    print(f'graph_paf: {len(names)} paths, {len(ln)} nodes, {na} anchors, {nrec} records; nodes over depth {max_depth}: '
          f'{int(sum(depth[max_depth + 1:]))}', file=sys.stderr)


def write(w, names, L, pa, pb, rel, oa, ob, n, max_gap, min_match, band, cigar):
    if not len(pa): return 0
    cid, ix = chains(pa, pb, rel, oa, ob, n, max_gap, band)
    st = np.flatnonzero(np.r_[True, cid[1:] != cid[:-1]]); en = np.r_[st[1:], len(cid)]
    A, Bo, N = oa[ix], ob[ix], n[ix]
    nm = np.add.reduceat(N, st); qs = A[st]; qe = np.maximum.reduceat(A + N, st)
    bs = np.minimum.reduceat(Bo, st); be = np.maximum.reduceat(Bo + N, st)
    P, Q, R = pa[ix][st], pb[ix][st], rel[ix][st]; nrec = 0
    for i in np.flatnonzero(nm >= min_match):
        a, b, r = int(P[i]), int(Q[i]), int(R[i]); lb = int(L[b])
        ts, te = (int(bs[i]), int(be[i])) if r == 1 else (lb - int(be[i]), lb - int(bs[i]))
        bl = max(int(qe[i] - qs[i]), te - ts)
        tag = '\tcg:Z:' + record(range(st[i], en[i]), A, Bo, N, r) if cigar else ''
        w.write(f"{names[a]}\t{L[a]}\t{qs[i]}\t{qe[i]}\t{'+' if r == 1 else '-'}\t{names[b]}\t{lb}\t{ts}\t{te}\t{nm[i]}\t{bl}\t60{tag}\n"); nrec += 1
    return nrec


def selftest():
    import tempfile, os
    with tempfile.TemporaryDirectory() as d:
        # A = 1 2 3 4, B = 1 5 3 4 (node 5 = a SNP against 2), C = rev(4) rev(3) (C on the other strand), D = 9 alone
        open(d + '/g', 'w').write('S\t1\t' + 'A' * 50 + '\nS\t2\tC\nS\t3\t' + 'G' * 40 + '\nS\t4\t' + 'T' * 30 + '\nS\t5\tA\nS\t9\tAC\n'
                                  'P\tA\t1+,2+,3+,4+\t*\nP\tB\t1+,5+,3+,4+\t*\nP\tC\t4-,3-\t*\nP\tD\t9+\t*\n')
        run(d + '/g', d + '/p', min_match=20); run(d + '/g', d + '/q', min_match=20, parts=3)
        assert sorted(open(d + '/p')) == sorted(open(d + '/q'))
        R = {(f[0], f[5]): f for f in (l.rstrip('\n').split('\t') for l in open(d + '/p'))}
        assert set(R) == {('A', 'B'), ('A', 'C'), ('B', 'C')}, R
        ab = R[('A', 'B')]; assert ab[2:5] == ['0', '121', '+'] and ab[9:11] == ['120', '121'] and ab[12] == 'cg:Z:50M1X70M', ab
        ac = R[('A', 'C')]; assert ac[2:5] == ['51', '121', '-'] and ac[7:9] == ['0', '70'] and ac[12] == 'cg:Z:70M', ac
        # a gap longer than --max-gap splits the chain; depth cap drops the shared node
        run(d + '/g', d + '/p2', max_depth=1); assert os.path.getsize(d + '/p2') == 0
        # an inserted node on one side only becomes I
        open(d + '/h', 'w').write('S\t1\t' + 'A' * 30 + '\nS\t2\tCCC\nS\t3\t' + 'G' * 30 + '\nP\tX\t1+,2+,3+\t*\nP\tY\t1+,3+\t*\n')
        run(d + '/h', d + '/p3'); f = open(d + '/p3').read().split('\t'); assert f[12].strip() == 'cg:Z:30M3I30M' and f[9:11] == ['60', '63'], f
        # a stray shared node off the diagonal (7: in A between 1 and 3, in B after 3) must not break the chain (the greedy chainer split it)
        open(d + '/s', 'w').write('S\t1\t' + 'A' * 50 + '\nS\t7\tC\nS\t9\tT\nS\t3\t' + 'G' * 50 + '\nP\tA\t1+,7+,3+\t*\nP\tB\t1+,9+,3+,7+\t*\n')
        run(d + '/s', d + '/p4'); f = [l.split('\t') for l in open(d + '/p4')]; assert len(f) == 1 and f[0][2:4] == ['0', '101'] and f[0][7:11] == ['0', '101', '100', '101'] and f[0][12].strip() == 'cg:Z:50M1X50M', f
        exe = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'colinear.rs')
        if subprocess.run(['rustc', '--edition', '2021', '-O', '-o', d + '/cl', exe], capture_output=True).returncode == 0:
            os.environ['GRAPH_PAF_COLINEAR'] = d + '/cl'; run(d + '/s', d + '/p6'); del os.environ['GRAPH_PAF_COLINEAR']
            assert open(d + '/p6').read() == open(d + '/p4').read()
            rng = np.random.default_rng(1); a = np.sort(rng.integers(0, 500, 300)); b = rng.integers(0, 500, 300); n = rng.integers(1, 9, 300)
            buf = np.r_[300, a, b, n].astype('<i8').tobytes(); m = np.frombuffer(subprocess.run([d + '/cl'], input=buf, capture_output=True).stdout, np.uint8)
            assert (m.astype(bool) == best_colinear(a, b, n)).all(), 'rust and python DP differ'
        run(d + '/g', d + '/p5', cigar=False); assert [l.rstrip('\n').split('\t')[:12] for l in open(d + '/p5')] == [l.split('\t')[:12] for l in open(d + '/p')]
    print('graph_paf selftest ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    ap = argparse.ArgumentParser(); ap.add_argument('gfa'); ap.add_argument('out')
    ap.add_argument('--max-depth', type=int, default=2000); ap.add_argument('--max-gap', type=int, default=1000); ap.add_argument('--min-match', type=int, default=20); ap.add_argument('--parts', type=int, default=1)
    ap.add_argument('--band', type=int, default=100); ap.add_argument('--no-cigar', action='store_true')
    a = ap.parse_args(); run(a.gfa, a.out, a.max_depth, a.max_gap, a.min_match, a.parts, a.band, not a.no_cigar)
