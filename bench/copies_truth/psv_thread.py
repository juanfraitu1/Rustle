#!/usr/bin/env python3
"""PREREG r2046 (docs/PREREG_psv_thread_2026-12-01.md): every reference copy a read reaches is a path; the read's --eqx events
on the columns where the paths differ (PSVs) vote for one path; judged against the origin truth.

  psv_thread.py READS.tsv SEL.bam        (truth table of neutral_truth.py; all records of its reads)
  psv_thread.py --selftest"""
import sys, collections

def events(cig, rev, qlen):
    """cigartuples -> (aligned start, end, {read position: event}) in ORIGINAL read coordinates."""
    q = 0; ev = {}; s = None
    for op, n in cig:
        if op in (4, 5): q += n; continue
        if s is None: s = q
        if op in (0, 7): q += n
        elif op == 8:
            for i in range(n): ev[q + i] = 'X'
            q += n
        elif op == 1:
            for i in range(n): ev[q + i] = 'I'
            q += n
        elif op == 2: ev[('D', q)] = n  # anchored between q-1 and q
    e = q
    if not rev: return s, e, ev
    f = {}
    for k, v in ev.items():
        if isinstance(k, tuple): f[('D', qlen - k[1])] = v
        else: f[qlen - 1 - k] = v
    return qlen - e, qlen - s, f

def vote(paths):
    """paths: {i: (s, e, ev)} -> index of the unique path with fewest events in the shared interval, or None (tie)."""
    a = max(p[0] for p in paths.values()); b = min(p[1] for p in paths.values())
    def pos(k): return k[1] if isinstance(k, tuple) else k
    keys = {k for p in paths.values() for k in p[2] if a <= pos(k) < b}
    psv = [k for k in keys if len({p[2].get(k) for p in paths.values()}) > 1]
    c = {i: sum(1 for k in psv if k in p[2]) for i, p in paths.items()}
    m = min(c.values()); w = [i for i, v in c.items() if v == m]
    return w[0] if len(w) == 1 else None

def load(path):
    T = {}
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'read' or f[3] != 'decidable': continue
        loci = []
        for x in f[6].split(';'):
            i, c, se, st, a = x.rsplit(':', 4); s, e = se.split('-'); loci.append((c, int(s), int(e), st, int(a[2:])))
        T[f[0]] = dict(st=f[1], pi=int(f[4].split(';')[0].split('=')[1]), origin={int(i) for i in f[5].split(',') if i}, loci=loci)
    return T

def main(tsv, bam):
    import pysam
    T = load(tsv); R = collections.defaultdict(dict); unmatched = 0
    for r in pysam.AlignmentFile(bam):
        d = T.get(r.query_name)
        if d is None or r.is_unmapped or r.is_supplementary: continue
        st = '-' if r.is_reverse else '+'; a = r.get_tag('AS')
        hit = [i for i, (c, s, e, x, sa) in enumerate(d['loci']) if c == r.reference_name and x == st and sa == a and abs(s - r.reference_start) <= 1 and abs(e - r.reference_end) <= 1]
        if not hit: unmatched += 1; continue
        R[r.query_name][hit[0]] = events(r.cigartuples, r.is_reverse, r.infer_read_length())
    C = collections.defaultdict(collections.Counter)
    for name, d in T.items():
        P = R.get(name, {})
        pi = d['pi']  # candidates are sorted by AS; the primary is picks' index, not always 0
        if pi not in P: C['all']['primary record missing'] += 1; continue
        L = P[pi][1] - P[pi][0]; paths = {i: p for i, p in P.items() if p[1] - p[0] >= 0.9 * L}
        right = pi in d['origin']; v = vote(paths) if len(paths) > 1 else pi
        k = ('tie' if v is None else 'origin' if v in d['origin'] else 'elsewhere')
        for g in ('all', d['st']):
            C[g]['judged'] += 1; C[g]['primary right' if right else 'primary wrong'] += 1
            C[g][f'primary {"right" if right else "wrong"}, vote {k}'] += 1
            if v is not None: C[g]['vote calls'] += 1; C[g]['vote differs from primary'] += v != pi
            C[g]['one path only'] += len(paths) == 1
    print('records not matched to a candidate', unmatched)
    keys = ['judged', 'one path only', 'primary right', 'primary wrong', 'vote calls', 'vote differs from primary',
            'primary wrong, vote origin', 'primary wrong, vote elsewhere', 'primary wrong, vote tie',
            'primary right, vote origin', 'primary right, vote elsewhere', 'primary right, vote tie', 'primary record missing']
    for g in sorted(C):
        print(f'== {g}'); [print(f'{k}\t{C[g][k]}') for k in keys if k in C[g] or k == 'judged']
        w = C[g]['primary wrong']; fx = C[g]['primary wrong, vote origin']; br = C[g]['primary right, vote elsewhere']
        if w: print(f'T1 fixed {fx} / wrong {w} = {fx / w:.3f}; broken {br} -> {"HOLDS" if fx >= 0.1 * w and fx >= 2 * br else "FAILS"}')
        if C[g]['vote calls']: x = C[g]['vote differs from primary'] / C[g]['vote calls']; print(f'T2 differs {x:.3f} -> {"HOLDS" if x >= 0.05 else "FAILS"}')

def selftest():
    # read of 10 bases; path 0 has X at 3, path 1 has X at 3 and 7 -> 0 wins; read error at 3 is shared
    p0 = events([(7, 3), (8, 1), (7, 6)], False, 10); p1 = events([(7, 3), (8, 1), (7, 3), (8, 1), (7, 2)], False, 10)
    assert p0[:2] == (0, 10) and p1[2] == {3: 'X', 7: 'X'} and vote({0: p0, 1: p1}) == 0
    assert vote({0: p0, 1: p0}) is None
    r = events([(4, 2), (7, 3), (8, 1), (7, 4)], True, 10)  # reverse: aligned 2..10 in BAM orientation -> 0..8 original, X at 5 -> 4
    assert r == (0, 8, {4: 'X'}), r
    d = events([(7, 4), (2, 3), (7, 6)], False, 10); assert d[2] == {('D', 4): 3}
    print('selftest ok')

if __name__ == '__main__':
    selftest() if sys.argv[1:] == ['--selftest'] else main(*sys.argv[1:3])
