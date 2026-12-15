#!/usr/bin/env python3
"""row 2444 step 14 (goal 4 steps 2 + 3): m5q_m14.py SEL.bam FULL.bam TIES.tsv.gz OUTDIR   |   --selftest
M5q: M5 with each position's error from the read's own base quality. M14: M5 likelihoods x copy abundance fitted by EM.
Writes OUTDIR/m5q.tsv and OUTDIR/m14.tsv in realign.py's columns (rb_pick / rb_set) so real.py scores them, and OUTDIR/m14.copies.tsv.
Rules in PREREG.md step 14."""
import bisect, collections, gzip, math, os, sys
sys.path.insert(0, os.path.expanduser('~/Rustle/bench/copies_families'))
import near_tie_psv as N

EFLOOR, QCAP, POST, BAND, ROUNDS = 0.0005, 40, 0.99, 10, 50
COMP = str.maketrans('ACGT', 'TGCA')


def loglik(maps, pos, err_at):
    """per candidate: sum over positions of log(1-e) for = and log(e/3) for X; err_at(p) -> e at read position p"""
    out = []
    for m in maps:
        s = 0.0
        for p in pos:
            e = err_at(p); s += math.log(1 - e) if m[p][1] else math.log(e / 3)
        out.append(s)
    return out


def normalise(ll, prior=None):
    w = [x + (math.log(prior[i]) if prior else 0.0) for i, x in enumerate(ll)]
    top = max(w); z = sum(math.exp(x - top) for x in w)
    return [math.exp(x - top) / z for x in w]


def pick_set(post, cands):
    k = max(range(len(post)), key=lambda i: post[i]); S, acc = [], 0.0
    for i in sorted(range(len(post)), key=lambda i: -post[i]):
        S.append(cands[i]); acc += post[i]
        if acc >= POST: break
    return (cands[k] if post[k] >= POST else 'NA'), sorted(S)


def merge(iv):
    """[(s, e)] -> merged sorted [(s, e)]"""
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return [tuple(x) for x in out]


def em(reads, base, rounds=ROUNDS):
    """reads: [(copy ids, likelihood vector)]; base: {copy: start count} -> (final counts, per-read posteriors)"""
    cnt = dict(base)
    for _ in range(rounds):
        new = dict(base); posts = []
        for ids, ll in reads:
            post = normalise(ll, [cnt[c] for c in ids]); posts.append(post)
            for c, p in zip(ids, post): new[c] += p
        cnt = new
    return cnt, posts


def main(sel, full, ties, outdir):
    import pysam
    tied = set()
    with gzip.open(ties, 'rt') as f:
        for l in f:
            if l[0] != '#' and not l.startswith('read\t'): tied.add(l.split('\t', 1)[0])
    recs = collections.defaultdict(list)
    for r in pysam.AlignmentFile(sel, check_sq=False):
        if not r.is_unmapped and not r.is_supplementary: recs[r.query_name].append(r)
    R = {}
    for q, rs in recs.items():
        L = N.loci_with_records(rs); best = max(x['ms'] for x in L)
        cands = [i for i, x in enumerate(L) if x['ms'] >= best - BAND]
        pr = next((r for r in rs if not r.is_secondary), None)
        if len(cands) < 2 or pr is None or pr.query_sequence is None or pr.query_qualities is None: R[q] = None; continue
        length = pr.infer_read_length()
        qual = list(pr.query_qualities)
        if pr.is_reverse: qual = qual[::-1]
        err = max(EFLOOR, pr.get_tag('NM') / max(pr.query_alignment_length, 1))
        maps = [N.read_map(L[i]['rec'].cigartuples, L[i]['rec'].reference_start, L[i]['rec'].is_reverse, length) for i in cands]
        pos = N.distinguishing(maps)
        llq = loglik(maps, pos, lambda p: max(EFLOOR, 10 ** (-min(qual[p], QCAP) / 10)))
        ll5 = loglik(maps, pos, lambda p: err)
        R[q] = (cands, [(L[i]['chrom'], L[i]['strand'], L[i]['s'], L[i]['e']) for i in cands], llq, ll5)
    # copies = candidate loci merged by overlap per chrom / strand
    iv = collections.defaultdict(list)
    for v in R.values():
        if v:
            for c, st, s, e in v[1]: iv[c, st].append((s, e))
    C = {k: merge(x) for k, x in iv.items()}
    def copy_of(c, st, s, e):
        x = C[c, st]; i = bisect.bisect_right(x, (s, float('inf'))) - 1
        return (c, st) + x[i]
    bam = pysam.AlignmentFile(full); base = {}
    for (c, st), x in C.items():
        for s, e in x:
            n = 0
            for a in bam.fetch(c, s, e):
                if a.is_secondary or a.is_supplementary or a.is_unmapped or a.query_name in tied: continue
                n += 1
            base[(c, st, s, e)] = n + 1
    order, reads = [], []
    for q, v in R.items():
        if not v: continue
        ids = [copy_of(*x) for x in v[1]]
        if len(set(ids)) < len(ids): continue             # two candidates in one merged copy: no abundance contrast
        order.append(q); reads.append((ids, v[3]))
    cnt, posts = em(reads, base)
    P = dict(zip(order, posts))
    with open(f'{outdir}/m5q.tsv', 'w') as wq, open(f'{outdir}/m14.tsv', 'w') as we:
        for w in (wq, we): w.write('read\trb_pick\trb_set\trf_pick\trb_nomember\trf_members\n')
        for q, v in R.items():
            if not v:
                for w in (wq, we): w.write(f'{q}\tNA\t\tNA\t0\t0\n')   # empty set: real.py reads rb_set as copy numbers
                continue
            k, S = pick_set(normalise(v[2]), v[0]); wq.write(f'{q}\t{k}\t{",".join(map(str, S))}\tNA\t0\t0\n')
            if q in P: k, S = pick_set(P[q], v[0]); we.write(f'{q}\t{k}\t{",".join(map(str, S))}\tNA\t0\t0\n')
            else: we.write(f'{q}\tNA\t\tNA\t0\t0\n')
    var = collections.Counter()
    for (ids, _), post in zip(reads, posts):
        for c, p in zip(ids, post): var[c] += p * (1 - p)
    with open(f'{outdir}/m14.copies.tsv', 'w') as w:
        w.write('copy\tstart_count\tem_count\thalf_width_95\n')
        for c in sorted(base): w.write(f'{c[0]}:{c[2]}-{c[3]}:{c[1]}\t{base[c] - 1}\t{cnt[c] - 1:.2f}\t{1.96 * math.sqrt(var[c]):.2f}\n')
    print(f'reads {len(R)}; in EM {len(reads)}; copies {len(base)}')


def selftest():
    m0, m1 = {0: (100, True)}, {0: (200, False)}                 # one PSV: read matches copy 0
    assert normalise(loglik([m0, m1], [0], lambda p: max(EFLOOR, 10 ** (-5 / 10))))[0] < POST       # Q5 does not decide alone
    assert normalise(loglik([m0, m1], [0], lambda p: max(EFLOOR, 10 ** (-40 / 10))))[0] >= POST     # Q40 does
    assert merge([(5, 10), (0, 6), (20, 30)]) == [(0, 10), (20, 30)]
    # M14: no PSV, 9:1 -> 0.9, no pick; 99:1 -> pick; one PSV against the abundant copy flips it
    _, p = em([(['a', 'b'], [0.0, 0.0])], {'a': 9, 'b': 1}, rounds=1); assert pick_set(p[0], [0, 1])[0] == 'NA'
    _, p = em([(['a', 'b'], [0.0, 0.0])], {'a': 99, 'b': 1}, rounds=1); assert pick_set(p[0], [0, 1])[0] == 0
    ll = loglik([m0, m1], [0], lambda p: EFLOOR)
    _, p = em([(['b', 'a'], ll)], {'a': 9, 'b': 1}, rounds=1); assert pick_set(p[0], [0, 1])[0] == 0, p   # read's copy is 'b' (index 0)
    print('selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    else: main(*a[:4])
