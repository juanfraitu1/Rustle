#!/usr/bin/env python3
"""IsoCon's decision logic, ported to reference coordinates: which sequences among reference-identical copies are real (register 1926).

    recurrence_test.py ASSEMBLY.gtf BAM AS_TABLE GENOME.fa OUT.tsv [--alpha 0.01] [--min-test-ratio 5] [--threads N]
                       [--cache PATH]   keep the reads collected from the BAM; later runs on the same inputs reuse them

Groups and tied reads as sample_psv.py (loci joined by reads exactly tied on ms; the tied reads read at one locus).
What is taken from IsoCon (Sahlin et al. 2018; modules hypothesis_test_module.py, functions.py, isocon_statistical_test.py):
 1. candidates = the distinct sequences the reads show after errors are corrected. Here: a difference from the reference
    seen in one read only is an error and is dropped (IsoCon corrects a read towards its nearest neighbours); a read's
    pattern is its alleles at the remaining sites it covers; a pattern contained in exactly one longer pattern is a
    shorter read of it (IsoCon's end-invariance), in several it is ambiguous and takes part in no test.
 2. the test, per candidate c and each nearest candidate t (fewest differing sites), from the least supported up, only
    when c has fewer than --min-test-ratio x t's reads: D = the sites where c and t differ; support = the reads of c or t
    covering all of D that carry c's allele at EVERY site of D; under the null all those reads come from t, and read i
    shows D by error with p_i = product over D of its own error rates (substitution rate / 3, insertion rate / 4,
    deletion rate; an indel in a homopolymer of length u counts u times; rates from the read's own errors, never under
    |D| / length); the p-value is Raghavan's bound on the weighted sum of Bernoullis, multiplied by the number of ways
    D could have been placed ((4 (m + 1)) ^ nI x C(m, nD) x C(3 (m - nD), nS)).
 0. isoforms first: the reads of a group are split by intron chain; a chain that is a contiguous piece of exactly one
    longer chain is a shorter read of it; steps 1-3 run per isoform. A sequence needs >= --min-reads reads (2).
 0b. --max-patterns N (default 1000; 0 = no limit): an isoform whose reads show more than N distinct variant patterns is
    not tested and is listed in OUT.skipped.tsv. Such a locus is hypervariable (immunoglobulin and T-cell receptor genes
    are rearranged and mutated in every clone): its many sequences are real and are not copies. HG002's lambda light
    chain locus has 26,776 tied reads with 4,778 patterns in one isoform and took 43 of the tool's 47 minutes.
 3. c is kept when every such test gives p < --alpha; otherwise its reads go to its nearest candidate and the tests
    are repeated until nothing changes.
Not taken: IsoCon's all-against-all alignment and consensus (the genome alignment at one locus replaces them).
OUT.tsv: group, loci, read_at, candidate, reads, sites (its alleles), p (largest of its tests, NA untested), ambiguous
reads of the locus, read names, isoform (index of the intron chain at that locus).
It says how many different sequences are expressed among copies the reference cannot separate, never which copy."""
import sys, os, re, argparse, bisect, collections, math, multiprocessing
from decimal import Decimal, getcontext
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))
import eq_classes as E
import tie_table as TT
getcontext().prec = 60

def raghavan(prob, support):
    """IsoCon's raghavan_upper_pvalue_bound: prob {read: p_i}, support = reads observed with the variant set"""
    if not support: return 1.0
    lp = {q: -math.log10(p) for q, p in prob.items()}; mx = max(lp.values())
    w = {q: lp[q] / mx for q in lp}
    m = Decimal(sum(w[q] * prob[q] for q in prob)); y = Decimal(sum(w[q] for q in support))
    if m == 0: return 0.0
    d = y / m - 1
    if d <= 0: return 1.0 if d < 0 else 0.5
    k = m * d
    try: return float(k.exp() / (d + 1) ** (k + k / d))
    except Exception: return 0.0

def choose(n, k): return math.comb(max(n, 0), k) if k <= n else 1

def factor(m, D):
    nS = sum(1 for x in D if x[1] == 'S'); nD = sum(1 for x in D if x[1] == 'D'); nI = sum(1 for x in D if x[1] == 'I')
    return (4 * (m + 1)) ** nI * choose(m, nD) * choose(3 * (m - nD), nS)

def p_read(err, length, D, mult):
    """err = (ins, del, sub) of the read; D = variant sites; mult {site: homopolymer multiplicity}"""
    n = float(len(D)); ins, de, sub = err
    pS = max(sub, n) / length / 3.0; pI = max(ins, n) / length / 4.0; pD = max(de, n) / length
    p = 1.0
    for x in D:
        u = mult.get(x, 1)
        p *= pS * u if x[1] == 'S' else min(0.5, pI * u) if x[1] == 'I' else min(0.5, pD * u)
    return min(max(p, 1e-300), 0.99999)

def decide(reads, mult, alpha=0.01, ratio=5, max_patterns=0):
    """reads {name: (variants, blocks)} -> candidates [{'cov': frozenset, 'pat': {site: bool}, 'reads': [..], 'p': float|None}], n ambiguous"""
    sup = collections.Counter(x for v, _ in reads.values() for x in v)
    sites = sorted(x for x, n in sup.items() if n >= 2)
    spos = [x[0] for x in sites]
    pat = {}; err = {}; length = {}
    for q, (v, bl) in reads.items():
        p = {}
        for a0, b0 in bl:          # the sites inside each aligned block, by position (blocks are in order and do not overlap)
            for x in sites[bisect.bisect_left(spos, a0):bisect.bisect_left(spos, b0)]: p[x] = x in v
        pat[q] = p
        e = [x for x in v if sup[x] < 2]
        err[q] = (sum(1 for x in e if x[1] == 'I'), sum(1 for x in e if x[1] == 'D'), sum(1 for x in e if x[1] == 'S'))
        length[q] = max(1, sum(b - a for a, b in bl))
    if max_patterns:            # a hypervariable locus (immunoglobulin, T-cell receptor): thousands of real sequences, not copies
        npat = len({(frozenset(p), tuple(sorted(p.items()))) for p in pat.values()})
        if npat > max_patterns: return None, npat, sites
    by = collections.defaultdict(list)
    for q, p in pat.items(): by[(frozenset(p), tuple(sorted(p.items())))].append(q)
    order = sorted(by, key=lambda k: (-len(k[0]), -len(by[k]), k[1]))
    cands = []; amb = 0
    for k in order:
        cov, items = k; p = dict(items)
        host = [c for c in cands if cov <= c['cov'] and all(c['pat'][x] == a for x, a in p.items())]
        if len(host) == 1: host[0]['reads'] += by[k]
        elif len(host) > 1: amb += len(by[k])
        else: cands.append({'cov': cov, 'pat': p, 'reads': list(by[k]), 'p': None})
    # a merge only adds reads to its host: the sites two candidates differ at never change, and a test is the same until
    # one of its two read lists grows. Both are kept (2026-12-05; same result, each pair worked out once)
    changed = True; key = {id(c): sorted(c['pat'].items()) for c in cands}; diff = {}; seen = {}
    while changed:
        changed = False
        for c in sorted(cands, key=lambda c: (len(c['reads']), key[id(c)])):
            nb = []
            for t in cands:
                if t is c: continue
                D = diff.get((id(c), id(t)))
                if D is None: D = diff[(id(c), id(t))] = [x for x in c['cov'] & t['cov'] if c['pat'][x] != t['pat'][x]]
                if D: nb.append((len(D), t, D))
            if not nb: continue
            mn = min(n for n, _, _ in nb); worst = None; tested = False
            for n, t, D in nb:
                if n != mn or len(c['reads']) >= ratio * len(t['reads']): continue
                tested = True; state = (id(c), id(t), len(c['reads']), len(t['reads'])); pv = seen.get(state)
                if pv is None:
                    R = [q for q in c['reads'] + t['reads'] if all(x in pat[q] for x in D)]
                    support = [q for q in R if all(pat[q][x] == c['pat'][x] for x in D)]
                if pv is not None: pass
                elif not R: pv = 1.0
                else:
                    prob = {q: p_read(err[q], length[q], D, mult) for q in R}
                    m = sorted(length[q] for q in R)[len(R) // 2]
                    rb = raghavan(prob, support)          # the placement factor is an exact integer and can exceed any float: combine in logs
                    pv = 0.0 if rb <= 0 else min(1.0, 10 ** min(0.0, math.log10(rb) + math.log10(factor(m, D))))
                seen[state] = pv
                if worst is None or pv > worst[0]: worst = (pv, t)
            if not tested: continue
            c['p'] = worst[0]
            if worst[0] >= alpha:
                worst[1]['reads'] += c['reads']; cands.remove(c); changed = True; break
    return cands, amb, sites

def ag_keys(cands, base_at, minus, change='AG'):
    """the substitution sites of the candidates that are A>G on the transcript strand (reads are transcript-strand):
    reference A read G, on the minus strand reference T read C; base_at(pos) = the reference base (register 2011)"""
    ref, alt = change.translate(str.maketrans('ACGT', 'TGCA')) if minus else change          # change other than AG: a control class
    return {x for x in {x for c in cands for x in c['pat']} if x[1] == 'S' and x[2] == alt and base_at(x[0]) == ref}

def fold_edited(cands, ag, k=2):
    """RNA editing (register 2011): a candidate that differs from another one with at least as many reads only at A>G
    sites (set ag), at least k of them, is that one's edited (or unedited) form: its reads join it. On development data
    such sequences were absent from the DNA at 97% of their sites; one A>G site alone is an allele a third of the time
    and is left. The two must also carry no other difference outside the sites both cover. -> candidates, [(site, reads carrying the G, reads of the other form)]"""
    cands = list(cands); edits = []; again = True
    # register 2014 (F4): a sequence must not join one that carries another kind of difference at a site it does not reach, nor the reverse
    beyond = lambda u, v: any(on and x not in ag and x not in v['cov'] for x, on in u['pat'].items())
    while again:
        again = False
        for c in sorted(cands, key=lambda c: (len(c['reads']), sorted(c['pat'].items()))):
            best = None
            for t in cands:
                if t is c or len(t['reads']) < len(c['reads']): continue
                D = [x for x in c['cov'] & t['cov'] if c['pat'][x] != t['pat'][x]]
                if len(D) >= k and all(x in ag for x in D) and not beyond(c, t) and not beyond(t, c) and (best is None or len(t['reads']) > len(best[0]['reads'])): best = (t, D)
            if best:
                t, D = best; nc, nt = len(c['reads']), len(t['reads'])
                edits += [(x, nc, nt) if c['pat'][x] else (x, nt, nc) for x in sorted(D)]
                t['reads'] += c['reads']; cands.remove(c); again = True; break
    return cands, edits

def variants(r):
    """-> set of (pos, kind, alt) on the reference, list of aligned blocks (0-based half open)"""
    out = set(); rp, qp = r.reference_start, 0; seq = r.query_sequence
    for op, n in r.cigartuples:
        if op in (0, 7): rp += n; qp += n
        elif op == 8:
            for i in range(n): out.add((rp + i, 'S', seq[qp + i] if seq else 'N'))
            rp += n; qp += n
        elif op == 1: out.add((rp, 'I', seq[qp:qp + n] if seq else str(n))); qp += n
        elif op == 2: out.add((rp, 'D', n)); rp += n
        elif op == 3: rp += n
        elif op == 4: qp += n
    return out, r.get_blocks()

def introns(r):
    out = []; pos = r.reference_start
    for op, n in r.cigartuples:
        if op == 3: out.append((pos, pos + n)); pos += n
        elif op in (0, 2, 7, 8): pos += n
    return tuple(out)

def by_isoform(chains):
    """chains {read: intron chain} -> {full chain: [reads]}, ambiguous reads. A chain that is a contiguous piece of exactly
    one longer chain is a shorter read of that isoform (IsoCon's end-invariance); of several, it is ambiguous.
    The hosts of a chain are looked up through its first intron and once per distinct chain: a locus with 310,000 reads
    and 4,158 isoforms took 20 minutes when every read was compared with every full chain (register 2020)."""
    cnt = collections.Counter(chains.values()); at = collections.defaultdict(list)
    for d in cnt:
        for i, x in enumerate(d): at[x].append((d, i))          # an intron occurs once in a chain: no host is listed twice
    def hosts(c): return [d for d in cnt if d] if not c else [d for d, i in at[c[0]] if len(d) > len(c) and d[i:i + len(c)] == c]
    host = {c: hosts(c) for c in cnt}; full = {c for c in cnt if not host[c]}
    one = {c: (c if c in full else h[0] if len(h) == 1 else None) for c in cnt for h in [[d for d in host[c] if d in full]]}
    out = collections.defaultdict(list); amb = []
    for q, c in chains.items():
        if one[c] is None: amb.append(q)
        else: out[one[c]].append(q)
    return out, amb

def partial_pools(chains, iso):
    """--partial-reads (register 2318): the reads by_isoform sets aside, by intron chain -> [(chain, its reads, the reads of
    every isoform it fits)]. iso = by_isoform's first result"""
    at = collections.defaultdict(list); by = collections.defaultdict(list)
    for d in iso:
        for i, x in enumerate(d): at[x].append((d, i))
    for q, c in chains.items():
        if c not in iso: by[c].append(q)
    out = []
    for c in sorted(by):
        h = [d for d in iso if d] if not c else [d for d, i in at[c[0]] if len(d) > len(c) and d[i:i + len(c)] == c]
        if len(h) > 1: out.append((c, by[c], [q for d in sorted(h) for q in iso[d]]))
    return out

def join_equal(cands):
    """register 2322: candidates carrying the same alleles are one sequence (reads cut to a span cover different sites, and
    decide keeps a pattern no other contains as its own). Equal alleles cannot disagree at a site both cover"""
    out = {}
    for c in cands:
        k = frozenset(x for x, on in c['pat'].items() if on); t = out.get(k)
        if t is None: out[k] = c
        else: t['reads'] += c['reads']; t['cov'] = t['cov'] | c['cov']; t['pat'].update(c['pat']); t['p'] = max((x for x in (t['p'], c['p']) if x is not None), default=None)
    return list(out.values())

def join_compatible(cands):
    """register 2324: the containment rule of decide, for reads cut to a span. Two candidates are compatible when they agree at
    every site both cover (none shared counts). From the least supported up: a candidate whose compatible partners are all
    compatible with each other joins the best supported of them (never a less supported one); one whose partners disagree among themselves is ambiguous
    and set aside, as a nested pattern with several hosts is"""
    cs = join_equal(cands); ok = lambda c, t: all(c['pat'][x] == t['pat'][x] for x in c['cov'] & t['cov']); again = True
    one = lambda h: all(ok(u, v) for i, u in enumerate(h) for v in h[i + 1:])          # the partners agree among themselves
    while again:
        again = False
        for c in sorted(cs, key=lambda c: (len(c['reads']), sorted(c['pat'].items()))):
            h = [t for t in cs if t is not c and ok(c, t)]
            t = max(h, key=lambda t: len(t['reads']), default=None)
            if t is not None and len(t['reads']) >= len(c['reads']) and one(h):
                t['reads'] += c['reads']; t['cov'] = t['cov'] | c['cov']; t['pat'].update(c['pat'])
                t['p'] = max((x for x in (t['p'], c['p']) if x is not None), default=None); cs.remove(c); again = True; break
    return [c for c in cs if one([t for t in cs if t is not c and ok(c, t)])]

def clip(read, a, b):
    """a read's (variants, blocks) inside [a, b)"""
    return {x for x in read[0] if a <= x[0] < b}, [(max(s, a), min(e, b)) for s, e in read[1] if s < b and e > a]

def _by_isoform_plain(chains):
    """the definition, compared read by read (selftest only)"""
    cnt = collections.Counter(chains.values()); full = []
    def inside(a, b): return len(a) < len(b) and any(b[i:i + len(a)] == a for i in range(len(b) - len(a) + 1))
    for c in cnt:
        if not any(inside(c, d) for d in cnt): full.append(c)
    out = collections.defaultdict(list); amb = []
    for q, c in chains.items():
        if c in full: out[c].append(q); continue
        host = [d for d in full if inside(c, d)]
        if len(host) == 1: out[host[0]].append(q)
        else: amb.append(q)
    return out, amb

def selftest():
    A, Bc = ((1, 2), (3, 4)), ((1, 2), (5, 6)); ch = {'a1': A, 'a2': A, 'b1': Bc, 'p1': ((1, 2),), 'p2': ((1, 2),), 's': (), 'o': ((3, 4),)}
    iso, amb = by_isoform(ch); assert sorted(amb) == ['p1', 'p2', 's'] and 'o' in iso[A]
    assert partial_pools(ch, iso) == [((), ['s'], ['a1', 'a2', 'o', 'b1']), (((1, 2),), ['p1', 'p2'], ['a1', 'a2', 'o', 'b1'])]
    j = join_equal([{'cov': frozenset({1, 2}), 'pat': {1: False, 2: True}, 'reads': ['a'], 'p': None}, {'cov': frozenset({2, 3}), 'pat': {2: True, 3: False}, 'reads': ['b'], 'p': 0.5}, {'cov': frozenset({2}), 'pat': {2: False}, 'reads': ['c'], 'p': None}])
    assert [(c['reads'], c['p'], sorted(c['pat'])) for c in j] == [(['a', 'b'], 0.5, [1, 2, 3]), (['c'], None, [2])]
    K = lambda cov, on, n: {'cov': frozenset(cov), 'pat': {x: x in on for x in cov}, 'reads': [f'r{n}'] * n, 'p': None}
    j = join_compatible([K({1, 2}, {1}, 5), K({2, 3}, set(), 2), K({1, 2, 3}, {3}, 4)])          # the middle one fits the first only
    assert sorted((len(c['reads']), sorted(c['cov'])) for c in j) == [(4, [1, 2, 3]), (7, [1, 2, 3])]
    j = join_compatible([K({1, 2}, {1}, 5), K({1, 2}, {2}, 4), K({3}, set(), 2)])          # fits two that disagree: set aside
    assert sorted(len(c['reads']) for c in j) == [4, 5]
    assert clip(({(5, 'S', 'A'), (50, 'S', 'C')}, [(0, 10), (40, 60)]), 3, 45) == ({(5, 'S', 'A')}, [(3, 10), (40, 45)])
    class _F:          # a genome with one run of six T
        def fetch(self, c, a, b): return ('ACGTTTTTTGCA' * 5)[a:b]
    assert homopolymer(_F(), 'c', 5) == 6 and homopolymer(_F(), 'c', 0) == 1 and homopolymer(_F(), 'c', 59) == 1
    import random
    rng = random.Random(2020)
    for _ in range(300):          # the indexed grouping against the definition: same isoforms, same reads, same order
        pool = [(k * 100, k * 100 + 50) for k in range(rng.randint(1, 7))]
        ch = {f'r{j}': tuple(pool[a:b]) if rng.random() > 0.15 else tuple(sorted(rng.sample(pool, rng.randint(0, len(pool))))) for j in range(rng.randint(1, 40)) for a in [rng.randint(0, len(pool))] for b in [rng.randint(a, len(pool))]}
        x, y = by_isoform(ch), _by_isoform_plain(ch); assert list(x[0].items()) == list(y[0].items()) and x[1] == y[1], (ch, x, y)
    mk = lambda pat, n, tag: {'cov': frozenset(pat), 'pat': dict(pat), 'reads': [f'{tag}{i}' for i in range(n)], 'p': None}
    s1, s2, s3 = (10, 'S', 'G'), (20, 'S', 'G'), (30, 'S', 'T'); ref = {10: 'A', 20: 'A', 30: 'C'}
    plain = mk({s1: False, s2: False, s3: False}, 9, 'p'); ed = mk({s1: True, s2: True, s3: False}, 4, 'e'); al = mk({s1: False, s2: False, s3: True}, 5, 'a'); one = mk({s1: True, s2: False, s3: True}, 3, 'o')
    ag = ag_keys([plain, ed, al, one], ref.get, False); assert ag == {s1, s2} and ag_keys([plain, ed], {10: 'T', 20: 'T'}.get, True) == set()
    far = {'cov': frozenset({s1, s2}), 'pat': {s1: True, s2: True}, 'reads': ['f0', 'f1'], 'p': None}; ins = mk({s1: False, s2: False, (40, 'I', 'A'): True}, 6, 'i')
    assert len(fold_edited([far, ins], ag)[0]) == 2 and len(fold_edited([far, mk({s1: False, s2: False, s3: False}, 6, 'q')], ag)[0]) == 1          # an insertion beyond the short one's reach blocks the fold
    got, edits = fold_edited([plain, ed, al, one], ag); assert sorted(len(c['reads']) for c in got) == [3, 5, 13] and edits == [(s1, 4, 9), (s2, 4, 9)], (got, edits)   # the two-site form folds; one A>G alone and the C>T allele stay
    A = ((10, 20), (30, 40)); B = ((10, 20), (50, 60)); o, amb = by_isoform({'a1': A, 'a2': A, 'b1': B, 'p1': ((30, 40),), 'p2': ((10, 20),), 'm': ()})
    assert sorted(o[A]) == ['a1', 'a2', 'p1'] and o[B] == ['b1'] and sorted(amb) == ['m', 'p2'], (dict(o), amb)
    bl = [(0, 1500)]; R = {}
    for i in range(40): R[f't{i}'] = (set(), bl)
    for i in range(12): R[f'c{i}'] = ({(700, 'S', 'G')}, bl)                 # a real second sequence, 12 reads
    R['e1'] = ({(100, 'S', 'A')}, bl); R['e2'] = ({(100, 'S', 'A')}, bl)       # the same error twice: must not be a copy
    R['e3'] = ({(300, 'S', 'C')}, bl)                                          # a singleton: corrected
    c, amb, s = decide(R, {})
    assert sorted(len(x['reads']) for x in c) == [12, 43], [(len(x['reads']), x['p']) for x in c]
    P = {f'a{i}': ({(10, 'S', 'T')}, [(0, 1000)]) for i in range(20)}; P.update({f'b{i}': (set(), [(0, 1000)]) for i in range(20)})
    P.update({f'p{i}': (set(), [(500, 1000)]) for i in range(6)})             # partial reads covering no site: ambiguous, not a copy
    c, amb, s = decide(P, {})
    assert len(c) == 2 and amb == 6, (len(c), amb)
    assert raghavan({'a': 1e-4, 'b': 1e-4}, []) == 1.0 and raghavan({f'r{i}': 2e-4 for i in range(60)}, [f'r{i}' for i in range(20)]) < 1e-30
    big = [(i * 7, 'S', 'A') for i in range(400)]                              # 400 separating sites: the factor has > 1,000 digits
    assert factor(3000, big) > 10 ** 400 and math.log10(factor(3000, big)) > 400
    Q = {f'x{i}': (set(big), [(0, 3000)]) for i in range(10)}; Q.update({f'y{i}': (set(), [(0, 3000)]) for i in range(30)})
    c, amb, s_ = decide(Q, {}); assert len(c) == 2, len(c)
    hv = {f'h{i}': ({(10 * i, 'S', 'A'), (10 * i + 5, 'S', 'C')} if i % 2 else {(10 * (i - 1), 'S', 'A'), (10 * (i - 1) + 5, 'S', 'C')}, [(0, 1500)]) for i in range(40)}   # 20 patterns, 2 reads each
    r0 = decide(hv, {}, max_patterns=10); assert r0[0] is None and r0[1] == 20, r0[:2]
    assert decide(hv, {}, max_patterns=0)[0] is not None and decide(hv, {}, max_patterns=1000)[0] is not None
    sig = [['/x.bam', 5, 9], 2, 'v1']
    assert cache_ok({'signature': sig, 'qualities': False}, sig) and cache_ok({'signature': sig}, sig)          # a cache written before 2026-12-05 (with base qualities) is still read
    assert not cache_ok({'signature': [['/x.bam', 6, 9], 2, 'v1']}, sig) and not cache_ok({}, sig)
    print('recurrence_test selftest ok')

def main():
    if sys.argv[1:] == ['--selftest']: return selftest()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('gtf'); ap.add_argument('bam'); ap.add_argument('tab'); ap.add_argument('fasta'); ap.add_argument('out')
    ap.add_argument('--alpha', type=float, default=0.01); ap.add_argument('--min-test-ratio', type=float, default=5); ap.add_argument('--threads', type=int, default=8); ap.add_argument('--min-reads', type=int, default=2); ap.add_argument('--cache', metavar='PATH'); ap.add_argument('--max-patterns', type=int, default=1000); ap.add_argument('--ties', metavar='FILE', help='the shared tie table (tools/tie_table.py)')
    ap.add_argument('--editing', type=int, default=0, metavar='K', help='RNA editing (register 2011, opt-in; 2 is the tested value): a sequence that differs from another of its locus and isoform only at >= K A>G sites on the transcript strand joins it; the sites go to OUT.editing.tsv'); ap.add_argument('--editing-change', default='AG', help='control only: GA, CT or TC')
    ap.add_argument('--family-paf', metavar='REF.paf', help='family columns (register 2040, arm PC:10:0.1, opt-in): before the test a difference stays with its reads when a reference copy of the family carries that base (>= 2 reads) or >= 10 reads and >= 0.10 of the covering reads carry it, then when most of its read cluster carries it; else it is set back to an error. HG002: kept sequences in the DNA 0.66 -> 0.79, real read differences set back 0.41 -> 0.56. REF.paf: bench/copies_truth/family_correction.py exons')
    ap.add_argument('--partial-reads', nargs='?', const='plain', choices=('plain', 'joined', 'compatible'), help='compatible (register 2324): sequences of one such cell that agree at every site both cover become one row; one that agrees with several which disagree among themselves is set aside. joined (register 2322): sequences of one such cell that carry the same alleles become one row. plain = register 2318, opt-in: a read whose intron chain fits several isoforms is not set aside; the reads of one such chain are tested on the span they cover together with the reads of every isoform the chain fits; their sequences are rows with isoform P<n>')
    a = ap.parse_args()
    units, ngroups = collect(a)
    _W['units'] = units; _W['a'] = a
    if a.family_paf:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'copies_truth'))
        import family_correction as FC
        ex, loc = FC.exons_of(a.gtf); psv = FC.psv_sites(a.family_paf, ex, loc)
        _W['FC'] = FC; _W['psv'] = lambda rep: psv.get(FC.locus(rep, ex), set())
    if a.editing:           # chromosome and strand of each locus: the cache does not keep them
        _W['loc'] = {m.group(1): (f[0], f[6]) for f in (l.split('\t') for l in open(a.gtf) if not l.startswith('#')) if len(f) > 8 and f[2] == 'transcript' for m in [re.search(r'gene_id "([^"]+)"', f[8])] if m}
    order = sorted(range(len(units)), key=lambda i: -len(units[i][3]))          # largest groups first, so the pool balances
    if a.threads > 1 and len(units) > 1:
        with multiprocessing.get_context('fork').Pool(a.threads) as pool: res = dict(zip(order, pool.map(_decide_unit, order, chunksize=1)))
    else: res = {i: _decide_unit(i) for i in order}
    n = 0
    with open(a.out + '.tmp', 'w') as w:
        w.write('group\tloci\tread_at\tcandidate\treads\talleles\tp\tambiguous_reads\tread_names\tisoform\n')
        for i in range(len(units)): w.writelines(res[i][0]); n += len(res[i][0])
    os.replace(a.out + '.tmp', a.out)
    sk = [l for i in range(len(units)) for l in res[i][1]]; skp = re.sub(r'\.tsv$', '', a.out) + '.skipped.tsv'
    with open(skp + '.tmp', 'w') as w: w.write('group\tloci\tread_at\tisoform\treads\tsites\tpatterns\treason\n'); w.writelines(sk)
    os.replace(skp + '.tmp', skp)
    if a.editing:
        edp = re.sub(r'\.tsv$', '', a.out) + '.editing.tsv'
        with open(edp + '.tmp', 'w') as w: w.write('group\tlocus\tisoform\tchrom\tsite\tstrand\treads_with_G\treads_of_the_other_form\n'); w.writelines(l for i in range(len(units)) for l in res[i][2])
        os.replace(edp + '.tmp', edp)
    print(f'recurrence_test: {ngroups} groups, {n} sequences kept' + (f', {len(sk)} isoforms not tested as hypervariable ({skp})' if sk else '') + f' -> {a.out}')

_W = {}

def _decide_unit(i):
    """the decisions of one locus read (independent of every other: run in parallel) -> its output lines"""
    a = _W['a']; k, loci, rep, rd, mult = _W['units'][i]
    iso, amb_iso = by_isoform({q: v[2] for q, v in rd.items()})
    reads = {q: v[:2] for q, v in rd.items()}
    FC = _W.get('FC')
    if FC: reads = FC.arm_p(reads, _W['psv'](rep), 10, 0.1)
    cands = []; amb = len(amb_iso); skipped = []; edited = []
    pools = [(ci, ch, None) for ci, ch in enumerate(sorted(iso), 1)]
    if a.partial_reads:         # register 2318: a read fitting several isoforms is tested on the span such reads cover, with the reads of those isoforms
        pools += [(f'P{pi}', (set(qs), hr), qs) for pi, (c, qs, hr) in enumerate(partial_pools({q: v[2] for q, v in rd.items()}, iso), 1)]
    for ci, ch, part in pools:           # one decision per isoform (intron chain)
        if part is None: r = {q: reads[q] for q in iso[ch]}
        else:
            lo = min(s for q in part for s, _ in reads[q][1]); hi = max(e for q in part for _, e in reads[q][1])
            r = {q: clip(reads[q], lo, hi) for q in part + ch[1]}; r = {q: v for q, v in r.items() if v[1]}
        if FC and part is None: r = FC.arm_c(r, mult)
        cs, am, st = decide(r, mult, a.alpha, a.min_test_ratio, a.max_patterns) if r is not None else (None, a.max_patterns + 1, ())
        if cs is None: skipped.append(f"{k}\t{loci}\t{rep}\t{ci}\t{len(r or ())}\t{len(st)}\t{am}\thypervariable: more than {a.max_patterns} distinct variant patterns in one isoform\n"); continue
        if part is None: amb += am
        loc = a.editing and (_W['loc'].get(rep) or _W['loc'].get(re.sub(r'\.\d+$', '', rep)))          # a split locus is named GENE.N
        if loc and cs:          # RNA editing (register 2011): edited forms join the sequence they differ from only at A>G sites
            import pysam
            F = _W.get('F') or _W.setdefault('F', pysam.FastaFile(a.fasta)); c, st = loc
            cs, ed = fold_edited(cs, ag_keys(cs, lambda p: F.fetch(c, p, p + 1).upper(), st == '-', a.editing_change), a.editing)
            edited += [f'{k}\t{rep}\t{ci}\t{c}\t{x[0] + 1}\t{st}\t{n}\t{m}\n' for x, n, m in ed]
        for x in cs: x['iso'] = ci
        if part is not None and a.partial_reads == 'joined': cs = join_equal(cs)
        if part is not None and a.partial_reads == 'compatible': cs = join_compatible(cs)
        if part is not None:            # the isoforms' reads lend the test its power; the row lists the partial reads only
            for x in cs: x['reads'] = [q for q in x['reads'] if q in ch[0]]
            amb -= sum(len(x['reads']) for x in cs if len(x['reads']) >= a.min_reads)
        cands += [x for x in cs if len(x['reads']) >= a.min_reads]
    out = []
    for n, cd in enumerate(sorted(cands, key=lambda x: -len(x['reads'])), 1):      # n, not i: i is this function's unit index
        al = ','.join(f'{x[0] + 1}{x[1]}{x[2]}' for x in sorted(cd['pat']) if cd['pat'][x]) or 'reference'
        out.append(f"{k}\t{loci}\t{rep}\t{n}\t{len(cd['reads'])}\t{al}\t{'NA' if cd['p'] is None else format(cd['p'], '.3g')}\t{amb}\t{','.join(cd['reads'])}\t{cd['iso']}\n")
    return out, skipped, edited

def homopolymer(F, c, pos):
    """length of the run of one base the genome has at pos (0-based), read within 20 bases either side"""
    seq = F.fetch(c, max(0, pos - 20), pos + 21).upper(); i = min(20, pos); b = seq[i] if i < len(seq) else 'N'; u = 1; j = i + 1
    while j < len(seq) and seq[j] == b: u += 1; j += 1
    j = i - 1
    while j >= 0 and seq[j] == b: u += 1; j -= 1
    return u

def _collect_group(k):
    """the tied reads of one group, read at as many of its loci as it takes to cover them -> [(group, loci, locus, reads, mult)]"""
    import pysam
    a = _W['a']; meta, sets, groups, gr = _W['meta'], _W['sets'], _W['groups'], _W['gr']
    B = _W.get('cB') or _W.setdefault('cB', pysam.AlignmentFile(a.bam)); F = _W.get('cF') or _W.setdefault('cF', pysam.FastaFile(a.fasta)); units = []      # one handle per worker, not one per group; keys of its own (the parent may run this before forking the workers that keep 'F')
    left = set(gr[k])
    while len(left) >= a.min_reads:
        reach = collections.Counter(g for q in left for g in sets[q]); rep = max(sorted(reach), key=lambda g: reach[g])
        c, s, e, st = meta[rep][:4]; reads = {}; ln = {}
        for r in B.fetch(c, s - 1, e):
            q = r.query_name
            if r.is_unmapped or r.is_supplementary or q not in left or rep not in sets[q]: continue
            if r.is_secondary and r.get_tag('ms') != E.G_TIES.get(q): continue
            if E.tx_strand(r) != st and st in '+-': continue
            if q not in reads or r.query_alignment_length > ln[q]: reads[q] = (*variants(r), introns(r)); ln[q] = r.query_alignment_length
        left -= {q for q in left if rep in sets[q]}
        if not reads: continue
        mult = {x: homopolymer(F, c, x[0]) for x in {x for v in reads.values() for x in v[0] if x[1] in 'ID'}}
        units.append((k, ','.join(sorted(groups[k])), rep, reads, mult))
    return units

def signature(a):
    """what the collected reads depend on: the four inputs (size and time) and the read floor of the collection"""
    return TT.stamp(a.gtf, a.bam, a.tab, a.fasta) + [a.min_reads, 'v1']

def cache_ok(d, sig):
    """a cache is used only when it was made from the same inputs: anything else is collected again (a stale cache would
    give another sample's sequences)"""
    return d.get('signature') == sig

def collect(a):
    """The costly half (two passes over the BAM): groups of tied loci and, per locus read, each tied read's differences,
    aligned blocks and intron chain. With --cache PATH it is written there and reused by any later run on
    the same inputs, so another --alpha or --editing takes seconds. -> [(group, loci, locus read at, reads, mult)], groups"""
    import pickle
    if a.cache and os.path.exists(a.cache):
        try:
            with open(a.cache, 'rb') as f: d = pickle.load(f)
            if cache_ok(d, signature(a)):
                print(f'recurrence_test: reads taken from the cache {a.cache}', file=sys.stderr); return d['units'], d['groups']
            print(f'recurrence_test: cache {a.cache} is for other inputs; collecting again', file=sys.stderr)
        except Exception as e: print(f'recurrence_test: cache {a.cache} unreadable ({e}); collecting again', file=sys.stderr)
    meta, sets, groups, gr = TT.tie_groups(a.gtf, a.bam, a.tab, a.threads, a.ties)
    _W.update(meta=meta, sets=sets, groups=groups, gr=gr, a=a)
    keys = sorted(groups, key=lambda k: (meta[k][0], meta[k][1])); big = sorted(keys, key=lambda k: -len(gr[k]))
    if a.threads > 1 and len(keys) > 1:
        with multiprocessing.get_context('fork').Pool(a.threads) as pool: got = dict(zip(big, pool.map(_collect_group, big, chunksize=1)))
    else: got = {k: _collect_group(k) for k in big}
    units = [u for k in keys for u in got[k]]
    if a.cache:
        with open(a.cache + '.tmp', 'wb') as f: pickle.dump({'signature': signature(a), 'units': units, 'groups': len(groups)}, f, protocol=4)
        os.replace(a.cache + '.tmp', a.cache)
    return units, len(groups)

if __name__ == '__main__':
    main()
