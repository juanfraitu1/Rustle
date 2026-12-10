#!/usr/bin/env python3
"""Row 2214: compare the haplotype reports of two samples (hap_phase.py report ... --extra, both on the SAME gene models).
    hap_compare.py same A_PREFIX B_PREFIX OUT.tsv       one individual: haplotypes matched by the alleles at shared phased sites
    hap_compare.py across A_PREFIX B_PREFIX OUT.tsv     two individuals: allele-specific or not per sample, pooled differential usage
    hap_compare.py models A.gtf B.gtf [...] > MERGED.gtf  gene models for a comparison: the samples' genes, overlapping spans joined
    hap_compare.py windows JUNCTIONS.tsv REF.fa TAG > windows.fa     the two ends (200 bp each) of every junction call
    hap_compare.py placed WINDOWS.paf                   junctions with both ends on the other genome
    hap_compare.py discord A B C                        amendment 1: genes where a shared site is phased the other way, each pair, third sample as referee
    hap_compare.py power A B                            amendment 1: calls of one sample not called in the other: absent there, or too shallow to say
    hap_compare.py depth A B                            amendment 1: the differential test by depth
    hap_compare.py follow A1 A2 B1 B2                   row 2215: individuals A, B x tissues 1, 2: differential junctions that follow the tissue, the individual, neither
    hap_compare.py crossuse WINDOWS.cigar.paf OWN_PREFIX OTHER_PREFIX OUT.tsv   row 2215: usage of the junctions two species' samples both use (windows from OWN.hap.usage.tsv)
    hap_compare.py lifted WINDOWS.cigar.paf OTHER_PREFIX   amendment 1: placed calls whose intron is a used junction of the other species (minimap2 -c)
    hap_compare.py --selftest
Rules and bars: docs/PREREG_haplotype_compare_2026-12-08.md."""
import sys, re, csv, collections
Q_MAX, D_MIN, D_REPEAT, MIN_SPAN = 0.05, 0.3, 0.15, 10


def bh(ps):
    n = len(ps); q = [0.0] * n; run = 1.0
    for r, i in reversed(list(enumerate(sorted(range(n), key=lambda i: ps[i]), 1))): run = min(run, ps[i] * n / r); q[i] = run
    return q


def load(prefix):
    rd = lambda x: csv.DictReader(open(f'{prefix}.hap.{x}.tsv'), delimiter='\t')
    sites = collections.defaultdict(dict)
    for r in rd('sites'): sites[r['gene']][(r['position'], r['changed_base'])] = int(r['haplotype_of_changed_base'])
    two = {r['gene'] for r in rd('genes') if int(r['haplotype0_reads']) >= 5 and int(r['haplotype1_reads']) >= 5}
    use = {(r['gene'], r['chrom'], int(r['intron_start']), int(r['intron_end'])): tuple(int(r[k]) for k in ('used', 'spanning', 'used0', 'spanning0', 'used1', 'spanning1')) for r in rd('usage')}
    tested = {}
    for r in rd('junctions'): tested[(r['gene'], r['chrom'], int(r['intron_start']), int(r['intron_end']))] = (float(r['difference']), r['call'] == '1')
    return sites, two, use, tested


def match(a, b):
    """phased sites of one gene in two samples {(pos, base): haplotype} -> ('same' | 'swapped' | 'tie' | 'no_shared', shared, agreeing)"""
    k = set(a) & set(b); ag = sum(a[x] == b[x] for x in k)
    return ('no_shared' if not k else 'tie' if 2 * ag == len(k) else 'same' if 2 * ag > len(k) else 'swapped'), len(k), ag


def informative(ua, sa, ub, sb): return sa >= MIN_SPAN and sb >= MIN_SPAN and not (ua == sa and ub == sb) and not (ua == 0 and ub == 0)


def discordant(a, b):
    """shared phased sites of one gene in two samples -> (b flipped?, sorted positions [(pos, base, agrees)]) or None on an even split"""
    k = sorted(set(a) & set(b), key=lambda x: int(x[0])); ag = sum(a[x] == b[x] for x in k)
    if 2 * ag == len(k): return None
    flip = 2 * ag < len(k)
    return flip, [(int(x[0]), x, (a[x] == b[x]) != flip) for x in k]


def discord(pa, pb, pc):
    import statistics
    S = {n: load(p)[:2] for n, p in zip('ABC', (pa, pb, pc))}
    for x, y, z in ('ABC', 'ACB', 'BCA'):
        n = collections.Counter(); gmin = []; gmaj = []
        for g in S[x][1] & S[y][1]:
            a, b, c = S[x][0][g], S[y][0][g], S[z][0].get(g, {})
            if len(set(a) & set(b)) < 2: continue
            d = discordant(a, b)
            if d is None: n['even split'] += 1; continue
            flip, L = d; mi = [q for q in L if not q[2]]; ma = [q for q in L if q[2]]
            if not mi: n['all agree'] += 1; continue
            n['genes with a site the other way'] += 1; sw = sum(L[i][2] != L[i + 1][2] for i in range(len(L) - 1))
            n['shape: one site, at an end' if len(mi) == 1 and sw == 1 else 'shape: one site, inside' if len(mi) == 1 else 'shape: a block (one switch point)' if sw == 1 else 'shape: scattered'] += 1
            gmin += [min(abs(q[0] - m[0]) for m in ma) for q in mi]
            if len(ma) > 1: gmaj += [min(abs(q[0] - m[0]) for m in ma if m is not q) for q in ma]
            ref = [c[q[1]] == a[q[1]] for q in ma if q[1] in c]          # referee oriented on the sites x and y agree on
            for q in mi:
                if q[1] not in c or not ref or 2 * sum(ref) == len(ref): n['site: referee cannot say'] += 1
                else: n[f'site: referee sides with {x}' if (c[q[1]] == a[q[1]]) == (2 * sum(ref) > len(ref)) else f'site: referee sides with {y}'] += 1
        print(f'== {x} v {y}, referee {z}'); [print(k, v) for k, v in sorted(n.items())]
        print(f'distance to the nearest agreeing site, median: sites the other way {statistics.median(gmin) if gmin else "NA"}, agreeing sites {statistics.median(gmaj) if gmaj else "NA"}')


def power(pa, pb):
    A, B = load(pa), load(pb)
    for (_, _, _, ja), (_, _, ub, jb), lab in ((A, B, 'A calls in B'), (B, A, 'B calls in A')):
        n = collections.Counter()
        for k, (d, call) in ja.items():
            if not call or k not in jb or jb[k][1]: continue
            v = ub[k]; d2 = abs(jb[k][0])
            n['absent at adequate depth (>= 20 spanning reads per haplotype, difference < 0.1)' if min(v[3], v[5]) >= 20 and d2 < 0.1 else 'a difference >= 0.15 is there, below the call bar' if d2 >= 0.15 else 'too shallow or in between'] += 1
        print(f'== {lab}, tested without a call: {sum(n.values())}'); [print(k, v) for k, v in sorted(n.items())]


def depth(pa, pb):
    (_, _, ua, _), (_, _, ub, _) = load(pa), load(pb); P = {k: (ua[k][0], ua[k][1], ub[k][0], ub[k][1]) for k in set(ua) & set(ub)}
    calls = {k for k, *_ in differential([(k, *v) for k, v in sorted(P.items())])[0]}; b = lambda v: '10-19' if min(v[1], v[3]) < 20 else '20-49' if min(v[1], v[3]) < 50 else '50+'
    T = collections.Counter(b(v) for v in P.values() if informative(*v)); C = collections.Counter(b(P[k]) for k in calls)
    for x in ('10-19', '20-49', '50+'): print(f'spanning reads in the shallower sample {x}: {C[x]} of {T[x]} = {C[x] / max(1, T[x]):.5f}')
    u = [(P[k][0] / P[k][1], P[k][2] / P[k][3]) for k in calls]
    print(f'calls {len(calls)} in {len({k[0] for k in calls})} genes; on / off (usage < 0.05 in one, > 0.5 in the other) {sum(min(x) < 0.05 and max(x) > 0.5 for x in u)}; difference >= 0.5: {sum(abs(x[0] - x[1]) >= 0.5 for x in u)}')


def boundary(f, at=100):
    """PAF record with cg:Z -> target coordinate of the gap before query base `at`, or None when the alignment does not cross it"""
    ql, qs, qe, ts = int(f[1]), int(f[2]), int(f[3]), int(f[7]); cg = next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))
    q, want = (qs, at) if f[4] == '+' else (ql - qe, ql - at); t = ts
    if not q <= want <= q + (qe - qs): return None
    for m in re.finditer(r'(\d+)([MIDN=X])', cg):
        l, o = int(m[1]), m[2]
        if o in 'M=X':
            if q + l >= want: return t + want - q
            q += l; t += l
        elif o == 'I':
            if q + l >= want: return t
            q += l
        else: t += l
    return t


def lifted(paf, other, pairs=None):
    use = collections.defaultdict(dict); _, _, u, j = load(other)
    for k, v in u.items(): use[k[1]][(k[2], k[3])] = (v, j.get(k))
    best = {}
    for l in open(paf):
        f = l.rstrip('\n').split('\t')
        if int(f[11]) >= 20 and (f[0] not in best or int(f[9]) > int(best[f[0]][9])): best[f[0]] = f
    n = collections.Counter(); near = {c: collections.defaultdict(list) for c in use}
    for c, U in use.items():
        for x, y in U: near[c][x // 8].append((x, y))
    for q in sorted({x[:-2] for x in best}):
        L, R = best.get(q + '|L'), best.get(q + '|R')
        if not L or not R or L[5] != R[5] or L[4] != R[4]: continue
        a, b = boundary(L), boundary(R)
        if a is None or b is None: n['placed, an end not across the boundary'] += 1; continue
        s, e = min(a, b) + 1, max(a, b); n['placed with both boundaries'] += 1; U = use.get(L[5], {})
        hit = (s, e) if (s, e) in U else next(((x, y) for k in (s // 8 - 1, s // 8, s // 8 + 1) for x, y in near.get(L[5], {}).get(k, ()) if abs(x - s) <= 3 and abs(y - e) <= 3), None)
        if pairs is not None and hit: pairs.append((q, L[5], hit, U[hit][0]))
        if not hit: n['not a used junction there (or its gene has no table row)'] += 1; continue
        n['a used junction of the other species' + (' (exact)' if hit == (s, e) else ' (within 3 bp)')] += 1; v, t = U[hit]
        n['  of them tested for allele-specific use there'] += t is not None; n['  of them called there'] += bool(t and t[1]); n['  of them usage >= 0.1 there'] += v[0] / v[1] >= 0.1
    [print(k, v) for k, v in sorted(n.items())]


def crossuse(paf, own, other, out):
    """row 2215: usage of the junctions both species' samples use. PAF = windows of OWN's usage table on the other genome (minimap2 -c)"""
    pairs = []; print('== placement of the junctions with >= 10 spanning reads'); lifted(paf, other, pairs); ua = load(own)[2]; P = {}
    for q, c, hit, v in pairs:
        _, g, ch, s, e = q.split('|'); k = (g, ch, int(s) + 1, int(e))
        if k in ua: P[(*k, c, *hit)] = (ua[k][0], ua[k][1], v[0], v[1])
    calls = {k: d for k, p_, q_, d in differential([(k, *v) for k, v in sorted(P.items())])[0]}; b = lambda v: '10-19' if min(v[1], v[3]) < 20 else '20-49' if min(v[1], v[3]) < 50 else '50+'
    T = collections.Counter(b(v) for v in P.values() if informative(*v)); C = collections.Counter(b(P[k]) for k in calls)
    with open(out, 'w') as w:
        w.write('gene\tchrom\tintron_start\tintron_end\tother_chrom\tother_intron_start\tother_intron_end\tused\tspanning\tother_used\tother_spanning\tdifferential\n')
        for k, v in sorted(P.items()): w.write('\t'.join(map(str, (*k, *v, int(k in calls)))) + '\n')
    print(f'== usage: junctions both use {len(P)}, tested {sum(T.values())}, differential {len(calls)} = {len(calls) / max(1, sum(T.values())):.5f} in {len({k[0] for k in calls})} genes; difference >= 0.5: {sum(abs(d) >= 0.5 for d in calls.values())}')
    for x in ('10-19', '20-49', '50+'): print(f'spanning reads in the shallower sample {x}: {C[x]} of {T[x]} = {C[x] / max(1, T[x]):.5f}')


def follow(a1, a2, b1, b2):
    """row 2215 part 1: individuals a, b x tissues 1, 2 on the SAME gene models. Does a differential junction follow the tissue or the individual?"""
    U = {n: load(p)[2] for n, p in zip(('a1', 'a2', 'b1', 'b2'), (a1, a2, b1, b2))}
    P = {'T_a': ('a1', 'a2'), 'T_b': ('b1', 'b2'), 'I_1': ('a1', 'b1'), 'I_2': ('a2', 'b2')}; C = {}; T = {}; D = {}
    for n, (x, y) in P.items():
        pr = [(k, U[x][k][0], U[x][k][1], U[y][k][0], U[y][k][1]) for k in sorted(set(U[x]) & set(U[y]))]
        C[n] = {k: d for k, _, _, d in differential(pr)[0]}; T[n] = {k for k, *v in pr if informative(*v)}; D[n] = {k: ub / sb - ua / sa for k, ua, sa, ub, sb in pr if sa and sb}
        print(f'{n} ({x} v {y}): differential {len(C[n])} of {len(T[n])} = {len(C[n]) / max(1, len(T[n])):.5f}')
    called = set().union(*C.values()); comp = set.intersection(*T.values()); n = collections.Counter(); m = collections.Counter()
    both = lambda p, q, k: k in C[p] and k in C[q] and C[p][k] * C[q][k] > 0
    for k in called:
        if k not in comp: n['called somewhere, not testable in all four pairs'] += 1; continue
        t, i = both('T_a', 'T_b', k), both('I_1', 'I_2', k); anyT, anyI = k in C['T_a'] or k in C['T_b'], k in C['I_1'] or k in C['I_2']
        n['follows the tissue (both tissue pairs, no individual pair)' if t and not anyI else 'follows the individual (both individual pairs, no tissue pair)' if i and not anyT else 'both tissue pairs and both individual pairs' if t and i else 'neither (one pair only, or mixed)'] += 1
        et, ei = abs(D['T_a'][k] + D['T_b'][k]) / 2, abs(D['I_1'][k] + D['I_2'][k]) / 2
        m['by size: tissue (mean tissue difference >= 0.2, individual < 0.1)' if et >= 0.2 and ei < 0.1 else 'by size: individual (mean individual difference >= 0.2, tissue < 0.1)' if ei >= 0.2 and et < 0.1 else 'by size: neither'] += 1
    print(f'junctions testable in all four pairs {len(comp)}; called in at least one pair {len(called)}')
    for c in (n, m): [print(k, v) for k, v in sorted(c.items())]


def differential(pairs):
    """[(key, uA, sA, uB, sB)] -> calls [(key, p, q, difference)] of the informative tests, number tested"""
    from scipy.stats import fisher_exact
    T = [(k, fisher_exact([[ua, sa - ua], [ub, sb - ub]])[1], ub / sb - ua / sa) for k, ua, sa, ub, sb in pairs if informative(ua, sa, ub, sb)]
    qs = bh([t[1] for t in T])
    return [(k, p, q, d) for (k, p, d), q in zip(T, qs) if q < Q_MAX and abs(d) >= D_MIN], len(T)


def same(pa, pb, out):
    from scipy.stats import fisher_exact
    (sa, ta, ua, ja), (sb, tb, ub, jb) = load(pa), load(pb); n = collections.Counter(); sw = {}
    for g in ta & tb:
        st, k, ag = match(sa[g], sb[g]); n['genes with two haplotypes in both'] += 1; n['match ' + st] += 1
        if st in ('same', 'swapped'): sw[g] = st == 'swapped'
        if k >= 2: n['genes with >= 2 shared sites'] += 1; n['of them all sites agree'] += ag in (0, k)
    n['matched'] = len(sw)
    B = lambda k: None if k not in ub else ub[k] if not sw.get(k[0]) else ub[k][:2] + ub[k][4:6] + ub[k][2:4]          # B's haplotypes in A's numbering
    for A_, B_, uA, uB, lab in ((ja, jb, ua, ub, 'A in B'), (jb, ja, ub, ua, 'B in A')):
        for k, (d, call) in A_.items():
            if not call: continue
            n[f'calls {lab}'] += 1
            if k[0] not in sw or k not in uB: n[f'calls {lab}: gene not matched or junction absent'] += 1; continue
            v = uB[k]; s = -1 if sw[k[0]] else 1
            if not v[3] or not v[5]: n[f'calls {lab}: not testable'] += 1; continue
            n[f'calls {lab}: testable'] += 1; d2 = s * (v[4] / v[5] - v[2] / v[3])
            n[f'calls {lab}: repeated'] += fisher_exact([[v[2], v[3] - v[2]], [v[4], v[5] - v[4]]])[1] < 0.05 and d2 * d > 0 and abs(d2) >= D_REPEAT
    keys = sorted(set(ua) & set(ub)); pooled, npool = differential([(k, ua[k][0], ua[k][1], ub[k][0], ub[k][1]) for k in keys])
    hk = [k for k in keys if k[0] in sw]; byhap, nhap = differential([((k, h), ua[k][2 + 2 * h], ua[k][3 + 2 * h], B(k)[2 + 2 * h], B(k)[3 + 2 * h]) for k in hk for h in (0, 1)])
    dp = {k: (p, q, d) for k, p, q, d in pooled}; dh = {k: (p, q, d) for k, p, q, d in byhap}
    with open(out, 'w') as w:
        w.write('gene\tchrom\tintron_start\tintron_end\thaplotypes_matched\tA_used0\tA_spanning0\tA_used1\tA_spanning1\tB_used0\tB_spanning0\tB_used1\tB_spanning1\tA_call\tB_call\tdifferential_pooled\tdifferential_haplotype0\tdifferential_haplotype1\n')
        for k in keys:
            m = k[0] in sw; b = B(k) if m else ub[k]; na = ['NA'] * 4
            w.write('\t'.join(map(str, (*k, int(m), *(ua[k][2:] if m else na), *(b[2:] if m else na), int(ja.get(k, (0, 0))[1]), int(jb.get(k, (0, 0))[1]), int(k in dp), int((k, 0) in dh), int((k, 1) in dh)))) + '\n')
    for k in sorted(n): print(k, n[k])
    t2 = n['genes with two haplotypes in both']
    print(f"M1 matched {n['matched']} of {t2} = {n['matched'] / max(1, t2):.3f}; M1b all shared sites agree {n['of them all sites agree']} of {n['genes with >= 2 shared sites']} = {n['of them all sites agree'] / max(1, n['genes with >= 2 shared sites']):.3f}")
    for lab in ('A in B', 'B in A'): print(f"R1 repeat {lab}: {n[f'calls {lab}: repeated']} of {n[f'calls {lab}: testable']} testable = {n[f'calls {lab}: repeated'] / max(1, n[f'calls {lab}: testable']):.3f} (calls {n[f'calls {lab}']})")
    print(f'D1 differential pooled: {len(pooled)} of {npool} = {len(pooled) / max(1, npool):.5f}; per haplotype: {len(byhap)} of {nhap} = {len(byhap) / max(1, nhap):.5f}')


def across(pa, pb, out):
    (_, _, ua, ja), (_, _, ub, jb) = load(pa), load(pb); n = collections.Counter()
    for k in set(ja) | set(jb):
        ca, cb = ja.get(k, (0, False))[1], jb.get(k, (0, False))[1]
        if not ca and not cb: continue
        n['allele-specific in both' if ca and cb else ('only in ' + ('A' if ca else 'B') + (': tested in the other, no call' if k in (jb if ca else ja) else ': not testable in the other'))] += 1
    n['tested in both'] = len(set(ja) & set(jb)); n['calls A'] = sum(c for _, c in ja.values()); n['calls B'] = sum(c for _, c in jb.values())
    keys = sorted(set(ua) & set(ub)); pooled, npool = differential([(k, ua[k][0], ua[k][1], ub[k][0], ub[k][1]) for k in keys]); dp = {k: d for k, p, q, d in pooled}
    with open(out, 'w') as w:
        w.write('gene\tchrom\tintron_start\tintron_end\tA_used\tA_spanning\tB_used\tB_spanning\tA_tested\tA_call\tB_tested\tB_call\tdifferential_pooled\tdifference_B_minus_A\n')
        for k in keys: w.write('\t'.join(map(str, (*k, *ua[k][:2], *ub[k][:2], int(k in ja), int(ja.get(k, (0, 0))[1]), int(k in jb), int(jb.get(k, (0, 0))[1]), int(k in dp), format(dp[k], '.3f') if k in dp else 'NA'))) + '\n')
    for k in sorted(n): print(k, n[k])
    print(f'D2 differential pooled: {len(pooled)} of {npool} = {len(pooled) / max(1, npool):.5f}; junctions in both usage tables {len(keys)}, only A {len(set(ua) - set(ub))}, only B {len(set(ub) - set(ua))}')


def models(gtfs):
    """transcript spans of several assemblies -> [(chrom, start, end)] with overlapping spans joined (strand ignored: a haplotype belongs to the place)"""
    sp = collections.defaultdict(list)
    for g in gtfs:
        for l in open(g):
            f = l.split('\t', 5)
            if len(f) > 4 and f[2] == 'transcript': sp[f[0]].append((int(f[3]), int(f[4])))
    out = []
    for c in sorted(sp):
        cur = None
        for a, b in sorted(sp[c]):
            if cur and a <= cur[1]: cur[1] = max(cur[1], b)
            else: cur = [a, b]; out.append((c, cur))
    return [(c, a, b) for c, (a, b) in out]


def main():
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert match({('5', 'A'): 0, ('9', 'C'): 1}, {('5', 'A'): 1, ('9', 'C'): 0, ('7', 'G'): 0}) == ('swapped', 2, 0) and match({('5', 'A'): 0}, {}) == ('no_shared', 0, 0) and match({('5', 'A'): 0, ('9', 'C'): 1}, {('5', 'A'): 0, ('9', 'C'): 0})[0] == 'tie'
        c, nt = differential([('x', 2, 100, 90, 100), ('y', 50, 100, 52, 100), ('z', 100, 100, 100, 100), ('w', 1, 5, 5, 5)]); assert nt == 2 and [k for k, *_ in c] == ['x']
        assert bh([0.01, 0.04, 0.03]) == [0.03, 0.04, 0.04]
        d = discordant({('5', 'A'): 0, ('9', 'C'): 1, ('20', 'G'): 0}, {('5', 'A'): 1, ('9', 'C'): 0, ('20', 'G'): 0}); assert d[0] and [x[2] for x in d[1]] == [True, True, False]
        assert boundary('q 200 0 200 + t 9 1000 1200 0 0 60 cg:Z:50M5D150M'.split()) == 1105 and boundary('q 200 0 200 - t 9 1000 1200 0 0 60 cg:Z:200M'.split()) == 1100 and boundary('q 200 120 200 + t 9 0 80 0 0 60 cg:Z:80M'.split()) is None
        import tempfile, io, contextlib
        with tempfile.TemporaryDirectory() as d:          # junction 1 differs by tissue, junction 2 by individual
            for name, u1, u2 in (('a1', 5, 90), ('a2', 90, 90), ('b1', 5, 5), ('b2', 90, 5)):
                open(f'{d}/{name}.hap.sites.tsv', 'w').write('gene\tposition\tchanged_base\thaplotype_of_changed_base\n'); open(f'{d}/{name}.hap.genes.tsv', 'w').write('gene\thaplotype0_reads\thaplotype1_reads\n')
                open(f'{d}/{name}.hap.junctions.tsv', 'w').write('gene\tchrom\tintron_start\tintron_end\tdifference\tcall\n')
                open(f'{d}/{name}.hap.usage.tsv', 'w').write('gene\tchrom\tintron_start\tintron_end\tused\tspanning\tused0\tspanning0\tused1\tspanning1\n' + f'g\tc\t1\t9\t{u1}\t100\t0\t0\t0\t0\ng\tc\t20\t30\t{u2}\t100\t0\t0\t0\t0\n')
            b = io.StringIO()
            with contextlib.redirect_stdout(b): follow(*(f'{d}/{x}' for x in ('a1', 'a2', 'b1', 'b2')))
            assert 'follows the tissue (both tissue pairs, no individual pair) 1' in b.getvalue() and 'follows the individual (both individual pairs, no tissue pair) 1' in b.getvalue(), b.getvalue()
        with tempfile.TemporaryDirectory() as d:
            open(d + '/a', 'w').write('c1\tx\ttranscript\t10\t50\t.\t+\t.\tg\nc1\tx\texon\t10\t50\t.\t+\t.\tg\nc1\tx\ttranscript\t200\t300\t.\t-\t.\tg\n'); open(d + '/b', 'w').write('c1\tx\ttranscript\t40\t90\t.\t-\t.\tg\nc2\tx\ttranscript\t5\t9\t.\t+\t.\tg\n')
            assert models([d + '/a', d + '/b']) == [('c1', 10, 90), ('c1', 200, 300), ('c2', 5, 9)]
        print('hap_compare selftest ok'); return
    if a[0] == 'models':
        for c, s, e in models(a[1:]): print(f'{c}\thapcompare\ttranscript\t{s}\t{e}\t.\t.\t.\tgene_id "{c}:{s}-{e}"; transcript_id "{c}:{s}-{e}";')
        return
    if a[0] in ('discord', 'power', 'depth', 'lifted', 'crossuse', 'follow'): return globals()[a[0]](*a[1:])
    if a[0] == 'same': same(*a[1:4])
    elif a[0] == 'across': across(*a[1:4])
    elif a[0] == 'windows':
        import pysam
        F = pysam.FastaFile(a[2])
        for r in csv.DictReader(open(a[1]), delimiter='\t'):
            if r.get('call', '1') != '1' or int(r.get('spanning', MIN_SPAN)) < MIN_SPAN: continue          # a usage table: every intron with >= 10 spanning reads
            s, e = int(r['intron_start']) - 1, int(r['intron_end'])
            for side, p in (('L', s), ('R', e)): print(f">{a[3]}|{r['gene']}|{r['chrom']}|{s}|{e}|{side}\n{F.fetch(r['chrom'], max(0, p - 100), p + 100)}")
    elif a[0] == 'placed':
        best = {}
        for l in open(a[1]):
            f = l.split('\t')
            if f[0] not in best or int(f[9]) > best[f[0]][0]: best[f[0]] = (int(f[9]), int(f[11]), f[5], f[4], int(f[7]))
        J = collections.defaultdict(dict); n = collections.Counter()
        for q, v in best.items(): J[q[:-2]][q[-1]] = v
        for l in open(a[2]) if len(a) > 2 else ():          # the window names, so that junctions with no alignment are counted
            if l[0] == '>': J[l[1:-3]]
        for j, v in J.items():
            L, R = v.get('L'), v.get('R'); s, e = map(int, j.split('|')[3:5]); n['junctions'] += 1
            if not L or not R: n['an end not aligned'] += 1
            elif L[1] < 20 or R[1] < 20: n['an end aligned at mapping quality < 20'] += 1
            elif L[2] != R[2] or L[3] != R[3]: n['ends on different sequences or strands'] += 1
            elif not 0.5 * (e - s) <= abs(R[4] - L[4]) <= 2 * (e - s): n['ends at another distance (not within 0.5-2 x)'] += 1
            else: n['placed'] += 1
        for k in sorted(n): print(k, n[k])
        print(f"P3 placed {n['placed']} of {n['junctions']} = {n['placed'] / max(1, n['junctions']):.3f}")


if __name__ == '__main__': main()
