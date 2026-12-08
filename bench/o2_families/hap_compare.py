#!/usr/bin/env python3
"""Row 2214: compare the haplotype reports of two samples (hap_phase.py report ... --extra, both on the SAME gene models).
    hap_compare.py same A_PREFIX B_PREFIX OUT.tsv       one individual: haplotypes matched by the alleles at shared phased sites
    hap_compare.py across A_PREFIX B_PREFIX OUT.tsv     two individuals: allele-specific or not per sample, pooled differential usage
    hap_compare.py models A.gtf B.gtf [...] > MERGED.gtf  gene models for a comparison: the samples' genes, overlapping spans joined
    hap_compare.py windows JUNCTIONS.tsv REF.fa TAG > windows.fa     the two ends (200 bp each) of every junction call
    hap_compare.py placed WINDOWS.paf                   junctions with both ends on the other genome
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


def differential(pairs):
    """[(key, uA, sA, uB, sB)] -> calls [(key, p, q, difference)] of the informative tests, number tested"""
    from scipy.stats import fisher_exact
    T = [(k, fisher_exact([[ua, sa - ua], [ub, sb - ub]])[1], ub / sb - ua / sa) for k, ua, sa, ub, sb in pairs
         if sa >= MIN_SPAN and sb >= MIN_SPAN and not (ua == sa and ub == sb) and not (ua == 0 and ub == 0)]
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
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            open(d + '/a', 'w').write('c1\tx\ttranscript\t10\t50\t.\t+\t.\tg\nc1\tx\texon\t10\t50\t.\t+\t.\tg\nc1\tx\ttranscript\t200\t300\t.\t-\t.\tg\n'); open(d + '/b', 'w').write('c1\tx\ttranscript\t40\t90\t.\t-\t.\tg\nc2\tx\ttranscript\t5\t9\t.\t+\t.\tg\n')
            assert models([d + '/a', d + '/b']) == [('c1', 10, 90), ('c1', 200, 300), ('c2', 5, 9)]
        print('hap_compare selftest ok'); return
    if a[0] == 'models':
        for c, s, e in models(a[1:]): print(f'{c}\thapcompare\ttranscript\t{s}\t{e}\t.\t.\t.\tgene_id "{c}:{s}-{e}"; transcript_id "{c}:{s}-{e}";')
        return
    if a[0] == 'same': same(*a[1:4])
    elif a[0] == 'across': across(*a[1:4])
    elif a[0] == 'windows':
        import pysam
        F = pysam.FastaFile(a[2])
        for r in csv.DictReader(open(a[1]), delimiter='\t'):
            if r['call'] != '1': continue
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
