#!/usr/bin/env python3
"""Row 2211 part B (docs/PREREG_effective_pool_2026-12-08.md): how far behind the primary on ms is a secondary still at a
place the molecule can come from, and what does counting the read there cost.

    pool_truth.py READS.tsv SEL.bam S1_TOTAL S2_TOTAL LABEL     inputs as ms_psv_truth.py (truth table of row 1785)
    pool_truth.py --selftest

Per judged read (status decidable or tie) with one primary P: every other alignment S at a locus of the truth table, once
per locus (its best ms); gap = ms(P) - ms(S). `true place` = S's locus is one of the read's origin loci.
Table 1: by gap bin, the secondaries, the share at a true place, and the same cumulated (the pool "within G").
Table 2: counting. Truth = the read belongs equally to its origin loci. A rule spreads the read equally over P and the
secondaries within G; error = total variation distance to the truth (0 = same, 1 = all weight at wrong places), mean over
reads. Counts are weighted to the sample like row 2002's; [n] = sampled."""
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ms_psv_truth import locus_index
EDGES = (0, 3, 5, 10, 20, 50, 100); BINS = ('below P', '0', '1-3', '4-5', '6-10', '11-20', '21-50', '51-100', '> 100')
def gb(d):
    if d < 0: return BINS[0]
    for i, e in enumerate(EDGES):
        if d <= e: return BINS[i + 1]
    return BINS[-1]
RULES = (('primary only', None),) + tuple((f'P + within {g}', g) for g in EDGES) + (('P + every secondary', 10 ** 9),)

def tv(places, org):
    """total variation distance between equal weight on `places` and equal weight on `org` (sets of locus indices)"""
    return 0.5 * sum(abs((i in places) / len(places) - (i in org) / len(org)) for i in places | org)

def read_rows(ip, others, org):
    """ip = P's locus, others = {locus: gap} (P's own locus left out), org = origin set ->
    ([(bin, true place)], {rule: error})"""
    sec = [(gb(g), i in org) for i, g in others.items()]
    err = {name: tv({ip} | ({i for i, g in others.items() if g <= G} if G is not None else set()), org) for name, G in RULES}
    return sec, err

def main(tsv, bam, n1, n2, lab):
    import pysam
    rows = {f[0]: f for f in (l.rstrip('\n').split('\t') for l in open(tsv)) if f[0] != 'read' and f[1] != 'S0'}
    took = collections.Counter(f[1] for f in rows.values()); w = {'S1': int(n1) / took['S1'], 'S2': int(n2) / took['S2']}
    cur = None; recs = []; C = collections.Counter(); N = collections.Counter(); E = collections.Counter(); T = collections.Counter(); skipped = collections.Counter()
    def flush():
        f = rows.get(cur)
        if f is None or f[3] not in ('decidable', 'tie'): return
        P = [r for r in recs if r[0]]
        if len(P) != 1: skipped['no single primary'] += 1; return
        P = P[0]; loci = []
        for x in f[6].split(';'):
            i, c, se, _ = x.split(':', 3); a, b = se.split('-'); loci.append((int(i), c, int(a) - 1, int(b)))
        org = {int(i) for i in f[5].split(',') if i}; ip = locus_index(loci, P)
        if ip is None or not org: skipped['P is not a locus of the truth table, or no origin'] += 1; return
        others = {}
        for r in recs:
            if r[0]: continue
            i = locus_index(loci, r)
            if i is None: skipped['a secondary outside the truth table (alignments)'] += 1; continue
            if i != ip: others[i] = min(others.get(i, 10 ** 9), P[1] - r[1])
        sec, err = read_rows(ip, others, org); x = w[f[1]]
        for b, ok in sec: C[b, ok] += x; N[b] += 1
        tied = any(g <= 0 for g in others.values())
        for grp in ('all reads',) + (('reads with an exact tie',) if tied else ()):
            T[grp] += x; T[grp, 'P true'] += x * (ip in org)
            for name, e in err.items(): E[grp, name] += x * e
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if r.is_unmapped or r.is_supplementary: continue
        if r.query_name != cur:
            flush(); cur = r.query_name; recs = []
        recs.append((not r.is_secondary, r.get_tag('ms') if r.has_tag('ms') else 0, r.reference_name, r.reference_start, r.reference_end))
    flush()
    print(f'## {lab}: {T["all reads"]:.0f} judged reads (weights S1 {w["S1"]:.2f}, S2 {w["S2"]:.2f}); primary at a true place {T["all reads", "P true"] / T["all reads"]:.4f}; skipped {dict(skipped)}')
    print('ms gap to P\tsecondary places [n]\tat a true place\tshare\tcumulated places\tcumulated share at a true place')
    ct = ck = 0
    for b in BINS:
        t = C[b, True] + C[b, False]; ct += t; ck += C[b, True]
        if t: print(f'{b}\t{t:.0f} [{N[b]}]\t{C[b, True]:.0f}\t{C[b, True] / t:.3f}\t{ct:.0f}\t{ck / ct:.3f}')
    for grp in ('all reads', 'reads with an exact tie'):
        if not T[grp]: continue
        print(f'## counting error (mean total variation), {grp}: {T[grp]:.0f}')
        for name, _ in RULES: print(f'{name}\t{E[grp, name] / T[grp]:.4f}')

def selftest():
    assert [gb(x) for x in (-2, 0, 3, 4, 10, 11, 100, 101)] == ['below P', '0', '1-3', '4-5', '6-10', '11-20', '51-100', '> 100']
    assert tv({0}, {0}) == 0 and tv({1}, {0}) == 1 and tv({0, 1}, {0}) == 0.5 and tv({0}, {0, 1}) == 0.5 and tv({0, 1}, {0, 1}) == 0
    # P at locus 0; secondaries: locus 1 tied (true), locus 2 at gap 3 (false), locus 3 at gap 60 (false); origin {0, 1}
    sec, err = read_rows(0, {1: 0, 2: 3, 3: 60}, {0, 1})
    assert sorted(sec) == [('0', True), ('1-3', False), ('51-100', False)], sec
    assert err['primary only'] == 0.5 and err['P + within 0'] == 0 and abs(err['P + within 3'] - 1 / 3) < 1e-9 and err['P + within 50'] == err['P + within 3'] and err['P + every secondary'] == 0.5, err
    print('pool_truth selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    else: main(*sys.argv[1:])
