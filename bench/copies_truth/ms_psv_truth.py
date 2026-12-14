#!/usr/bin/env python3
"""Row 2204 part B (docs/PREREG_ms_metric_and_psv_2026-12-07.md): does a difference in ms mean PSVs can assign the read?

    ms_psv_truth.py READS.tsv SEL.bam S1_TOTAL S2_TOTAL LABEL     READS.tsv = neutral_truth.py's table (row 1785);
                                                                   SEL.bam = its reads, name-grouped, --eqx, with ms
    ms_psv_truth.py --selftest

Per read: P = the primary, R = the other alignment with the highest ms (the first on equal ms); lead = ms(P) - ms(R).
Votes (psv_labels.votes): read positions that are = at one place and X at the other; v_P, v_R; PSV call = the place with
more votes. Truth for the pair, from the table's origin loci: only P fits, only R fits, both fit, neither, unjudged.
Counts are weighted to the sample like row 2002's (as_ms_grid.py); [n] = sampled reads."""
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
from psv_labels import compact, votes
BINS = ('below a rival', '0', '1-5', '6-10', '> 10'); MARG = ('0', '1', '2', '>= 3')
def lb(d): return BINS[0] if d < 0 else BINS[1] if d == 0 else BINS[2] if d <= 5 else BINS[3] if d <= 10 else BINS[4]
def mb(m): return MARG[min(m, 3)]

def pair(recs):
    """recs [(is_primary, ms, chrom, start, end, cigartuples, reverse, read_length)] of one read -> (P, R, lead, v_P, v_R) or None"""
    P = [r for r in recs if r[0]]; O = [r for r in recs if not r[0]]
    if len(P) != 1 or not O: return None
    P = P[0]; R = max(O, key=lambda r: r[1])          # max keeps the first of equal ms
    c = {k: compact(r[5], r[3], r[6], r[7]) + (r[6],) for k, r in (('P', P), ('R', R))}
    v = collections.Counter(w for _, w, _ in votes(c))
    return P, R, P[1] - R[1], v['P'], v['R']

def locus_index(loci, rec):
    """index of the truth locus the record is (same contig, largest overlap), or None"""
    best = None
    for i, c, a, b in loci:
        ov = min(b, rec[4]) - max(a, rec[3])
        if c == rec[2] and ov > 0 and (best is None or ov > best[0]): best = (ov, i)
    return best and best[1]

def main(tsv, bam, n1, n2, lab):
    import pysam
    rows = {f[0]: f for f in (l.rstrip('\n').split('\t') for l in open(tsv)) if f[0] != 'read' and f[1] != 'S0'}
    took = collections.Counter(f[1] for f in rows.values()); w = {'S1': int(n1) / took['S1'], 'S2': int(n2) / took['S2']}
    cur = None; recs = []; C = collections.Counter(); N = collections.Counter(); skipped = collections.Counter()
    def flush():
        f = rows.get(cur)
        if f is None: return
        pr = pair(recs)
        if pr is None: skipped['no single primary or no other alignment'] += 1; return
        P, R, lead, vp, vr = pr
        loci = []
        for x in f[6].split(';'):
            i, c, se, _ = x.split(':', 3); a, b = se.split('-'); loci.append((int(i), c, int(a) - 1, int(b)))
        ip, ir = locus_index(loci, P), locus_index(loci, R)
        if ip is None or ir is None or ip == ir: skipped['P or R is not a locus of the truth table'] += 1; return
        org = {int(i) for i in f[5].split(',') if i}
        fit = 'unjudged' if f[3] not in ('decidable', 'tie') else 'P only' if ip in org and ir not in org else 'R only' if ir in org and ip not in org else 'both' if ip in org else 'neither'
        call = 'P' if vp > vr else 'R' if vr > vp else 'none'
        for key in ((lb(lead), mb(abs(vp - vr))), (lb(lead), 'ALL')):
            k = key + (fit, call, vp + vr > 0, vp == vr)
            C[k] += w[f[1]]; N[k] += 1
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if r.is_unmapped or r.is_supplementary: continue
        if r.query_name != cur:
            flush(); cur = r.query_name; recs = []
        recs.append((not r.is_secondary, r.get_tag('ms') if r.has_tag('ms') else 0, r.reference_name, r.reference_start, r.reference_end, r.cigartuples, r.is_reverse, r.infer_read_length()))
    flush()
    print(f'## {lab}: {sum(N[k] for k in N if k[1] == "ALL")} read pairs (weights S1 {w["S1"]:.2f}, S2 {w["S2"]:.2f}); skipped {dict(skipped)}')
    print('ms lead\tvote margin\treads\twith a vote\tvotes equal\tonly P fits\tonly R fits\tboth fit\tneither\tunjudged\tcall right of one-fits [n]\tone-fits of judged\tboth fit of judged')
    for L in BINS:
        for M in MARG + ('ALL',):
            ks = [k for k in C if k[0] == L and k[1] == M]
            if not ks: continue
            tot = sum(C[k] for k in ks); S = lambda f: sum(C[k] for k in ks if f(k))
            fit = {x: S(lambda k: k[2] == x) for x in ('P only', 'R only', 'both', 'neither', 'unjudged')}
            one = fit['P only'] + fit['R only']; judged = one + fit['both'] + fit['neither']
            right = S(lambda k: (k[2], k[3]) in (('P only', 'P'), ('R only', 'R'))); called = S(lambda k: k[2] in ('P only', 'R only') and k[3] != 'none')
            n = sum(N[k] for k in ks if k[2] in ('P only', 'R only') and k[3] != 'none')
            print(f'{L}\t{M}\t{tot:.0f}\t{S(lambda k: k[4]) / tot:.3f}\t{S(lambda k: k[5]) / tot:.3f}\t' + '\t'.join(f'{fit[x]:.0f}' for x in fit) + '\t'
                  + (f'{right / called:.3f} [{n}]' if called else 'NA') + '\t' + (f'{one / judged:.3f}' if judged else 'NA') + '\t' + (f'{fit["both"] / judged:.3f}' if judged else 'NA'))
    # the claims' own lines
    def cell(f): return sum(v for k, v in C.items() if k[1] == 'ALL' and f(k))
    t0 = cell(lambda k: k[0] == '0'); j0 = cell(lambda k: k[0] == '0' and k[2] != 'unjudged')
    print(f'B1 lead 0: votes equal {cell(lambda k: k[0] == "0" and k[5]) / max(1, t0):.3f} (bar 0.95); of judged, both fit or no call {cell(lambda k: k[0] == "0" and k[2] != "unjudged" and (k[2] == "both" or k[3] == "none")) / max(1, j0):.3f} (bar 0.90)')
    band = lambda k: k[0] in ('1-5', '6-10'); tb = cell(band)
    print(f'B2 lead 1-10: reads with a vote {cell(lambda k: band(k) and k[4]) / max(1, tb):.3f} (bar 0.90)')
    one = cell(lambda k: band(k) and k[2] in ('P only', 'R only')); jb = cell(lambda k: band(k) and k[2] != 'unjudged')
    print(f'B3 lead 1-10: call at the only fitting place {cell(lambda k: band(k) and (k[2], k[3]) in (("P only", "P"), ("R only", "R"))) / max(1, one):.3f} of one-fits pairs (bar 0.95; a pair with no call counts as not right)')
    print(f'B4 lead 1-10: exactly one of P, R fits in {one / max(1, jb):.3f} of judged pairs (bar 0.50)')

def selftest():
    # read of 100 bases: at P all =; at R one X at read position 40 -> one vote for P; a third record with lower ms is not the rival
    P = (True, 100, 'c', 1000, 1100, [(7, 100)], False, 100); R = (False, 97, 'c', 5000, 5100, [(7, 40), (8, 1), (7, 59)], False, 100); Z = (False, 60, 'c', 9000, 9100, [(7, 100)], False, 100)
    p = pair([R, P, Z]); assert p[1] is R and p[2:] == (3, 1, 0), p[2:]
    assert pair([P]) is None and pair([R, Z]) is None
    assert locus_index([(0, 'c', 990, 1100), (1, 'c', 5000, 5100), (2, 'd', 1000, 1100)], P) == 0 and locus_index([(0, 'd', 1, 2)], P) is None
    assert [lb(x) for x in (-1, 0, 5, 6, 11)] == ['below a rival', '0', '1-5', '6-10', '> 10'] and [mb(x) for x in (0, 1, 2, 3, 9)] == ['0', '1', '2', '>= 3', '>= 3']
    print('ms_psv_truth selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    else: main(*sys.argv[1:])
