#!/usr/bin/env python3
"""PREREG r2063 (docs/PREREG_extra_expression_1to1_2026-12-02.md), report only: rerun of row 2062 with one-to-one matching.
Per family and haplotype: CHM13 loci (row 2058 CHM13 hits merged by overlap) are matched one-to-one to haplotype loci by
maximum total weight (weight = best cover x identity of a hit from a copy whose own CHM13 locus is L onto haplotype locus H);
unmatched haplotype loci are EXTRA. An extra locus X is AMBIGUOUS when some matched pair (L, H) has w(L, X) >= w(L, H) - MARGIN
(X could stand in for H): that family-haplotype is reported by count only. EVALUABLE = no ambiguity, >= 1 extra, >= MINREADS
reads on its loci. Reads and placement as row 2062.
KNOWN FLAWS (hand check, docs/HANDCHECK_extra_expression_1to1_2026-12-02.md): CHM13 loci that hold no copy's best hit get
no row in w, so their HG002 counterparts are called extra; cover x identity ignores position. Do not quote the reading.

  extra_expression_1to1.py score R2058_RESULT CHM.paf MAT.paf PAT.paf DUMP.jsonl MAT.tsv PAT.tsv
  extra_expression_1to1.py gaps R2058_RESULT CHM.paf MAT.paf PAT.paf      (hand check of the margin, post hoc)
  extra_expression_1to1.py --selftest"""
import sys, os, json, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extra_expression import place, COV, IDN, MAPQ, SILENT
MARGIN, MINREADS, SHARE = 0.002, 100, 0.10

def merge(iv):
    loci = []
    for c, s, e in sorted(iv):
        if loci and loci[-1][0] == c and s < loci[-1][2]: loci[-1][2] = max(loci[-1][2], e)
        else: loci.append([c, s, e])
    return [tuple(x) for x in loci]

def hit_rows(paf):
    H = collections.defaultdict(list)
    for l in open(paf):
        f = l.split('\t'); cov = (int(f[3]) - int(f[2])) / int(f[1]); idn = int(f[9]) / int(f[10])
        if cov >= COV and idn >= IDN:
            fam, cp = f[0].split('|'); H[fam].append((cp, f[5], int(f[7]), int(f[8]), cov * idn))
    return H

def match(chm_rows, hap_rows, detail=False):
    """-> (hap loci, extra indices, ambiguous)"""
    from scipy.optimize import linear_sum_assignment
    import numpy as np
    cl = merge((c, s, e) for _, c, s, e, _ in chm_rows); hl = merge((c, s, e) for _, c, s, e, _ in hap_rows)
    best = {}
    for cp, c, s, e, sc in chm_rows:
        if cp not in best or sc > best[cp][1]: best[cp] = (place((c, s, e), [(*x, 0) for x in cl]), sc)
    w = np.zeros((len(cl), len(hl)))
    for cp, c, s, e, sc in hap_rows:
        if cp in best and best[cp][0] is not None:
            j = place((c, s, e), [(*x, 0) for x in hl]); w[best[cp][0], j] = max(w[best[cp][0], j], sc)
    r, k = linear_sum_assignment(w, maximize=True)
    pairs = [(i, j) for i, j in zip(r, k) if w[i, j] > 0]
    matched = {j for _, j in pairs}; extra = [j for j in range(len(hl)) if j not in matched]
    amb = any(w[i, x] > 0 and w[i, x] >= w[i, j] - MARGIN for x in extra for i, j in pairs)
    if detail: return hl, extra, amb, cl, w, pairs
    return hl, extra, amb

def gaps(r58, chm, mat_paf, pat_paf):
    """hand check of the ambiguity rule (post hoc): per extra locus, the smallest w(L, H) - w(L, X) over matched pairs"""
    fams = [f[0] for f in (l.split('\t') for l in open(r58)) if not f[0].startswith(('#', 'family')) and f[5] == '1']
    C = hit_rows(chm); H = {'mat': hit_rows(mat_paf), 'pat': hit_rows(pat_paf)}
    print('family\thap\textra_locus\tmin_gap\tchm13_locus\tits_match\tw_match\tw_extra')
    for fam in fams:
        for h in ('mat', 'pat'):
            hl, ex, amb, cl, w, pairs = match(C[fam], H[h][fam], detail=True)
            for x in ex:
                c = [(w[i, j] - w[i, x], i, j) for i, j in pairs if w[i, x] > 0]
                if not c: print(fam, h, '%s:%d-%d' % hl[x], 'none', '-', '-', '-', '-', sep='\t'); continue
                g, i, j = min(c)
                print(fam, h, '%s:%d-%d' % hl[x], f'{g:.4f}', '%s:%d-%d' % cl[i], '%s:%d-%d' % hl[j], f'{w[i, j]:.4f}', f'{w[i, x]:.4f}', sep='\t')

def score(r58, chm, mat_paf, pat_paf, dump, mat_tsv, pat_tsv):
    fams = [f[0] for f in (l.split('\t') for l in open(r58)) if not f[0].startswith(('#', 'family')) and f[5] == '1']
    C = hit_rows(chm); H = {'mat': hit_rows(mat_paf), 'pat': hit_rows(pat_paf)}
    R = {}
    for l in open(dump):
        d = json.loads(l)
        if d['family'] in fams: R[d['family']] = {q for v in d['copies'].values() for q in v['pile']}
    need = set().union(*R.values()) if R else set()
    P = {}
    for h, p in (('mat', mat_tsv), ('pat', pat_tsv)):
        P[h] = {}
        for l in open(p):
            q, c, s, e, mq = l.rstrip('\n').split('\t')
            if q in need and int(mq) >= MAPQ: P[h][q] = (c, int(s), int(e))
    print('family\thap\tchm13_loci\thap_loci\textra_loci\tambiguous\treads_on_loci\treads_on_extra\tshare\tsilent_extra\tstatus')
    K = collections.Counter(); shares = {}
    for fam in fams:
        for h in ('mat', 'pat'):
            hl, ex, amb = match(C[fam], H[h][fam]); loci = [(*x, 0) for x in hl]
            cnt = collections.Counter(place(P[h][q], loci) for q in R.get(fam, ()) if q in P[h])
            on = sum(v for k, v in cnt.items() if k is not None); onx = sum(cnt[i] for i in ex)
            sil = sum(1 for i in ex if cnt[i] < SILENT); sh = onx / on if on else 0.0
            st = 'no extra' if not ex else 'ambiguous (count only)' if amb else f'< {MINREADS} reads' if on < MINREADS else 'evaluable'
            K[st] += 1
            if st == 'evaluable':
                shares[fam] = max(shares.get(fam, 0.0), sh); K['extra loci (evaluable)'] += len(ex); K['silent (evaluable)'] += sil
            print(fam, h, len(merge((c, s, e) for _, c, s, e, _ in C[fam])), len(hl), len(ex), int(amb), on, onx,
                  f'{sh:.3f}' if st == 'evaluable' else '-', sil, st, sep='\t')
    for k, v in K.items(): print(f'# family-haplotypes {k}\t{v}')
    n = len(shares); big = sum(s >= SHARE for s in shares.values())
    print(f'# evaluable families {n}: ' + ', '.join(f'{f} {s:.3f}' for f, s in sorted(shares.items(), key=lambda x: -x[1])))
    if n < 5: print(f'# READING: only {n} evaluable families (< 5) -> too few to read; described only')
    else: print(f'# READING: share >= {SHARE} in {big} of {n} evaluable families -> '
                + ('CHM13 misplaces a real share of expression' if big >= n / 3 else 'extra copies mostly silent or minor'))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        chm = [('a', 'c', 0, 100, 1.0), ('a', 'c', 1000, 1100, 0.95), ('b', 'c', 1000, 1100, 1.0), ('b', 'c', 0, 100, 0.95)]
        # clear: hap has a's and b's places plus a third that fits a worse than a's own place -> defined extra
        hap = [('a', 'h', 0, 100, 0.99), ('b', 'h', 500, 600, 0.99), ('a', 'h', 900, 1000, 0.93)]
        hl, ex, amb = match(chm, hap); assert len(hl) == 3 and ex == [2] and not amb
        # tandem: a fits two places equally well -> which is extra is undefined
        hap2 = [('a', 'h', 0, 100, 0.99), ('b', 'h', 500, 600, 0.99), ('a', 'h', 900, 1000, 0.989)]
        assert match(chm, hap2)[2]
        assert merge([('c', 0, 10), ('c', 5, 20), ('d', 0, 1)]) == [('c', 0, 20), ('d', 0, 1)]
        print('selftest ok')
    elif a[0] == 'gaps': gaps(*a[1:5])
    else: score(*a[1:8])
