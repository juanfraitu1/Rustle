#!/usr/bin/env python3
"""PREREG r2066 (docs/PREREG_extra_expression_fixed_2026-12-02.md), report only: rows 2062 / 2063 with the hand-check fixes.
Per family and haplotype:
- loci = the family's copy hits (cover >= 0.80, identity >= 0.90) merged by overlap, on CHM13 and on the haplotype; every
  CHM13 locus takes part, whether or not an annotated copy sits there.
- each locus has an identity profile: per copy, the best identity of its hits there (none = FLOOR). Cost(L, H) = sum over
  copies of |profile_L - profile_H| + CHROM if the chromosomes differ. CHM13 loci are matched one-to-one to haplotype
  loci at least total cost; unmatched haplotype loci = extras (their number = haplotype loci - CHM13 loci, as row 2058).
- arrays = haplotype loci on one contig chained at gaps <= ARRAY. The matching decides only HOW MANY extras an array holds
  (k); the bound takes the reads of the array's k least-expressed loci, whatever is labelled extra (a lower bound).
- share = bound reads / reads on the family's haplotype loci. Evaluable = >= 1 extra and >= MINREADS reads.

  extra_expression_fixed.py score R2058_RESULT CHM.paf MAT.paf PAT.paf DUMP.jsonl MAT.tsv PAT.tsv
  extra_expression_fixed.py score-nohand ...  (same arguments, H0 skipped: other individuals, row 2068)
  extra_expression_fixed.py --selftest"""
import sys, os, json, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extra_expression import place, COV, IDN, MAPQ, SILENT
from extra_expression_1to1 import merge
FLOOR, CHROM, ARRAY, MINREADS, SHARE = 0.85, 1.0, 2_000_000, 100, 0.10
HAND = {('F343', 'mat'): 0.217, ('F242', 'mat'): 0.134, ('F66', 'mat'): 0.152, ('F110', 'mat'): 0.258, ('F37', 'pat'): 0.195,
        ('F66', 'pat'): None, ('F90', 'pat'): None, ('F234', 'mat'): None}  # hand check values; None = no extra

def hits(paf):
    H = collections.defaultdict(list)
    for l in open(paf):
        f = l.split('\t'); cov = (int(f[3]) - int(f[2])) / int(f[1]); idn = int(f[9]) / int(f[10])
        if cov >= COV and idn >= IDN:
            fam, cp = f[0].split('|'); H[fam].append((cp, f[5], int(f[7]), int(f[8]), idn))
    return H

def profiles(rows):
    loci = merge((c, s, e) for _, c, s, e, _ in rows); L = [(*x, 0) for x in loci]; prof = [dict() for _ in loci]
    for cp, c, s, e, idn in rows:
        i = place((c, s, e), L); prof[i][cp] = max(prof[i].get(cp, 0), idn)
    return loci, prof

def chrom(c): return c.split('_')[0]

def match(chm_rows, hap_rows):
    """-> (hap loci, extra indices, pairs [(chm index, hap index)])"""
    from scipy.optimize import linear_sum_assignment
    import numpy as np
    cl, cp_ = profiles(chm_rows); hl, hp = profiles(hap_rows)
    copies = {r[0] for r in chm_rows} | {r[0] for r in hap_rows}
    cost = np.array([[sum(abs(a.get(k, FLOOR) - b.get(k, FLOOR)) for k in copies) + CHROM * (chrom(cl[i][0]) != chrom(hl[j][0]))
                      for j, b in enumerate(hp)] for i, a in enumerate(cp_)]).reshape(len(cl), len(hl))
    r, k = linear_sum_assignment(cost)
    pairs = list(zip(r.tolist(), k.tolist())); m = {j for _, j in pairs}
    return hl, [j for j in range(len(hl)) if j not in m], pairs

def arrays(loci):
    """haplotype loci -> list of index lists, chained on one contig at gaps <= ARRAY"""
    out = []; last = None
    for j in sorted(range(len(loci)), key=lambda j: loci[j][:2]):
        c, s, e = loci[j]
        if last and last[0] == c and s - last[1] <= ARRAY: out[-1].append(j); last = (c, max(last[1], e))
        else: out.append([j]); last = (c, e)
    return out

def bound(loci, extra, cnt):
    """reads on each array's k least-expressed loci (k = extras the matching put in that array); -> (reads, per-array notes)"""
    tot = 0; notes = []
    for a in arrays(loci):
        k = sum(1 for j in a if j in extra)
        if not k: continue
        low = sorted(cnt[j] for j in a)[:k]; tot += sum(low)
        notes.append(f'{loci[a[0]][0]}:{loci[a[0]][1] // 1000}kb n={len(a)} k={k} low={"+".join(map(str, low))}')
    return tot, notes

def score(r58, chm, mat_paf, pat_paf, dump, mat_tsv, pat_tsv, hand=True):
    fams = [f[0] for f in (l.split('\t') for l in open(r58)) if not f[0].startswith(('#', 'family')) and f[5] == '1']
    C = hits(chm); H = {'mat': hits(mat_paf), 'pat': hits(pat_paf)}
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
    print('family\thap\tchm13_loci\thap_loci\textras\treads_on_loci\tbound_reads\tshare\tsilent_singleton_extras\tstatus\tarrays_with_extras')
    K = collections.Counter(); shares = {}; got = {}
    for fam in fams:
        for h in ('mat', 'pat'):
            hl, ex, pairs = match(C[fam], H[h][fam]); loci = [(*x, 0) for x in hl]
            cnt = collections.Counter(place(P[h][q], loci) for q in R.get(fam, ()) if q in P[h])
            on = sum(v for k, v in cnt.items() if k is not None); b, notes = bound(hl, set(ex), cnt)
            single = [a[0] for a in arrays(hl) if len(a) == 1 and a[0] in ex]; sil = sum(1 for j in single if cnt[j] < SILENT)
            sh = b / on if on else 0.0
            st = 'no extra' if not ex else f'< {MINREADS} reads' if on < MINREADS else 'evaluable'
            K[st] += 1; K['extras'] += len(ex); K['singleton extras'] += len(single); K['silent singleton extras'] += sil
            if st == 'evaluable': shares[fam] = max(shares.get(fam, 0.0), sh)
            got[(fam, h)] = round(sh, 3) if ex else None
            print(fam, h, len(merge((c, s, e) for _, c, s, e, _ in C[fam])), len(hl), len(ex), on, b,
                  f'{sh:.3f}' if st == 'evaluable' else '-', sil, st, '; '.join(notes) or '-', sep='\t')
    for k, v in K.items(): print(f'# {k}\t{v}')
    bad = [f'{k[0]} {k[1]}: hand {v} code {got.get(k)}' for k, v in HAND.items()
           if (v is None) != (got.get(k) is None) or (v is not None and abs(v - got[k]) > 0.002)] if hand else []
    if hand: print(f'# H0 code reproduces the hand check on {len(HAND) - len(bad)} of {len(HAND)} -> ' + ('HOLDS' if not bad else 'FAILS: ' + '; '.join(bad)))
    n = len(shares); big = sum(s >= SHARE for s in shares.values())
    print(f'# evaluable families {n}: ' + ', '.join(f'{f} {s:.3f}' for f, s in sorted(shares.items(), key=lambda x: -x[1])))
    if bad: print('# READING: not taken (H0 fails; inspect before reading)')
    elif n < 5: print(f'# READING: only {n} evaluable families (< 5) -> too few to read; described only')
    else: print(f'# READING: lower-bound share >= {SHARE} in {big} of {n} evaluable families -> '
                + ('CHM13 misplaces a real share of expression' if big >= n / 3 else 'extra copies mostly silent or minor'))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        # F234-like: the syntenic counterpart aligns at high identity, an old paralog elsewhere exists in both genomes
        chm = [('g', 'chr3', 132_000_000, 132_030_000, 1.0), ('g', 'chr3', 75_000_000, 75_030_000, 0.9245)]
        hap = [('g', 'chr3_P', 133_000_000, 133_025_000, 0.9945), ('g', 'chr3_P', 75_100_000, 75_130_000, 0.9244),
               ('g', 'chr11_P', 66_000_000, 66_030_000, 0.95)]
        hl, ex, _ = match(chm, hap); assert [hl[j][0] for j in ex] == ['chr11_P'], ex
        # a CHM13 place holding no copy's best hit still gets matched (no 'extra' when counts are equal)
        chm2 = [('a', 'chr7', 100, 200, 1.0), ('a', 'chr7', 50_000_000, 50_000_100, 0.98)]
        hap2 = [('a', 'chr7_M', 150, 250, 0.999), ('a', 'chr7_M', 49_000_000, 49_000_100, 0.98)]
        assert match(chm2, hap2)[1] == []
        # bound: 3-unit tandem, 1 extra -> least-expressed unit, whichever was labelled
        loci = [('c', 0, 10), ('c', 1000, 1010), ('c', 2000, 2010), ('d', 0, 10)]
        assert bound(loci, {0}, {0: 50, 1: 7, 2: 30, 3: 1})[0] == 7
        assert arrays([('c', 0, 10), ('c', 3_000_000, 3_000_010)]) == [[0], [1]]
        print('selftest ok')
    elif a[0] == 'score-nohand': score(*a[1:8], hand=False)  # row 2068: H0's hand values exist for HG002 only
    else: score(*a[1:8])
