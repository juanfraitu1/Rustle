#!/usr/bin/env python3
"""PREREG r2062 (docs/PREREG_extra_expression_2026-12-02.md), report only: how much of a family's expression comes from the
copies HG002 has and CHM13 lacks? Per family with an extra copy (row 2058) and haplotype: the family's copy hits (cover >= 0.80,
identity >= 0.90) merged by overlap = loci; a locus holding some copy's BEST hit is a counterpart, the rest are EXTRA. Reads =
the family's pile reads (row 2056 dump) with MAPQ >= 10 on that haplotype, placed on the locus their span overlaps.

  extra_expression.py score R2058_RESULT MAT.paf PAT.paf DUMP.jsonl MAT.tsv PAT.tsv
  extra_expression.py --selftest"""
import sys, json, collections
COV, IDN, MAPQ, SILENT = 0.80, 0.90, 10, 3

def family_loci(rows):
    """rows [(copy, contig, s, e, score)] -> [(contig, s, e, is_extra)]"""
    best = {}
    for cp, c, s, e, sc in rows:
        if cp not in best or sc > best[cp][3]: best[cp] = (c, s, e, sc)
    loci = []
    for cp, c, s, e, sc in sorted(rows, key=lambda r: (r[1], r[2])):
        if loci and loci[-1][0] == c and s < loci[-1][2]: loci[-1][2] = max(loci[-1][2], e)
        else: loci.append([c, s, e])
    out = []
    for c, s, e in loci:
        cp = any(bc == c and bs < e and s < be for bc, bs, be, _ in best.values())
        out.append((c, s, e, not cp))
    return out

def place(span, loci):
    c, s, e = span
    return next((i for i, (lc, ls, le, _) in enumerate(loci) if lc == c and ls < e and s < le), None)

def score(r58, mat_paf, pat_paf, dump, mat_tsv, pat_tsv):
    fams = [f[0] for f in (l.split('\t') for l in open(r58)) if not f[0].startswith(('#', 'family')) and f[5] == '1']
    H = {}
    for h, p in (('mat', mat_paf), ('pat', pat_paf)):
        H[h] = collections.defaultdict(list)
        for l in open(p):
            f = l.split('\t'); cov = (int(f[3]) - int(f[2])) / int(f[1]); idn = int(f[9]) / int(f[10])
            if cov >= COV and idn >= IDN:
                fam, cp = f[0].split('|'); H[h][fam].append((cp, f[5], int(f[7]), int(f[8]), cov * idn))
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
    print('family\thap\tloci\textra_loci\treads_on_loci\treads_on_extra\tshare\tsilent_extra')
    big = 0; n = 0; K = collections.Counter()
    for fam in fams:
        best_share = 0.0
        for h in ('mat', 'pat'):
            loci = family_loci(H[h][fam]); ex = [i for i, x in enumerate(loci) if x[3]]
            cnt = collections.Counter(place(P[h][q], loci) for q in R.get(fam, ()) if q in P[h])
            on = sum(v for k, v in cnt.items() if k is not None); onx = sum(cnt[i] for i in ex)
            sil = sum(1 for i in ex if cnt[i] < SILENT); sh = onx / on if on else 0.0
            if ex: best_share = max(best_share, sh); K['extra loci'] += len(ex); K['silent extra loci'] += sil
            print(fam, h, len(loci), len(ex), on, onx, f'{sh:.3f}', sil, sep='\t')
        n += 1; big += best_share >= 0.10
    print(f'# families {n}; extra loci {K["extra loci"]}, silent (< {SILENT} reads) {K["silent extra loci"]}')
    print(f'# READING: extra copies carry >= 0.10 of the family\'s reads (better haplotype) in {big} of {n} families -> '
          + ('CHM13 misplaces a real share of expression' if big >= n / 3 else 'extra copies mostly silent or minor'))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        rows = [('a', 'c', 0, 100, 0.99), ('a', 'c', 500, 600, 0.95), ('b', 'c', 1000, 1100, 0.99), ('b', 'c', 520, 610, 0.90)]
        L = family_loci(rows)
        assert [x[3] for x in L] == [False, True, False] and place(('c', 550, 560), L) == 1
        print('selftest ok')
    else: score(*a[1:7])
