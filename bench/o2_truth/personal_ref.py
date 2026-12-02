#!/usr/bin/env python3
"""PREREG r2053 (docs/PREREG_personal_ref_2026-12-01.md): a personal reference from the individual's own DNA reads (HG002
HiFi, SNVs called on CHM13 and written into it, coordinates kept) against CHM13 for placing transcript reads.

  personal_ref.py regions TRUTH.tsv PAD > regions.bed      every locus of the truth's decidable reads, +- PAD, merged
  personal_ref.py score TRUTH.tsv NEW.bam                   decidable reads: CHM13 primary (picks) right / wrong against the
                                                            primary on the personal reference (same coordinates)
  personal_ref.py --selftest"""
import sys, collections

def load(truth):
    T = {}
    for l in open(truth):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'read' or f[3] != 'decidable': continue
        loci = []
        for x in filter(None, f[6].split(';')):
            i, c, se, st, a = x.rsplit(':', 4); s, e = se.split('-'); loci.append((c, int(s), int(e), st))
        T[f[0]] = (int(f[4].split(';')[0].split('=')[1]), {int(i) for i in f[5].split(',') if i}, loci, f[1])
    return T

def locus_of(rec, loci):
    c, st, s, e = rec
    return next((i for i, (lc, ls, le, lst) in enumerate(loci) if lc == c and lst == st and ls < e and s < le), None)

def regions(truth, pad):
    pad = int(pad); R = collections.defaultdict(list)
    for _, _, loci, _ in load(truth).values():
        for c, s, e, _ in loci: R[c].append((max(0, s - pad), e + pad))
    for c in sorted(R):
        m = []
        for s, e in sorted(R[c]):
            if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        for s, e in m: print(f'{c}\t{s}\t{e}')

def score(truth, bam):
    import pysam
    T = load(truth); P = {}
    for r in pysam.AlignmentFile(bam, check_sq=False).fetch(until_eof=True):
        if r.query_name in T and not r.is_unmapped and not r.is_secondary and not r.is_supplementary:
            P[r.query_name] = (r.reference_name, '-' if r.is_reverse else '+', r.reference_start, r.reference_end)
    K = collections.defaultdict(collections.Counter)
    for q, (pi, org, loci, st) in T.items():
        old = pi in org; new = q in P and locus_of(P[q], loci) in org
        for g in ('all', st):
            K[g]['n'] += 1; K[g]['CHM13 wrong'] += not old; K[g]['personal wrong'] += not new
            K[g]['fixes'] += new and not old; K[g]['breaks'] += old and not new
    for g in sorted(K):
        k = K[g]; print(g, *[f'{x} {k[x]}' for x in ('n', 'CHM13 wrong', 'personal wrong', 'fixes', 'breaks')], sep='\t')
    k = K['all']; ok = k['fixes'] >= 0.2 * k['CHM13 wrong'] and k['fixes'] >= 2 * k['breaks']
    print(f'P1 fixes {k["fixes"]} of {k["CHM13 wrong"]} wrong, breaks {k["breaks"]} -> {"HOLDS" if ok else "FAILS"}')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert locus_of(('c', '+', 5, 15), [('c', 0, 4, '+'), ('c', 10, 20, '+')]) == 1 and locus_of(('c', '-', 5, 15), [('c', 10, 20, '+')]) is None
        print('selftest ok')
    elif a[0] == 'regions': regions(*a[1:3])
    else: score(*a[1:3])
