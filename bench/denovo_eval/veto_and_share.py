#!/usr/bin/env python3
"""Row 2175: a locus leaves its stage family only if the protein veto (row 2168) AND the own-exon share (row 2137) both say so.

usage: veto_and_share.py STAGE.copies.tsv VETO.copies.tsv SHARE.removed.tsv OUT.copies.tsv      (--selftest)
VETO = OUT.veto.copies.tsv of protein_tier.py (a leaving locus has family_id FAMILY&PROTEINFAMILY);
SHARE.removed.tsv = member_share.py's list of members under the cut (family, transcript id, ...).
"""
import sys

def decide(stage, veto, low):          # family ids per locus, and whether its own exon share is under the cut
    return [v if v != s and l else s for s, v, l in zip(stage, veto, low)]

def main(a):
    L = [l.rstrip('\n').split('\t') for l in open(a[0])]; h = {k: i for i, k in enumerate(L[0])}
    key = lambda r: (r[h['chrom']], r[h['locus_start']], r[h['locus_end']], r[h['tid']])
    V = [l.rstrip('\n').split('\t') for l in open(a[1])]; hv = {k: i for i, k in enumerate(V[0])}
    ve = {(r[hv['chrom']], r[hv['locus_start']], r[hv['locus_end']], r[hv['tid']]): r[hv['family_id']] for r in V[1:]}
    low = {tuple(l.split('\t')[:2]) for l in open(a[2])}
    st = [r[h['family_id']] for r in L[1:]]
    out = decide(st, [ve.get(key(r), r[h['family_id']]) for r in L[1:]], [(r[h['family_id']], r[h['tid']]) in low for r in L[1:]])
    with open(a[3], 'w') as o:
        o.write('\t'.join(L[0]) + '\n')
        for r, f in zip(L[1:], out): r[h['family_id']] = f; o.write('\t'.join(r) + '\n')
    print(f'loci {len(st)}; flagged by the veto {sum(ve.get(key(r), s) != s for r, s in zip(L[1:], st))}; under the exon-share cut {sum((s, r[h["tid"]]) in low for r, s in zip(L[1:], st))}; leaving {sum(f != s for f, s in zip(out, st))}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert decide(['F', 'F', 'F'], ['F&p', 'F&q', 'F'], [True, False, True]) == ['F&p', 'F', 'F']; print('veto_and_share selftest ok')
    elif len(sys.argv) == 5: main(sys.argv[1:])
    else: sys.exit(__doc__)
