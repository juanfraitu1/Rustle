#!/usr/bin/env python3
"""Row 2170: undo a veto (row 2168) for a locus that shares an identity group (row 2163) with a locus that stays.

usage: veto_two_lines.py STAGE.copies.tsv VETO.copies.tsv TIER.copies.tsv OUT.copies.tsv      (--selftest)
The three tables hold the same loci; family_id differs: VETO marks a leaving locus as FAMILY&PROTEINFAMILY, TIER marks
identity groups as FAMILY.k.
"""
import sys

def decide(stage, veto, tier):          # lists of family ids per locus -> final ids
    stay = {t for s, v, t in zip(stage, veto, tier) if v == s and t != s}      # identity groups holding a staying locus
    return [s if v == s or t in stay else v for s, v, t in zip(stage, veto, tier)]

def main(a):
    def load(p):
        L = [l.rstrip('\n').split('\t') for l in open(p)]; h = {k: i for i, k in enumerate(L[0])}
        return L, h, {(r[h['chrom']], r[h['locus_start']], r[h['locus_end']], r[h['tid']]): r[h['family_id']] for r in L[1:]}
    L, h, st = load(a[0]); _, _, ve = load(a[1]); _, _, ti = load(a[2])
    keys = [(r[h['chrom']], r[h['locus_start']], r[h['locus_end']], r[h['tid']]) for r in L[1:]]
    out = decide([st[k] for k in keys], [ve.get(k, st[k]) for k in keys], [ti.get(k, st[k]) for k in keys])
    with open(a[3], 'w') as o:
        o.write('\t'.join(L[0]) + '\n')
        for r, f in zip(L[1:], out): r[h['family_id']] = f; o.write('\t'.join(r) + '\n')
    print(f'loci {len(keys)}; flagged by the veto {sum(ve.get(k, st[k]) != st[k] for k in keys)}; still leaving {sum(f != st[k] for f, k in zip(out, keys))}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert decide(['F', 'F', 'F'], ['F', 'F&p', 'F&q'], ['F.1', 'F.1', 'F']) == ['F', 'F', 'F&q']; print('veto_two_lines selftest ok')
    elif len(sys.argv) == 5: main(sys.argv[1:])
    else: sys.exit(__doc__)
