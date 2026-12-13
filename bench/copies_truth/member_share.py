#!/usr/bin/env python3
"""Does a family member share its OWN exons with the family? Partner-gene filter on a families table (register 2136).

    member_share.py FAM.copies.tsv EXON_FAMILIES_PREFIX CUT OUT.copies.tsv     (PREFIX.{loci.tsv,paf} of exon_families.py prep)
    member_share.py --selftest

The stage's exon-sharing rule asks half of the exons of the locus with FEWER exons, pair by pair; a long partner gene (PKD1
beside NPIP) passes through its small neighbours. Here each spliced member is set against the whole family: an exon of the
member is shared when at least half of it is aligned to ANY other member; own share = shared exons / exons. A member with own
share under CUT leaves the family; a family left with one locus is dropped. Rows are otherwise written as they are.
A member with no exon alignment to any other member is NOT judged (register 2137; SHARE_UNALIGNED=remove gives row 2136's rule).
shortcut: members the stage split into .pN parts, single-exon members and members absent from PREFIX are never removed."""
import sys, re, collections

def own_share(cuts, ivs):                                        # exon intervals on the joined sequence, aligned intervals
    m = []
    for a, b in sorted(ivs):
        if m and a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
        else: m.append([a, b])
    return sum(1 for x, y in cuts if 2 * sum(max(0, min(y, b) - max(x, a)) for a, b in m) >= y - x) / len(cuts)

def main(copies, pre, cut, out):
    cut = float(cut); cuts = {}
    for l in open(pre + '.loci.tsv'):
        g, _, _, _, e = l.rstrip('\n').split('\t'); x = 0; c = []
        for a, b in (map(int, p.split('-')) for p in e.split(',')): c.append((x, x + b - a)); x += b - a
        cuts[g] = c
    C = [l.rstrip('\n').split('\t') for l in open(copies)]; h = C[0]; gi = h.index('gene_id'); fam = collections.defaultdict(set)
    for r in C[1:]: fam[r[0]].add(r[gi])
    of = {g: f for f, m in fam.items() for g in m if g in cuts and len(cuts[g]) >= 2}
    iv = collections.defaultdict(list)
    for l in open(pre + '.paf'):
        f = l.split('\t', 9); a, b = f[0], f[5]
        if a != b and a in of and b in of and of[a] == of[b]: iv[a].append((int(f[2]), int(f[3]))); iv[b].append((int(f[7]), int(f[8])))
    import os
    share = {g: own_share(cuts[g], iv[g]) for g in of if iv[g] or os.environ.get('SHARE_UNALIGNED') == 'remove'}   # no exon alignment = not judged (row 2136 removed them: an artefact of masked exons)
    gone = {g for g, s in share.items() if s < cut}
    keep = {f: m - gone for f, m in fam.items()}; n = 0
    with open(out, 'w') as w, open(out + '.removed.tsv', 'w') as rm:
        w.write('\t'.join(h) + '\n')
        for r in C[1:]:
            if r[gi] in gone: rm.write(f'{r[0]}\t{r[gi]}\t{len(cuts[r[gi]])}\t{share[r[gi]]:.3f}\n')
            elif len(keep[r[0]]) >= 2: w.write('\t'.join(r) + '\n'); n += 1
    print(f'members judged {len(share)} of {sum(map(len, fam.values()))}; removed {len(gone)}; rows written {n} of {len(C) - 1}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert own_share([(0, 10), (10, 20), (20, 30), (30, 40)], [(0, 6), (4, 12), (25, 30)]) == 0.5
        print('selftest ok')
    else: main(*sys.argv[1:])
