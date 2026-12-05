#!/usr/bin/env python3
"""Families whose exons are one interspersed repeat family (register 2144).

    repeat_families.py FAM.copies.tsv RM.bed OUT_PREFIX [BAR MIN_MEMBERS]      -> OUT.repeat.tsv (+ OUT.copies.tsv with BAR)
    repeat_families.py --selftest

RM.bed = RepeatMasker BED with name (col 4), class (col 7), family (col 8); classes LINE, SINE, LTR, DNA, Retroposon only.
Per member: exon bases under each repeat family; its TOP repeat family and that family's share of its exon bases; a member
is REPEAT-MADE when the share is >= 0.5. Per gene family: the repeat family that is top for most members, and
  repeat_share = members that are repeat-made by THAT repeat family / members.
With BAR: families of >= MIN_MEMBERS members with repeat_share >= BAR are set aside (dropped whole from OUT.copies.tsv).
A whole-family rule on an external track: no member is ever removed from a family that stays."""
import sys, collections, bisect
KEEP = {'LINE', 'SINE', 'LTR', 'DNA', 'Retroposon'}

def top_share(exons, ivs, starts):                                # exons [(a,b)], repeat intervals sorted [(x,y,fam)] -> (fam, share)
    bp = collections.Counter(); tot = sum(b - a for a, b in exons)
    for a, b in exons:
        i = max(0, bisect.bisect_left(starts, a) - 1)
        while i > 0 and ivs[i - 1][1] > a: i -= 1                 # repeats are not nested deeply; step back over overlaps
        for x, y, f in ivs[i:]:
            if x >= b: break
            if y > a: bp[f] += min(b, y) - max(a, x)
    if not bp: return ('-', 0.0)
    f, v = bp.most_common(1)[0]; return (f, min(1.0, v / tot))

def main(copies, rmbed, out, bar=None, minm=3):
    rm = collections.defaultdict(list)
    for l in open(rmbed):
        f = l.rstrip('\n').split('\t')
        if f[6] in KEEP: rm[f[0]].append((int(f[1]), int(f[2]), f[7]))
    st = {}
    for c in rm: rm[c].sort(); st[c] = [x for x, _, _ in rm[c]]
    C = [l.rstrip('\n').split('\t') for l in open(copies)]; h = C[0]; ix = {k: i for i, k in enumerate(h)}
    fam = collections.defaultdict(list)
    for r in C[1:]:
        ex = [tuple(map(int, x.split('-'))) for x in r[ix['exons']].split(',')]
        fam[r[0]].append(top_share(ex, rm.get(r[ix['chrom']], []), st.get(r[ix['chrom']], [])))
    stat = {}
    for f, m in fam.items():
        made = collections.Counter(t for t, s in m if s >= 0.5); t, k = made.most_common(1)[0] if made else ('-', 0)
        stat[f] = (len(m), t, k / len(m))
    with open(out + '.repeat.tsv', 'w') as w:
        w.write('family\tmembers\ttop_repeat_family\trepeat_share\n')
        for f, (n, t, s) in sorted(stat.items(), key=lambda kv: -kv[1][2]): w.write(f'{f}\t{n}\t{t}\t{s:.3f}\n')
    if bar is not None:
        bar = float(bar); minm = int(minm); gone = {f for f, (n, t, s) in stat.items() if n >= minm and s >= bar}
        with open(out + '.copies.tsv', 'w') as w:
            w.write('\t'.join(h) + '\n')
            for r in C[1:]:
                if r[0] not in gone: w.write('\t'.join(r) + '\n')
        print(f'families {len(stat)}; set aside {len(gone)} with {sum(stat[f][0] for f in gone)} members: ' + ', '.join(f'{f} ({stat[f][0]}, {stat[f][1]}, {stat[f][2]:.2f})' for f in sorted(gone, key=lambda f: -stat[f][0])[:10]))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        iv = [(0, 100, 'L1'), (150, 400, 'ERV1'), (390, 500, 'Alu')]; s = [x for x, _, _ in iv]
        assert top_share([(100, 200), (300, 400)], iv, s) == ('ERV1', 0.75) and top_share([(600, 700)], iv, s) == ('-', 0.0)
        print('selftest ok')
    else: main(*sys.argv[1:])
