#!/usr/bin/env python3
"""Row 2157: counted rows of copy tables against the published copy counts of ape sex chromosome gene families
(Makova et al. 2024, tables S36 Y and S37 X; S46 names the X and Y sequences).

usage: makova_counts.py S36.tsv S37.tsv S46.tsv PANEL.tsv TABLE_DIR_PREFIX [SPECIES.tsv [X|Y]]
SPECIES.tsv (row 2158): count only rows with a gene that the genome's own annotation calls protein_coding; X|Y: that chromosome only.
PANEL.tsv: family, X or Y, name in the published table (several joined by +), ... ; table = PREFIX + family + /rows.tsv
"""
import sys, collections

SP = ['PPA', 'PTR', 'HSA', 'GGO', 'PPY', 'PAB']   # column order of S36 / S37: bonobo, chimpanzee, human, gorilla, B. orangutan, S. orangutan

def close(a, b): return abs(a - b) <= max(1, 0.25 * b)

def rank(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]: j += 1
        for k in range(i, j + 1): r[o[k]] = (i + j) / 2
        i = j + 1
    return r

def spearman(x, y):
    a, b = rank(x), rank(y); ma, mb = sum(a) / len(a), sum(b) / len(b)
    den = (sum((p - ma) ** 2 for p in a) * sum((q - mb) ** 2 for q in b)) ** 0.5
    return sum((p - ma) * (q - mb) for p, q in zip(a, b)) / den if den else float('nan')

def main(a):
    pub = {}
    for ch, p in (('Y', a[0]), ('X', a[1])):
        for c in (l.rstrip('\n').split('\t') for l in open(p)):
            if len(c) > 9 and c[1] and c[4].replace('.', '').isdigit(): pub.setdefault((ch, c[1]), [int(float(x or 0)) for x in c[4:10]])
    sex = {'HSA': {'X': 'chrX', 'Y': 'chrY'}}
    for c, s in zip([l.rstrip('\n').split('\t') for l in list(open(a[2]))[2:7]], ['PPA', 'PTR', 'GGO', 'PPY', 'PAB']): sex[s] = {'X': c[7].split('.')[0], 'Y': c[8].split('.')[0]}
    X = []; Yv = []; n = ge = cl = 0
    bt = set()
    if len(a) > 5:
        import gzip, re
        for s, _, gff in (l.split('\t')[:3] for l in open(a[5])):
            for g in (gzip.open(gff, 'rt') if gff.endswith('.gz') else open(gff)):
                if '\tgene\t' in g and 'gene_biotype=protein_coding' in g: m = re.search(r'ID=([^;]+)', g); bt.add((s, m.group(1))); bt.add((s, m.group(1)[5:]))
    coding = lambda r: not bt or any((r[0], g) in bt for g in r[10].split(','))
    for c in (l.rstrip('\n').split('\t') for l in open(a[3])):
        f, ch, names = c[:3]
        if len(a) > 6 and ch != a[6]: continue
        theirs = [sum(pub[ch, m][i] for m in names.split('+')) for i in range(6)]
        rows = [r.split('\t') for r in list(open(f'{a[4]}{f}/rows.tsv'))[1:]]; ours = []
        for s in SP: ours.append(sum(r[0] == s and r[1].split('.')[0] == sex[s][ch] and r[12] in ('member', 'whole') and coding(r) for r in rows))
        cells = [(o, t) for o, t in zip(ours, theirs) if o or t]; n += len(cells); ge += sum(o >= t for o, t in cells); cl += sum(close(o, t) for o, t in cells); X += [o for o, _ in cells]; Yv += [t for _, t in cells]
        print(f'{f}\t{ch}\tours {ours}\tpublished {theirs}\tnot fewer {sum(o >= t for o, t in cells)} of {len(cells)}\tclose {sum(close(o, t) for o, t in cells)} of {len(cells)}')
    print(f'cells (family x species, either count above zero) {n}')
    print(f'C1 our count not below the published count {ge} of {n} ({ge / max(1, n):.3f}, bar 0.90)')
    print(f'C2 our count within max(1, 0.25 x published) {cl} of {n} ({cl / max(1, n):.3f}, bar 0.80)')
    print(f'C3 Spearman correlation over cells {spearman(X, Yv):.3f} (bar 0.80)')

if __name__ == '__main__':
    assert close(5, 4) and not close(7, 4) and close(12, 10) and abs(spearman([1, 2, 3, 4], [2, 4, 6, 9]) - 1) < 1e-9 and rank([3, 1, 1]) == [2, 0.5, 0.5]   # self-test
    if len(sys.argv) > 5: main(sys.argv[1:])
    else: print(__doc__)
