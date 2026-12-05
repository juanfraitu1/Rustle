#!/usr/bin/env python3
"""Row 2161: where does a copy-table row fit best in another genome?

usage: reciprocal_place.py SPECIES.tsv OUT_DIR FAMILY=ROWS.tsv ...      (--selftest)
Ape rows are aligned to the human genome, human rows to the chimpanzee genome (minimap2 -x asm20, no secondaries).
The alignment with the most matching bases is the row's best place; the row passes when that place overlaps a
counted row (member or whole) of the same family in the target genome by at least half of the shorter.
Writes OUT_DIR/places.tsv (family, species, contig, start, end, kind, pass: 1 / 0 / NA = no counted row in the target).
"""
import sys, os, subprocess, collections

def half(a, b): return min(a[1], b[1]) - max(a[0], b[0]) >= 0.5 * min(a[1] - a[0], b[1] - b[0])

def main(a):
    import pysam
    G = {l.split('\t')[0]: l.split('\t')[1] for l in open(a[0]) if l.strip()}; out = a[1]; os.makedirs(out, exist_ok=True)
    R = []
    for x in a[2:]:
        f, p = x.split('=', 1)
        R += [(f, c[0], c[1], int(c[2]), int(c[3]), c[12]) for c in (l.rstrip('\n').split('\t') for l in list(open(p))[1:])]
    counted = collections.defaultdict(list)
    for f, s, ctg, st, en, k in R:
        if k in ('member', 'whole'): counted[f, s].append((ctg, st, en))
    best = {}
    for tgt, src in (('HSA', [s for s in G if s != 'HSA']), ('PTR', ['HSA'])):
        fa = f'{out}/to_{tgt}.fa'
        with open(fa, 'w') as o:
            for s in src:
                g = pysam.FastaFile(G[s])
                for i, (f, s2, ctg, st, en, k) in enumerate(R):
                    if s2 == s: o.write(f'>{i}\n{g.fetch(ctg, st, en)}\n')
        paf = f'{out}/to_{tgt}.paf'
        if not os.path.exists(paf): subprocess.run(['minimap2', '-x', 'asm20', '--secondary=no', '-t', '64', '-o', paf + '.tmp', G[tgt], fa], check=True, stderr=subprocess.DEVNULL); os.rename(paf + '.tmp', paf)
        for l in open(paf):
            c = l.split('\t'); i = int(c[0])
            if i not in best or int(c[9]) > best[i][3]: best[i] = (c[5], int(c[7]), int(c[8]), int(c[9]), tgt)
    n = collections.defaultdict(collections.Counter)
    with open(f'{out}/places.tsv', 'w') as o:
        for i, (f, s, ctg, st, en, k) in enumerate(R):
            tgt = 'PTR' if s == 'HSA' else 'HSA'; b = best.get(i)
            v = 'NA' if not counted[f, tgt] else int(bool(b) and any(c[0].split('.')[0] == b[0].split('.')[0] and half(c[1:], b[1:3]) for c in counted[f, tgt]))
            o.write('\t'.join(map(str, (f, s, ctg, st, en, k, v))) + '\n'); n[k][v] += 1; n[k, f][v] += 1
    for k in ('member', 'whole', 'partner', 'candidate', 'fragment', 'piece'):
        print(f'{k}: pass {n[k][1]} of {n[k][1] + n[k][0]} ({n[k][1] / max(1, n[k][1] + n[k][0]):.3f}); no counted row in the target genome {n[k]["NA"]}')
    for k in ('candidate', 'member', 'partner'):
        print(f'{k} per family (pass / scored):', ', '.join(f'{f} {c[1]}/{c[1] + c[0]}' for (kk, f), c in sorted((x for x in n.items() if isinstance(x[0], tuple)), key=lambda x: x[0][1]) if kk == k and c[1] + c[0]))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert half((0, 100), (40, 400)) and not half((0, 100), (60, 400)) and half((0, 1000), (100, 200)); print('reciprocal_place selftest ok')
    elif len(sys.argv) > 3: main(sys.argv[1:])
    else: sys.exit(__doc__)
