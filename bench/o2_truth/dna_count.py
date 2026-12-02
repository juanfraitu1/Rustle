#!/usr/bin/env python3
"""PREREG r2057 (docs/PREREG_dna_count_2026-12-02.md): copy number from the individual's DNA depth decides which putative new
copies to keep. Family excess E = sum over copies of 2 x (mean DNA depth over the copy's exons / baseline) - 2 x copies;
baseline = median mean depth of random autosomal 10 kb windows. OVER = E >= 0.75. Scored on row 2056's truth and calls.

  dna_count.py beds COPIES.tsv GENOME.fai N SEED OUTPREFIX     -> OUTPREFIX.exons.bed, OUTPREFIX.ctrl.bed
  dna_count.py score COPIES.tsv EXONS.bedcov CTRL.bedcov R2056_RESULT.txt
  dna_count.py --selftest"""
import sys, random, statistics, collections
EXCESS = 0.75

def beds(copies, fai, n, seed, out):
    with open(out + '.exons.bed', 'w') as w:
        for l in list(open(copies))[1:]:
            f = l.rstrip('\n').split('\t')
            for b in f[7].split(','):
                s, e = b.split('-'); w.write(f'{f[3]}\t{s}\t{e}\t{f[0]}|{f[2]}\n')
    chroms = [(c, int(L)) for c, L, *_ in (x.split('\t') for x in open(fai)) if c.replace('chr', '').isdigit()]
    tot = sum(L for _, L in chroms); rng = random.Random(int(seed))
    with open(out + '.ctrl.bed', 'w') as w:
        for _ in range(int(n)):
            x = rng.randrange(tot)
            for c, L in chroms:
                if x < L - 10000: w.write(f'{c}\t{x}\t{x + 10000}\n'); break
                x -= L

def excess(depths, base):
    return sum(2 * d / base for d in depths) - 2 * len(depths)

def score(copies, exons, ctrl, r2056):
    base = statistics.median(float(f[3]) / (int(f[2]) - int(f[1])) for f in (l.split('\t') for l in open(ctrl)))
    S = collections.defaultdict(lambda: [0, 0])
    for l in open(exons):
        c, s, e, k, d = l.rstrip('\n').split('\t'); S[k][0] += float(d); S[k][1] += int(e) - int(s)
    D = collections.defaultdict(list)
    for k, (d, L) in S.items(): D[k.split('|')[0]].append(d / L)
    T = {}
    for l in open(r2056):
        if l.startswith(('#', 'family')): continue
        f = l.rstrip('\n').split('\t'); T[f[0]] = (int(f[6]), int(f[8]))
    print(f'# baseline depth {base:.2f}')
    print('family\tcopies\texcess\tover\ttruth_extra\tputative')
    K = collections.Counter()
    for fam, (extra, put) in T.items():
        E = excess(D[fam], base); over = E >= EXCESS
        print(fam, len(D[fam]), f'{E:.2f}', int(over), extra, put, sep='\t')
        K['over'] += over; K['extra'] += extra; K['both'] += over and extra
        K['put no-extra'] += 0 if extra else put; K['kept no-extra'] += put if over and not extra else 0
        K['put extra'] += put if extra else 0; K['kept extra'] += put if over and extra else 0
    for k, v in K.items(): print(f'# {k}\t{v}')
    drop = 1 - K['kept no-extra'] / max(1, K['put no-extra']); p = K['both'] / max(1, K['over']); r = K['both'] / max(1, K['extra'])
    print(f'# K1 drop {drop:.3f} of {K["put no-extra"]} (bar 0.80); kept {K["kept extra"]} of {K["put extra"]} in extra families (described)')
    print(f'# K2 family precision {p:.3f} recall {r:.3f} (bars 0.50 / 0.50)')
    print(f'# K1 and K2 -> {"HOLD" if drop >= 0.80 and p >= 0.5 and r >= 0.5 else "FAIL"}')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert abs(excess([16, 16], 16)) < 1e-9 and abs(excess([24, 16], 16) - 1.0) < 1e-9
        print('selftest ok')
    elif a[0] == 'beds': beds(*a[1:6])
    else: score(*a[1:5])
