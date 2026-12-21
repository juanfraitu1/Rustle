#!/usr/bin/env python3
"""POST HOC (not registered): array = share >= T AND modal repeat distance <= 2 kb; rDNA rows taken out of the truth.
Writes fam_TAG.sat2.tsv (share set to 0 where the period is longer; period column added). usage: satposthoc.py"""
import csv, collections, numpy as np, pysam, satkind as S
T, PMAX = 0.23, 2000
def period(seq):
    c = S.CODE[np.frombuffer(seq.upper().encode(), np.uint8)].astype(np.int64); n = len(c) - S.K + 1
    h = np.zeros(n, np.int64)
    for i in range(S.K): h = h * 4 + (c[i:n + i] & 3)
    pos = collections.defaultdict(list)
    for i in np.nonzero(np.convolve(c == 4, np.ones(S.K, int), 'valid') == 0)[0]: pos[int(h[i])].append(int(i))
    d = [b - a for v in pos.values() if len(v) >= 3 for a, b in zip(v, v[1:])]
    return collections.Counter(d).most_common(1)[0][0] if d else 0
H = '/storage/group/kdm16/default/jxi21/fritz/data/chm13/chm13v2.0.fa'
CS = '/storage/group/kdm16/default/jxi21/fritz/data/denovo_eval/chm13v2.0_censat_v2.1.satellite_only.bed'
nordna = S.load_bed(CS, keep=lambda f: not f[3].startswith('rDNA'))
assert period('ACGTTGCAAGGCTTAACCGGATCGA' * 40) == 25
for t, fa in (('a1', H), ('wtc1', H), ('hg', H), ('or', '../genomes/GGO/GGO.fa'), ('ptr', '../genomes/PTR/PTR.fa')):
    f = pysam.FastaFile(fa); rows = list(csv.DictReader(open(f'fam_{t}.sat.tsv'), delimiter='\t'))
    with open(f'fam_{t}.sat2.tsv', 'w') as fh:
        print('locus', 'chrom', 'start', 'end', 'share', 'truth_frac', 'period', sep='\t', file=fh)
        for r in rows:
            s, e = int(r['start']), int(r['end']); p = ''
            if float(r['share']) >= T:
                p = period(f.fetch(r['chrom'], max(0, s - S.PAD), e + S.PAD))
                if p > PMAX: r['share'] = '0'
            if fa == H: r['truth_frac'] = f"{S.frac(nordna, r['chrom'], s, e):.3f}"
            print(r['locus'], r['chrom'], s, e, r['share'], r['truth_frac'], p, sep='\t', file=fh)
