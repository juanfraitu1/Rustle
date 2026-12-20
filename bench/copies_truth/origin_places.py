#!/usr/bin/env python3
"""Do the reads at a place that only secondary alignments cover originate there, by the individual's own haplotypes (register 2534).

    origin_places.py OUT_PREFIX BAM REF.fa MAT.mmi PAT.mmi        (OUT_PREFIX.sample.tsv / .places.tsv from secondary_places.py --dump K)
    origin_places.py report OUT_PREFIX [.origin_full.tsv | .origin_unique.tsv]
    origin_places.py where OUT_PREFIX BAM [SUFFIX]     origin places inside / near / away from their reads' primaries

The origin test is neutral_truth.py's (hap_hits, same_place under NT_REPAIR=1) without its limit to places within 0.8 of the
best AS: the read and the reference bases of its record at the place are aligned to both haplotypes; decidable = the read has a
near-perfect hit and the place's bases are located near-perfectly; origin = the two name one place.
Writes OUT_PREFIX.origin.tsv (one row per place)."""
import sys, os, collections, statistics, subprocess
BANDS = ((3, '0-3'), (10, '4-10'), (50, '11-50'), (200, '51-200'), (1 << 60, '>200'))
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

def band(g): return next(n for m, n in BANDS if g <= m)

def auc(pos, neg):
    """probability that a positive ranks above a negative (ties half)"""
    if not pos or not neg: return None
    v = sorted([(x, 1) for x in pos] + [(x, 0) for x in neg]); r = 0.0; i = 0
    while i < len(v):
        j = i
        while j < len(v) and v[j][0] == v[i][0]: j += 1
        r += sum(k for _, k in v[i:j]) * ((i + j + 1) / 2); i = j
    return (r - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))

def run(argv):
    out, bam, ref, mat, pat = argv; os.environ['NT_REPAIR'] = '1'
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import neutral_truth as NT, pysam
    S = [l.rstrip('\n').split('\t') for l in open(out + '.sample.tsv')][1:]
    with open(out + '.names', 'w') as w: w.write('\n'.join(sorted({s[1] for s in S})) + '\n')
    rfa = out + '.reads.fa'; cfa = out + '.placements.fa'; n = 0
    p = subprocess.Popen(['samtools', 'view', '-@', '16', '-F', '0x904', '-N', out + '.names', bam], stdout=subprocess.PIPE, text=True)
    rlen = {}
    with open(rfa, 'w') as w:
        for l in p.stdout:
            f = l.split('\t', 10)
            if f[9] != '*': rlen[f[0]] = len(f[9]); w.write(f">{f[0]}\n{f[9].translate(COMP)[::-1] if int(f[1]) & 16 else f[9]}\n"); n += 1
    assert p.wait() == 0 and n, 'samtools view failed or no read sequence'
    fa = pysam.FastaFile(ref)
    with open(cfa, 'w') as w:
        for pl, q, st, bl, *_ in S:
            c = pl.rsplit(':', 1)[0]; s = ''.join(fa.fetch(c, *map(int, b.split('-'))) for b in bl.split(',')).upper()
            w.write(f">{q}|{pl}\n{s.translate(COMP)[::-1] if st == '-' else s}\n")
    H = collections.defaultdict(list)
    for hap, mmi in (('mat', mat), ('pat', pat)):
        for src in (rfa, cfa):
            for k, v in NT.hap_hits(src, mmi, hap).items(): H[k] += v
    near = lambda h: h[4] <= max(2, 0.003 * h[5])
    feat = {f'{r[0]}:{r[1]}-{r[2]}': r for r in (l.rstrip('\n').split('\t') for l in list(open(out + '.places.tsv'))[1:])}
    for suffix, full, uniq in (('.origin.tsv', 0.0, 0), ('.origin_full.tsv', 0.9, 0), ('.origin_unique.tsv', 0.9, 1)):   # amendment 1: the read's hit covers >= 0.9 of the read; 2: the place's bases sit at one site per haplotype
        P = collections.defaultdict(lambda: [0, 0, 0, []])
        for pl, q, st, bl, gap, de, share in S:
            d = P[pl]; d[0] += 1; d[3].append(float(de)); hs = [h for h in H.get(q, []) if h[5] >= full * rlen.get(q, 1 << 60)]; best = min(hs, key=lambda h: (h[4], -h[5])) if hs else None
            if not best or not near(best): continue
            org = [h for h in hs if h[4] == best[4] and h[5] >= 0.98 * best[5]]; ch = H.get(f'{q}|{pl}', []); bh = {}
            for h in ch: bh[h[0]] = min(bh.get(h[0], (10 ** 9, 0)), (h[4], h[5]))
            loc = [h for h in ch if h[4] <= bh[h[0]][0] + 2 and bh[h[0]][0] <= max(2, 0.003 * bh[h[0]][1])]
            if not loc or (uniq and any(a[0] == b[0] and not (a[1] == b[1] and a[2] < b[3] and b[2] < a[3]) for a in loc for b in loc)): continue
            d[1] += 1; d[2] += any(NT.same_place(a, b) for a in loc for b in org)
        with open(out + suffix + '.tmp', 'w') as w:
            w.write('place\tsampled\tdecidable\toriginating\treads\tgap_median\tread_share\tde_median\tclass\tgene\n')
            for pl, (n_, dec, org, de) in P.items():
                r = feat[pl]; w.write('\t'.join(map(str, [pl, n_, dec, org, r[3], r[4], r[6], statistics.median(de), r[9], r[10]])) + '\n')
        os.replace(out + suffix + '.tmp', out + suffix); report([out, suffix])


def report(argv):
    out = argv[0]; suffix = argv[1] if len(argv) > 1 else '.origin.tsv'; R = [l.rstrip('\n').split('\t') for l in open(out + suffix)][1:]; sh = lambda a, b: f'{a / b:.4f}' if b else 'NA'
    J = [r for r in R if int(r[2]) >= 3]; O = [r for r in J if int(r[3]) >= 3]; N = [r for r in J if int(r[3]) == 0]; one = [r for r in R if int(r[3]) >= 1]
    print(f'## {out}{suffix}: places {len(R)}, judged (>= 3 decidable sampled reads) {len(J)}, origin places (>= 3 originating) {len(O)} ({sh(len(O), len(J))} of judged), judged with no originating read {len(N)}, any place with >= 1 originating read {len(one)}')
    print('band\tplaces\tjudged\torigin_places\tshare_of_judged')
    for _, b in BANDS:
        j = [r for r in J if band(float(r[5])) == b]; print('\t'.join([b, str(sum(band(float(r[5])) == b for r in R)), str(len(j)), str(sum(int(r[3]) >= 3 for r in j)), sh(sum(int(r[3]) >= 3 for r in j), len(j))]))
    print(f'origin places with gap median <= 50: {sum(float(r[5]) <= 50 for r in O)} of {len(O)}; called at gap median <= 10: {sum(float(r[5]) <= 10 for r in J)} judged places, {sum(float(r[5]) <= 10 for r in O)} origin (precision {sh(sum(float(r[5]) <= 10 for r in O), sum(float(r[5]) <= 10 for r in J))})')
    for lab, col, sign in (('gap median (lower)', 5, -1), ('share of the read aligned (higher)', 6, 1), ('reads (higher)', 4, 1), ('divergence de (lower)', 7, -1)):
        a = auc([sign * float(r[col]) for r in O], [sign * float(r[col]) for r in N]); med = lambda v: statistics.median(float(r[col]) for r in v) if v else 'NA'
        print(f'AUC {lab}: {"NA" if a is None else round(a, 3)}; median origin {med(O)} v no origin {med(N)}')
    k = collections.Counter(r[8] for r in O); print('origin places by annotation: ' + ', '.join(f'{x} {n}' for x, n in k.most_common()))
    for r in sorted(O, key=lambda r: -int(r[3]))[:25]: print('  ' + '\t'.join(r))

def where(argv):
    """post hoc (register 2534): is an origin place inside the span of its reads' own primary alignments (a block the primary lacks) or another locus"""
    out, bam = argv[:2]; suffix = argv[2] if len(argv) > 2 else '.origin_unique.tsv'
    O = {r[0] for r in (l.split('\t') for l in list(open(out + suffix))[1:]) if int(r[2]) >= 3 and int(r[3]) >= 3}
    S = [s for s in (l.rstrip('\n').split('\t') for l in list(open(out + '.sample.tsv'))[1:]) if s[0] in O]
    with open(out + '.where.names', 'w') as w: w.write('\n'.join(sorted({s[1] for s in S})) + '\n')
    prim = {}
    for l in subprocess.Popen(['samtools', 'view', '-@', '16', '-F', '0x904', '-N', out + '.where.names', bam], stdout=subprocess.PIPE, text=True).stdout:
        f = l.split('\t', 6); e = int(f[3]) - 1; n = ''
        for ch in f[5]:
            if ch.isdigit(): n += ch
            else: e += int(n) if ch in 'MDN=X' else 0; n = ''
        prim[f[0]] = (f[2], int(f[3]) - 1, e)
    k = collections.defaultdict(collections.Counter)
    for pl, q, *_ in S:
        c, se = pl.rsplit(':', 1); a, b = map(int, se.split('-')); pc, ps, pe = prim.get(q, ('', 0, 0))
        k[pl]['inside' if pc == c and ps <= a and b <= pe else 'within_1Mb' if pc == c and a < pe + 1000000 and ps - 1000000 < b else 'elsewhere'] += 1
    v = collections.Counter(max(x, key=x.get) for x in k.values())
    print(f'## {out}{suffix}: {len(O)} origin places by where most of their sampled reads have the primary: ' + ', '.join(f'{x} {v[x]}' for x in ('inside', 'within_1Mb', 'elsewhere')))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert auc([3, 4], [1, 2]) == 1.0 and auc([1, 2], [3, 4]) == 0.0 and auc([1], [1]) == 0.5 and auc([], [1]) is None and band(50) == '11-50'
        print('origin_places selftest ok')
    elif sys.argv[1] == 'report': report(sys.argv[2:])
    elif sys.argv[1] == 'where': where(sys.argv[2:])
    else: run(sys.argv[1:])
