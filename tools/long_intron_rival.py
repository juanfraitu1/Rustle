#!/usr/bin/env python3
"""long_intron_rival.py BAM FINAL.gtf OUT.gtf OUT.tsv [AS_WINDOW=10 [THREADS=8]] -> OUT.gtf (FINAL.gtf without the transcripts that carry a doubtful
long intron) and OUT.tsv (every intron > 200 kb: support reads, reads with a rival, doubtful). Driver switch RUSTLE_LONG_INTRON_RIVAL
(default 1 since 2026-12-19, 0 = off; register 2511: held out it removes 0-3 long introns and no correct chain; on mouse ES 67 cross-copy ones). Never reads an annotation.
Doubtful: >= 50 % of the primary reads carrying the exact intron have another record (secondary / supplementary) with
AS >= primary AS - window and no N >= 200 kb.
The driver runs `utilities long-intron-rival` (src/gtf_filters.rs, same bytes; register 2570)."""
import sys, re, subprocess, collections, os
LONG = 200_000
def juncs(pos, cig):                                   # (donor, acceptor) in GTF terms: last base of exon, first base of next
    p = pos - 1; out = []
    for ln, op in re.findall(r'(\d+)([MIDNSHP=X])', cig):
        ln = int(ln)
        if op == 'N': out.append((p, p + ln + 1))
        if op in 'MDN=X': p += ln
    return out
def doubtful(support, recs, w):
    """support: read names; recs: name -> [(is_primary, AS, longest_N)] -> (reads with a rival, doubtful)"""
    n = 0
    for r in support:
        P = [x for x in recs[r] if x[0]]
        if P and any(not x[0] and x[1] >= P[0][1] - w and x[2] < LONG for x in recs[r]): n += 1
    return n, len(support) > 0 and n * 2 >= len(support)
assert doubtful(['a', 'b'], {'a': [(1, 100, LONG), (0, 95, 0)], 'b': [(1, 100, LONG), (0, 80, 0)]}, 10) == (1, True)
assert doubtful(['a'], {'a': [(1, 100, LONG), (0, 95, LONG + 5)]}, 10) == (0, False)
assert juncs(101, '10M5N10M') == [(110, 116)]
if __name__ == '__main__':
    bam, gtf, out_gtf, out_tsv = sys.argv[1:5]; w = int(sys.argv[5]) if len(sys.argv) > 5 else 10; th = sys.argv[6] if len(sys.argv) > 6 else '8'
    tx = collections.defaultdict(list)
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon': tx[re.search(r'transcript_id "([^"]+)"', f[8]).group(1)].append((f[0], int(f[3]), int(f[4])))
    carriers = collections.defaultdict(set)
    for t, ex in tx.items():
        ex.sort()
        for a, b in zip(ex, ex[1:]):
            if b[1] - a[2] - 1 > LONG: carriers[(a[0], a[2], b[1])].add(t)
    support = collections.defaultdict(set)
    # one call for every donor (each samtools call reloads the .bai): a read with junction (d, a) covers d, so it is printed
    for l in subprocess.run(['samtools', 'view', '-F', '2308', '-@', th, bam, *(f'{c}:{d}-{d}' for c, d, a in sorted(carriers))],
                            capture_output=True, text=True, check=True).stdout.splitlines() if carriers else []:
        f = l.split('\t')
        for d, a in juncs(int(f[3]), f[5]):
            if (f[2], d, a) in carriers: support[(f[2], d, a)].add(f[0])
    names = set().union(*support.values()) if support else set()
    recs = collections.defaultdict(list)
    if names:
        nf = out_tsv + '.names.txt'; open(nf, 'w').write('\n'.join(names) + '\n')
        for l in subprocess.run(['samtools', 'view', '-F', '4', '-N', nf, '-@', th, bam], capture_output=True, text=True, check=True).stdout.splitlines():
            f = l.split('\t'); fl = int(f[1]); J = juncs(int(f[3]), f[5])
            m = re.search(r'\tAS:i:(-?\d+)', l)   # no AS tag = 0, as as_table counts it (a crash turned the filter off)
            recs[f[0]].append((fl & 2304 == 0, int(m.group(1)) if m else 0, max([b - a - 1 for a, b in J], default=0)))
        os.remove(nf)
    drop = set()
    with open(out_tsv, 'w') as o:
        o.write('chrom\tdonor\tacceptor\tlen\ttranscripts\tsupport\twith_rival\tdoubtful\n')
        for k in sorted(carriers):
            n, d = doubtful(support[k], recs, w)
            if d: drop |= carriers[k]
            o.write('\t'.join(map(str, [*k, k[2] - k[1] - 1, len(carriers[k]), len(support[k]), n, int(d)])) + '\n')
    with open(out_gtf, 'w') as o:
        for l in open(gtf):
            m = re.search(r'transcript_id "([^"]+)"', l)
            if not (m and m.group(1) in drop): o.write(l)
    print(f'long_intron_rival: {len(carriers)} introns > 200 kb, {sum(1 for k in carriers if doubtful(support[k], recs, w)[1])} doubtful, {len(drop)} transcripts removed')
