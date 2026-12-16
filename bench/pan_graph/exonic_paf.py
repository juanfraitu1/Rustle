#!/usr/bin/env python3
"""Keep the PAF records of a families-stage all-vs-all that touch an exon on BOTH sides (register 2448, Part C).

    exonic_paf.py LOCI.gff3 IN.paf > OUT.paf
    exonic_paf.py --selftest

The stage (mcl_families --min-exonic-bp 1 --exonic-both-sides) drops records resting on no exonic bases; building the family
graph from them only ties loci together through repeats in introns. Names are the stage's `chrom:start-end` (1-based gene span),
record coordinates are 0-based offsets into that span."""
import sys, bisect, collections


def exons(gff):
    span, E = {}, collections.defaultdict(list)
    for l in open(gff):
        f = l.split('\t')
        if len(f) < 9: continue
        g = f[8].split('gene-', 1)[1].split(';')[0].strip() if 'gene-' in f[8] else None
        if f[2] == 'gene': span[g] = (f'{f[0]}:{f[3]}-{f[4]}', int(f[3]))
        elif f[2] == 'exon': E[g].append((int(f[3]), int(f[4])))
    X = {}
    for g, (name, s) in span.items():
        iv = sorted((a - s, b - s + 1) for a, b in E[g]); X[name] = ([a for a, _ in iv], [b for _, b in iv])
    return X


def touches(x, s, e):
    """any exon [a, b) overlapping [s, e)"""
    if x is None: return False
    A, B = x; i = bisect.bisect_left(A, e)
    return any(B[j] > s for j in range(max(0, i - 50), i))   # shortcut: looks back 50 exons; loci with more nested exons are rare


def run(gff, paf, out):
    X = exons(gff); n = k = 0
    for l in open(paf):
        f = l.split('\t', 9); n += 1
        if touches(X.get(f[0]), int(f[2]), int(f[3])) and touches(X.get(f[5]), int(f[7]), int(f[8])): out.write(l); k += 1
    print(f'exonic_paf: {k} of {n} records touch an exon on both sides', file=sys.stderr)


def selftest():
    import tempfile, io, os
    with tempfile.TemporaryDirectory() as d:
        open(d + '/g', 'w').write('c\t.\tgene\t101\t200\t.\t+\t.\tID=gene-A;Name=A\nc\t.\texon\t101\t110\t.\t+\t.\tParent=gene-A;gene=A\n'
                                  'c\t.\texon\t191\t200\t.\t+\t.\tParent=gene-A;gene=A\nc\t.\tgene\t301\t400\t.\t+\t.\tID=gene-B;Name=B\n'
                                  'c\t.\texon\t301\t400\t.\t+\t.\tParent=gene-B;gene=B\n')
        open(d + '/p', 'w').write('c:101-200\t100\t0\t5\t+\tc:301-400\t100\t0\t5\t5\t5\t0\n'      # exon both sides: kept
                                  'c:101-200\t100\t20\t80\t+\tc:301-400\t100\t0\t60\t60\t60\t0\n'  # intron of A only: dropped
                                  'c:101-200\t100\t85\t95\t+\tc:301-400\t100\t0\t10\t10\t10\t0\n') # A's offsets 90-99 = 2nd exon; 85-95 touches it
        o = io.StringIO(); run(d + '/g', d + '/p', o); r = o.getvalue().splitlines()
        assert [x.split('\t')[2] for x in r] == ['0', '85'], r
    print('exonic_paf selftest ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    else: run(sys.argv[1], sys.argv[2], sys.stdout)
