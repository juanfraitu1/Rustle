#!/usr/bin/env python3
"""PREREG row 2210 (docs/PREREG_ct47a_extra_copy_2026-12-08.md): are reads that mismatch every reference copy one recurrent
sequence, and is that sequence in other genomes?

  extra_copy.py sites copies.gtf TIES.tsv.gz BAM CHROM START END OUT_PREFIX   variants (mismatch at every tied record of a read),
                their recurrence and linkage; OUT_PREFIX.kmers.tsv = 41-mers with the read base and with the reference base
  extra_copy.py scan KMERS.tsv FASTA NAME   exact hits of every k-mer, both strands -> lines NAME kmer_id contig pos strand
  extra_copy.py --selftest"""
import sys, os, gzip, collections
K = 20   # bases on each side of the variant
RCT = str.maketrans('ACGTacgt', 'TGCAtgca')
def rc(s): return s.translate(RCT)[::-1]

def recurrent(sup, cov):
    """sup / cov {variant: reads} -> variants with >= 5 reads and >= 0.10 of the covering reads"""
    return sorted(v for v in sup if sup[v] >= 5 and sup[v] >= 0.10 * cov[v])

def linkage(R, carried, covers):
    """R recurrent variants; carried {read: set of variants}; covers(read, variant) -> share of carrier reads that carry every
    other recurrent variant they cover"""
    car = [q for q in carried if carried[q] & set(R)]
    ok = sum(all(v in carried[q] for v in R if covers(q, v)) for q in car)
    return ok, len(car)

def sites(gtf, ties, bam, chrom, start, end, out):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
    import psv_labels as P, pysam, bisect
    RC = P.RC; _, RC.GEX = RC.E.load_loci(gtf); RC.IDX = {k: ([x for x, _, _ in v], max(b - x for x, b, _ in v)) for k, v in RC.GEX.items()}
    L = P.loci_of(gtf); ct = [g for g, v in L.items() if v[0] == chrom and v[1] < end and v[2] > start]
    at = collections.defaultdict(set)
    for l in gzip.open(ties, 'rt'):
        if l[0] == '#' or l.startswith('read\t'): continue
        q, g, gap = l.rstrip('\n').split('\t')[:3]
        if g in ct and int(gap) <= P.BAND: at[q].add(g)
    R = collections.defaultdict(dict)
    for g in ct:
        for q, x in P.fetch((bam, g, *L[g][:3], set(at)))[1].items(): R[q][g] = x
    anchor = max(ct, key=lambda g: sum(g in r for r in R.values()))
    B = pysam.AlignmentFile(bam); seq = {}   # read -> (sequence as aligned at the anchor, reverse?)
    for r in B.fetch(*L[anchor][:3]):
        if r.query_name in R and anchor in R[r.query_name] and r.query_sequence and not r.is_supplementary and r.query_name not in seq:
            seq[r.query_name] = (r.query_sequence, r.is_reverse)
    def st(rec, qp):
        runs, xs, rev = rec
        if qp in xs: return 'X', xs[qp]
        i = bisect.bisect_right(runs, (qp, float('inf'), 0)) - 1
        if i >= 0 and runs[i][0] <= qp < runs[i][1]:
            s, e, r = runs[i]; return '=', (r - (qp - s) if rev else r + (qp - s))
        return None, None
    carried = {}; span = {}; ctx = collections.defaultdict(collections.Counter)
    for q, recs in R.items():
        if anchor not in recs or q not in seq or len(recs) < 2: continue
        s, rev = seq[q]; Lq = len(s); vs = set()
        runs, xs, _ = recs[anchor]
        pos = [p for a, b, r in runs for p in ((r - (b - a) + 1, r + 1) if rev else (r, r + (b - a)))] + list(xs.values())
        span[q] = (min(pos), max(pos))
        for qp, rp in xs.items():
            if all(st(recs[g], qp)[0] == 'X' for g in recs):
                i = Lq - 1 - qp if rev else qp          # index in the sequence as aligned (reference strand)
                if i - K < 0 or i + K >= Lq: continue
                v = (rp, s[i]); vs.add(v); ctx[v][s[i - K:i + K + 1]] += 1
        carried[q] = vs
    sup = collections.Counter(v for vs in carried.values() for v in vs)
    cov = {v: sum(a <= v[0] <= b for a, b in span.values()) for v in sup}
    rec = recurrent(sup, cov); fa = pysam.FastaFile(os.environ['FASTA']); strand = L[anchor][3] if len(L[anchor]) > 3 else '?'
    print(f'# loci {len(ct)}, anchor {anchor}, reads with a record at the anchor {len(span)}, reads with >= 1 variant {sum(bool(v) for v in carried.values())}, distinct variants {len(sup)}')
    with open(out + '.kmers.tsv', 'w') as w:
        for v in sorted(sup, key=lambda v: -sup[v])[:30]:
            ref = fa.fetch(chrom, v[0], v[0] + 1).upper(); k = ctx[v].most_common(1)[0][0]
            print(f'variant {chrom}:{v[0] + 1} {ref}>{v[1]}  reads {sup[v]} of {cov[v]} covering' + ('  RECURRENT' if v in rec else ''))
            if v in rec:
                w.write(f'{v[0] + 1}_{ref}{v[1]}_read\t{k}\n{v[0] + 1}_{ref}{v[1]}_ref\t{k[:K] + ref + k[K + 1:]}\n')
    ok, n = linkage(rec, carried, lambda q, v: span[q][0] <= v[0] <= span[q][1])
    print(f'# N1 recurrent variants {len(rec)}; reads carrying one {n}, of them carrying every other they cover {ok}' + (f' = {ok / n:.2f}' if n else '')
          + ' -> ' + ('HOLDS' if rec and (len(rec) == 1 or ok >= 0.8 * n) else 'FAILS'))

def scan(kmers, fasta, name):
    ks = [l.split() for l in open(kmers) if l.strip()]
    def emit(c, s):
        s = s.upper()
        for kid, k in ks:
            for strand, x in (('+', k), ('-', rc(k))):
                i = s.find(x)
                while i >= 0: print(name, kid, c, i + K + 1, strand, sep='\t'); i = s.find(x, i + 1)
    c, buf = None, []
    for l in (gzip.open(fasta, 'rt') if fasta.endswith('.gz') else open(fasta)):
        if l[0] == '>':
            if c: emit(c, ''.join(buf))
            c, buf = l[1:].split()[0], []
        else: buf.append(l.strip())
    if c: emit(c, ''.join(buf))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert rc('AACG') == 'CGTT'
        assert recurrent({'a': 5, 'b': 4, 'c': 5}, {'a': 40, 'b': 10, 'c': 80}) == ['a']       # b too few reads, c under a tenth
        car = {'r1': {'a', 'b'}, 'r2': {'a'}, 'r3': {'b'}, 'r4': set()}
        assert linkage(['a', 'b'], car, lambda q, v: not (q == 'r3' and v == 'a')) == (2, 3)   # r2 covers b and lacks it; r3 does not cover a
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            open(d + '/k', 'w').write('x\tACGTA\n'); open(d + '/f', 'w').write('>c1\nttACG\nTAgg\n>c2\nTACGT\n')
            import io, contextlib; o = io.StringIO()
            globals()['K'] = 2
            with contextlib.redirect_stdout(o): scan(d + '/k', d + '/f', 'n')
            assert o.getvalue().split('\n')[:3] == ['n\tx\tc1\t5\t+', 'n\tx\tc1\t4\t-', 'n\tx\tc2\t3\t-'], o.getvalue()
        print('selftest ok')
    elif a[0] == 'sites': sites(a[1], a[2], a[3], a[4], int(a[5]), int(a[6]), a[7])
    elif a[0] == 'scan': scan(*a[1:4])
