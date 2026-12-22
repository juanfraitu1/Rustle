#!/usr/bin/env python3
"""Row 2607 part 1. sim.py plan TAG REF.gtf[.gz] REAL.bam GENOME.fa N OUTDIR | sim.py reads GENOME.fa OUTDIR (72 processes) | --selftest
plan: expression of the real library per RefSeq intron chain (exact) and single-exon gene -> OUTDIR/truth.tsv (key, gene, transcript, reads = the exact planted number, ...).
reads: OUTDIR/reads.fq, names tN.K (N = row of truth.tsv)."""
import sys, os, re, gzip, collections, multiprocessing as mp
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # sweep.py beside this file
from sweep import draw
COMP = str.maketrans('ACGTN', 'TGCAN'); NP = 72

def gtf(path):
    """-> {transcript: [contig, strand, gene, sorted exons 0-based]}"""
    T = {}
    for l in (gzip.open if path.endswith('.gz') else open)(path, 'rt'):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); g = re.search(r'gene_id "([^"]+)"', f[8]); T.setdefault(t, [f[0], f[6], g.group(1) if g else t, []])[3].append((int(f[3]) - 1, int(f[4])))
    for v in T.values(): v[3].sort()
    return T
def chain(ex): return tuple((a[1], b[0]) for a, b in zip(ex, ex[1:]) if b[0] > a[1])
def key(c, s, ch): return f'{c}{s}' + ','.join(f'{a}-{b}' for a, b in ch)

def count_contig(a):
    """primary reads of one contig: spliced -> per intron chain, unspliced -> per single-exon gene"""
    import pysam
    bam, c, monos = a; C = collections.Counter(); st = [m[0] for m in monos]; import bisect
    for r in pysam.AlignmentFile(bam).fetch(c):
        if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
        p, ch = r.reference_start, []
        for op, n in r.cigartuples:
            if op == 3: ch.append((p, p + n))
            if op in (0, 2, 3, 7, 8): p += n
        if ch: C[tuple(ch)] += 1
        else:
            i = bisect.bisect_right(st, r.reference_end); L = r.reference_end - r.reference_start; best = None
            for x, y, t in monos[max(0, i - 40):i]:
                o = min(y, r.reference_end) - max(x, r.reference_start)
                if o >= 0.8 * L and o >= 0.5 * (y - x) and (best is None or o > best[0]): best = (o, t)
            if best: C[best[1]] += 1
    return c, C

def plan(tag, ref, bam, fa, n, out):
    import pysam
    os.makedirs(out, exist_ok=True); T = gtf(ref); by = {}; mono = {}; genes = collections.defaultdict(set)
    for t, (c, s, g, ex) in T.items(): genes[g].add(t)
    for t, (c, s, g, ex) in sorted(T.items(), key=lambda x: (-sum(b - a for a, b in x[1][3]), x[0])):
        ch = chain(ex)
        if ch: by.setdefault((c, s, ch), t)
        elif all(not chain(T[u][3]) for u in genes[g]): mono.setdefault(g, t)          # the longest transcript of a gene without introns
    monos = collections.defaultdict(list)
    for g, t in mono.items(): c, s, _, ex = T[t]; monos[c].append((ex[0][0], ex[-1][1], t))
    refs = set(pysam.FastaFile(fa).references); L = [c for c in pysam.AlignmentFile(bam).references if c in refs]
    with mp.Pool(NP) as p: got = dict(p.imap_unordered(count_contig, [(bam, c, sorted(monos[c])) for c in L]))
    E = {t: got.get(c, {}).get(ch, 0) for (c, s, ch), t in by.items()}; E.update({t: got.get(T[t][0], {}).get(t, 0) for t in mono.values()})
    E = {t: k for t, k in E.items() if k and sum(b - a for a, b in T[t][3]) >= 200}
    ts = sorted(E); w = np.array([E[t] for t in ts], float); d = np.random.default_rng(2607).multinomial(n, w / w.sum())
    with open(out + '/truth.tsv', 'w') as o:
        o.write('transcript\tgene\tkey\treads\tlength\texons\treal_reads\n')
        for t, k in zip(ts, d):
            c, s, g, ex = T[t]; ch = chain(ex)
            if k: o.write(f'{t}\t{g}\t{key(c, s, ch) if ch else "mono"}\t{k}\t{sum(b - a for a, b in ex)}\t{",".join(f"{a}-{b}" for a, b in ex)}\t{E[t]}\n')
    print(f'{tag}: real primaries used {int(w.sum())}, transcripts {len(ts)}, planted {int((d > 0).sum())} transcripts of {len({T[t][2] for t, k in zip(ts, d) if k})} genes, {int(d.sum())} reads')

def part(a):
    import pysam
    fa, out, i, ref = a; F = pysam.FastaFile(fa); T = ref; w = open(f'{out}/p{i}.fq', 'w')
    for j, l in enumerate(list(open(out + '/truth.tsv'))[1:]):
        if j % NP != i: continue
        t, g, k, n, L, ex, _ = l.split('\t'); c, s = T[t]; q = ''.join(F.fetch(c, *map(int, x.split('-'))) for x in ex.split(',')).upper(); q = q[::-1].translate(COMP) if s == '-' else q
        q = re.sub('[^ACGT]', 'A', q)
        for r in range(int(n)): x = draw(q, 0.005, (2607, j, r)); w.write(f'@t{j}.{r}\n{x}\n+\n{"I" * len(x)}\n')
    w.close()
def reads(fa, out, ref):
    T = {t: (v[0], v[1]) for t, v in gtf(ref).items()}
    with mp.Pool(NP) as p: p.map(part, [(fa, out, i, T) for i in range(NP)])

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'plan': plan(a[1], a[2], a[3], a[4], int(a[5]), a[6])
    elif a[0] == 'reads': reads(*a[1:4])
    else:
        assert chain([(0, 10), (20, 30), (30, 40)]) == ((10, 20),) and key('c', '+', ((10, 20),)) == 'c+10-20'; print('ok')
