#!/usr/bin/env python3
"""Seed-free gene families from shared exons, genome-wide (register 2035).

    exon_families.py prep     FAMILIES.gtf GENOME.fa OUT_PREFIX [REPEATS.bed]   -> OUT_PREFIX.{fa,loci.tsv}
    minimap2 -c -X -x asm20 -k15 -w10 -N 200 -p 0.05 OUT_PREFIX.fa OUT_PREFIX.fa > OUT_PREFIX.paf
    exon_families.py families OUT_PREFIX [SPANS.paf GATE [ADD [ADD.paf [KEEP.pairs]]]] -> OUT_PREFIX.{edges.tsv,copies.tsv} + counts
    (register 2072) KEEP.pairs = tab-separated locus pairs (read candidates) whose spliced edge passes the gate whatever its
    coverage; outputs then OUT_PREFIX.g{GATE}m{ADD}k.*
    (register 2067) with SPANS.paf (graph_pair_similarity.py spans + minimap2 asm20 of the whole spans, introns included,
    repeats as N): a spliced edge also needs locus coverage >= GATE = aligned span bases / span bases, the lower of the two
    loci; with ADD, two loci with locus coverage >= ADD get an edge without sharing exons ('span'). Outputs then go to
    OUT_PREFIX.g{GATE}[a{ADD}].{edges,copies}.tsv. With ADD.paf (register 2068: every spliced locus aligned to the spans set)
    the span-only edges come from ADD.paf instead, outputs OUT_PREFIX.g{GATE}m{ADD}.*.

One sequence per locus: EVERY exon of every isoform, overlapping exons merged, joined in genome order (repeats as N).
An exon of A is SHARED with B when at least half of it lies in A's stretches aligned to B. EDGE between two spliced loci:
each has >= 2 exons shared with the other, and the locus with fewer exons has at least half of its exons shared. EDGE between
two single-exon loci: the alignment covers >= half of the shorter exon and >= 200 bases. No edge between a spliced and a
single-exon locus (the unspliced-members rule's case), nor between loci that overlap on the genome.
FAMILY = a connected component of >= 2 loci. No seed, no clustering parameter. OUT_PREFIX.copies.tsv has the columns
pairscore.py reads (family_id, chrom, strand, exons)."""
import sys, os, re, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

def union(iv):
    m = []
    for a, b in sorted(iv):
        if m and a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
        else: m.append([a, b])
    return [tuple(x) for x in m]

def prep(gtf, fasta, out, repeats=None):
    import pysam
    from lookalike import mask
    rp = collections.defaultdict(list)
    if repeats:
        for l in open(repeats): f = l.split('\t'); rp[f[0]].append((int(f[1]), int(f[2])))
    rp = {c: union(v) for c, v in rp.items()}; rs = {c: [a for a, _ in v] for c, v in rp.items()}
    ex = collections.defaultdict(list); meta = {}; reads = collections.Counter()
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9: continue
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'exon': ex[g].append((int(f[3]) - 1, int(f[4]))); meta[g] = (f[0], f[6])
        elif f[2] == 'transcript': reads[g] += int((re.search(r'reads "(\d+)"', f[8]) or [0, 0])[1])
    fa = pysam.FastaFile(fasta)
    with open(out + '.fa', 'w') as w, open(out + '.loci.tsv', 'w') as t:
        for g, e in ex.items():
            e = union(e); c, st = meta[g]; w.write(f'>{g}\n' + ''.join(mask(fa.fetch(c, a, b).upper(), a, rs.get(c, []), rp.get(c, [])) for a, b in e) + '\n')
            t.write(f'{g}\t{c}\t{st}\t{reads[g]}\t{",".join(f"{a}-{b}" for a, b in e)}\n')

def shared(spans, cuts):
    """Number of exons (cuts = [(start, end)] in the joined sequence) with >= half their bases inside the merged spans."""
    m = union(spans); n = 0
    for a, b in cuts:
        if sum(max(0, min(b, y) - max(a, x)) for x, y in m) * 2 >= b - a: n += 1
    return n

def locus_cov(paf):
    """Locus coverage per pair of the spans PAF: (a, b) sorted -> min over the two loci of union(aligned) / span length."""
    sp = collections.defaultdict(lambda: ([], [])); n = {}
    for l in open(paf):
        f = l.split('\t', 9)
        if f[0] == f[5]: continue
        n[f[0]] = int(f[1]); n[f[5]] = int(f[6]); a, b = sorted((f[0], f[5])); q = (int(f[2]), int(f[3])); t = (int(f[7]), int(f[8]))
        sp[(a, b)][0].append(q if f[0] == a else t); sp[(a, b)][1].append(t if f[0] == a else q)
    return {k: min(sum(y - x for x, y in union(sa)) / n[k[0]], sum(y - x for x, y in union(sb)) / n[k[1]]) for k, (sa, sb) in sp.items()}

def families(out, span_paf=None, gate=None, add=None, add_paf=None, keep=None):
    gate = float(gate) if gate else None; add = float(add) if add else None
    C = locus_cov(span_paf) if span_paf else {}; tag = f'.g{gate}' + (f'{"m" if add_paf else "a"}{add}' if add else '') if span_paf else ''
    CA = locus_cov(add_paf) if add_paf else C
    K = {tuple(sorted(l.split()[:2])) for l in open(keep)} if keep else set(); tag += 'k' if keep else ''
    L = {}
    for l in open(out + '.loci.tsv'):
        g, c, st, rd, e = l.rstrip('\n').split('\t'); e = [tuple(map(int, x.split('-'))) for x in e.split(',')]; cuts = []; x = 0
        for a, b in e: cuts.append((x, x + b - a)); x += b - a
        L[g] = (c, st, int(rd), e, cuts)
    sp = collections.defaultdict(lambda: ([], []))
    for l in open(out + '.paf'):
        f = l.split('\t', 10)
        if f[0] == f[5]: continue
        a, b = sorted((f[0], f[5])); q = (int(f[2]), int(f[3])); t = (int(f[7]), int(f[8])); s = sp[(a, b)]
        if f[0] == a: s[0].append(q); s[1].append(t)
        else: s[0].append(t); s[1].append(q)
    par = {g: g for g in L}
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    ne = collections.Counter()
    with open(out + tag + '.edges.tsv', 'w') as w:
        w.write('a\tb\texons_a\tshared_a\texons_b\tshared_b\tkind\n')
        for (a, b), (sa, sb) in sp.items():
            A, B = L[a], L[b]
            if A[0] == B[0] and A[3][0][0] < B[3][-1][1] and B[3][0][0] < A[3][-1][1]: continue
            na, nb = len(A[3]), len(B[3])
            if na == 1 and nb == 1:
                cov = sum(y - x for x, y in union(sa)); ok = cov >= 200 and cov * 2 >= min(A[4][0][1], B[4][0][1]); ka = kb = int(ok); kind = 'unspliced'
            elif na >= 2 and nb >= 2:
                ka, kb = shared(sa, A[4]), shared(sb, B[4]); small = (ka, na) if na <= nb else (kb, nb); ok = ka >= 2 and kb >= 2 and small[0] * 2 >= small[1]; kind = 'spliced'
            else: continue
            if ok and kind == 'spliced' and gate is not None: ok = C.get((a, b), 0.0) >= gate or (a, b) in K
            if ok: par[find(a)] = find(b); ne[kind] += 1; w.write(f'{a}\t{b}\t{na}\t{ka}\t{nb}\t{kb}\t{kind}\n')
    if add is not None:
        for (a, b), v in CA.items():
            A, B = L[a], L[b]
            if v < add or find(a) == find(b) or (A[0] == B[0] and A[3][0][0] < B[3][-1][1] and B[3][0][0] < A[3][-1][1]): continue
            par[find(a)] = find(b); ne['span'] += 1
            with open(out + tag + '.edges.tsv', 'a') as w: w.write(f'{a}\t{b}\t{len(A[3])}\t.\t{len(B[3])}\t.\tspan\n')
    comp = collections.defaultdict(list)
    for g in L: comp[find(g)].append(g)
    fams = sorted((v for v in comp.values() if len(v) >= 2), key=len, reverse=True)
    with open(out + tag + '.copies.tsv', 'w') as w:
        w.write('family_id\tcopy_idx\ttid\tchrom\tstart\tend\tn_exon\tstrand\tn_reads\texons\n')
        for i, v in enumerate(fams):
            for k, g in enumerate(sorted(v)):
                c, st, rd, e, _ = L[g]; w.write(f'XF{i}\t{k}\t{g}\t{c}\t{e[0][0]}\t{e[-1][1]}\t{len(e)}\t{st}\t{rd}\t{",".join(f"{a}-{b}" for a, b in e)}\n')
    print(f'loci {len(L)}; edges spliced {ne["spliced"]}, unspliced {ne["unspliced"]}, span {ne["span"]}; families of >= 2: {len(fams)} with {sum(map(len, fams))} loci; largest {[len(v) for v in fams[:5]]}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert union([(5, 9), (0, 6), (20, 30)]) == [(0, 9), (20, 30)] and shared([(0, 60), (150, 200)], [(0, 100), (100, 200), (200, 300)]) == 2
        import tempfile
        with tempfile.NamedTemporaryFile('w', suffix='.paf', delete=False) as t:   # B covered 60 of 100 by A twice over, A 80 of 80
            t.write('A\t80\t0\t80\t+\tB\t100\t0\t40\n'); t.write('B\t100\t30\t60\t+\tA\t80\t0\t30\n')
        assert locus_cov(t.name) == {('A', 'B'): 0.6}; os.unlink(t.name)
        print('exon_families selftest ok')
    elif sys.argv[1] == 'prep': prep(*sys.argv[2:6])
    else: families(*sys.argv[2:8])
