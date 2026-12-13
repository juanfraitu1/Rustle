#!/usr/bin/env python3
"""Are assembled loci that look alike annotated relatives, and the reverse? (register 2021)

    lookalike.py prep  FAMILIES.gtf GENOME.fa OUT_PREFIX [REPEATS.bed]   -> OUT_PREFIX.{fa,loci.tsv}  (BED: repeat bases written as N)
    minimap2 -c -X -x asm20 -k15 -w10 -N 200 -p 0.05 OUT_PREFIX.fa OUT_PREFIX.fa > OUT_PREFIX.paf
    lookalike.py score OUT_PREFIX RELATED.gtf RELATIONS.tsv              -> OUT_PREFIX.{pairs.tsv,json} + the tables on stdout

One sequence per locus as retro_edges.read_loci picks it: an unspliced locus (U) = its longest single exon, a spliced locus (S) =
the exons of its most-reads spliced transcript joined. ALIKE = pair_similarity.similar (row 1957): aligned bases cover >= 30% of the
shorter sequence's non-N bases and >= 200 bases. Relative = any relation of RELATIONS.tsv but readthrough, or one related_group.
Pairs overlapping on the genome or on one annotated gene are set aside."""
import sys, os, re, json, random, bisect, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))   # shared with the pipeline's own scripts
import retro_edges as RE
from pair_similarity import similar, union_len
BINS = [0.1, 0.3, 0.5, 0.8]; RECENT = ('paralog_recent', 'pseudogene_of', 'same_source')

def mask(seq, a, starts, iv):
    """Bases of seq (genome start a) inside the sorted disjoint intervals iv become N."""
    s = list(seq); b = a + len(s); k = max(0, bisect.bisect_right(starts, a) - 1)
    while k < len(iv) and iv[k][0] < b:
        for i in range(max(a, iv[k][0]) - a, min(b, iv[k][1]) - a): s[i] = 'N'
        k += 1
    return ''.join(s)

def prep(gtf, fasta, out, repeats=None):
    import pysam
    from place_classes import merged
    rp = collections.defaultdict(list)
    if repeats:
        for l in open(repeats): f = l.split('\t'); rp[f[0]].append((int(f[1]), int(f[2])))
    rp = {c: merged(v) for c, v in rp.items()}; rs = {c: [a for a, _ in v] for c, v in rp.items()}
    fa = pysam.FastaFile(fasta)
    with open(out + '.fa', 'w') as w, open(out + '.loci.tsv', 'w') as t:
        for g, (k, c, st, e, span) in RE.read_loci(gtf).items():
            seq = ''.join(mask(fa.fetch(c, a, b).upper(), a, rs.get(c, []), rp.get(c, [])) for a, b in e)
            w.write(f'>{g}\n{seq}\n'); t.write(f'{g}\t{k}\t{c}\t{st}\t{span[0]}\t{span[1]}\t\t{",".join(f"{a}-{b}" for a, b in e)}\t{len(seq) - seq.count("N")}\n')

def score(pre, rgtf, rels):
    loci = {}; L = {}
    for l in open(pre + '.loci.tsv'):
        g, k, c, st, a, b, j, e, n = l.rstrip('\n').split('\t'); loci[g] = (k, c, st, int(a), int(b), [], [tuple(map(int, x.split('-'))) for x in e.split(',')]); L[g] = int(n)
    gene, grp = RE.gene_of(loci, rgtf); orphan = set(); rel = {}
    for l in open(rgtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'gene' and 'pseudogene' in (re.search(r'gene_biotype "([^"]+)"', f[8]) or ['', ''])[1] and 'pseudogene_parent "' not in f[8]: orphan.add(re.search(r'gene_id "([^"]+)"', f[8]).group(1))
    for l in list(open(rels))[1:]:
        a, _, b, _, r, _ = l.rstrip('\n').split('\t')
        if r != 'readthrough' and rel.get((a, b)) not in RECENT: rel[(a, b)] = rel[(b, a)] = r   # a recent class wins over paralog_older
    related = lambda a, b: (a, b) in rel or (grp.get(a) is not None and grp.get(a) == grp.get(b))
    apart = lambda x, y: not (loci[x][1] == loci[y][1] and loci[x][3] < loci[y][4] and loci[x][4] > loci[y][3])
    iv = collections.defaultdict(list)
    for l in open(pre + '.paf'):
        f = l.split('\t', 10)
        if f[0] == f[5]: continue
        a, b = sorted((f[0], f[5])); iv[(a, b)].append((int(f[2]), int(f[3])) if f[0] == a else (int(f[7]), int(f[8])))
    cov = {k: union_len(v) for k, v in iv.items()}
    alike = lambda x, y: similar(cov.get(tuple(sorted((x, y))), 0), L[x], L[y])
    kind = lambda x, y: ''.join(sorted(loci[x][0] + loci[y][0]))
    def verdict(x, y):
        a, b = gene.get(x), gene.get(y)
        return 'unannotated' if a is None or b is None else 'same gene' if a == b else 'related' if related(a, b) else 'orphan' if a in orphan or b in orphan else 'unrelated'
    nU = sum(v[0] == 'U' for v in loci.values()); out = {'loci': {'U': nU, 'S': len(loci) - nU, 'annotated': len(gene)}, 'aligned_pairs': len(cov)}
    print(f'loci {len(loci)} ({nU} unspliced), with an annotated gene {len(gene)}; aligned pairs {len(cov)}')
    T = collections.defaultdict(collections.Counter)   # (kind, bin) -> verdict counts; bin = share of the shorter sequence aligned
    with open(pre + '.pairs.tsv', 'w') as w:
        w.write('locus_a\tlocus_b\tkind\taligned\tshare_of_shorter\talike\tverdict\n')
        for (x, y), c in cov.items():
            if not apart(x, y): continue
            m = min(L[x], L[y]); f = c / max(1, m); ok = similar(c, L[x], L[y]); v = verdict(x, y); k = kind(x, y)
            b = bisect.bisect_right(BINS, f) if c >= 200 else -1   # -1 = under 200 aligned bases
            for kk in (k, 'all'): T[(kk, b)][v] += 1; T[(kk, 'alike' if ok else 'not alike')][v] += 1
            w.write(f'{x}\t{y}\t{k}\t{c}\t{f:.3f}\t{int(ok)}\t{v}\n')
    P = lambda C: (C['related'], C['related'] + C['unrelated'] + C['orphan'], C['related'] + C['unrelated'])
    print('C1 / C2: aligned pairs of loci apart on the genome\nkind\tclass\tpairs\tunannotated\tsame gene\tjudged\trelatives\tshare\tshare without parentless pseudogenes')
    out['bins'] = {}
    for kk in ('all', 'SS', 'SU', 'UU'):
        for b in ['alike', 'not alike', -1, 0, 1, 2, 3, 4]:
            C = T[(kk, b)]; r, j, j2 = P(C); name = b if isinstance(b, str) else '< 200 bases' if b < 0 else f'{([0] + BINS)[b]}-{(BINS + [1])[b]}'
            out['bins'][f'{kk}|{name}'] = {'pairs': sum(C.values()), 'judged': j, 'related': r, 'judged_no_orphan': j2}
            print(kk, name, sum(C.values()), C['unannotated'], C['same gene'], j, r, f'{r / max(1, j):.3f}', f'{r / max(1, j2):.3f}', sep='\t')
    random.seed(2021); ann = sorted(g for g in loci if g in gene); n = r = s = 0
    while n < 20000:
        x, y = random.sample(ann, 2)
        if gene[x] == gene[y] or not apart(x, y): continue
        n += 1; r += related(gene[x], gene[y]); s += alike(x, y)
    out['random'] = {'pairs': n, 'related': r, 'alike': s}
    print(f'C3: random pairs of annotated loci: relatives {r} of {n} ({r / n:.4f}); alike {s} of {n} ({s / n:.4f})')
    by = collections.defaultdict(list)
    for x, g in gene.items(): by[g].append(x)
    R = collections.defaultdict(lambda: [0, 0]); seen = set()
    for (a, b), c in rel.items():
        if a >= b or a not in by or b not in by: continue
        seen.add((a, b)); R[c][0] += 1; R[c][1] += any(apart(x, y) and alike(x, y) for x in by[a] for y in by[b])
    print('C4: annotated relative pairs with both genes assembled\nrelation\tpairs\talike\tshare'); out['recall'] = {}
    for c in sorted(R): out['recall'][c] = R[c]; print(c, R[c][0], R[c][1], f'{R[c][1] / R[c][0]:.3f}', sep='\t')
    t = [sum(R[c][i] for c in RECENT) for i in (0, 1)]; out['recall']['recent classes'] = t; print('recent classes', t[0], t[1], f'{t[1] / max(1, t[0]):.3f}', sep='\t')
    json.dump(out, open(pre + '.json', 'w'), indent=1)

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert mask('ACGTACGT', 10, [0, 12], [(0, 11), (12, 14)]) == 'NCNNACGT' and mask('ACGT', 0, [], []) == 'ACGT'
        print('lookalike selftest ok')
    elif sys.argv[1] == 'prep': prep(*sys.argv[2:6])
    else: score(*sys.argv[2:5])
