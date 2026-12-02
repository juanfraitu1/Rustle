#!/usr/bin/env python3
"""What the assembled chains of each class look like (register 1976, item: the far-intron chains of the nanopore cDNA set).

    chain_traits.py ANNOT.gff GENOME.fa REFERENCE.gtf name=X.gtf [...]

Classes as in junction_exact.py. Per assembly and class: chains; median reads; share with <= 2 reads; share with one
intron; the unannotated introns' motif on the transcript's strand (GT-AG, GC-AG or AT-AC = canonical; canonical on the
other strand only = the transcript is on the wrong strand; else none); where the transcript lies (inside an annotated
transcript's span on its strand / on the other strand only / outside all); share whose chain REFERENCE.gtf also has; the chains' shortest unannotated intron;
for class part, at which end the annotated chain was cut; share lying whole inside a longer chain of the same assembly."""
import sys, os, re, collections, statistics
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import junction_exact as J
RC = str.maketrans('ACGT', 'TGCA'); CANON = {('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')}; BIN = 100000

def chains(gtf):                                                # (contig, chain) -> (strand, reads, start, end); the best-supported transcript per chain
    T = {}; E = collections.defaultdict(list)
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9: continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'transcript': m = re.search(r'reads "(\d+)"', f[8]); T[t] = (f[0], f[6], int(m.group(1)) if m else 0)
        elif f[2] == 'exon': E[t].append((int(f[3]) - 1, int(f[4])))
    C = {}
    for t, e in E.items():
        e.sort(); c, strand, n = T[t]
        if len(e) > 1:
            k = (c, tuple((a, b) for (_, a), (b, _) in zip(e, e[1:])))
            if k not in C or C[k][1] < n: C[k] = (strand, n, e[0][0], e[-1][1])
    return C

def motif(fa, c, a, b, strand):
    d, acc = fa.fetch(c, a, a + 2).upper(), fa.fetch(c, b - 2, b).upper()
    plus = (d, acc) in CANON; minus = (acc.translate(RC)[::-1], d.translate(RC)[::-1]) in CANON
    mine, other = (plus, minus) if strand == '+' else (minus, plus)
    return 'canonical' if mine else 'other_strand' if other else 'none'

if __name__ == '__main__':
    import pysam
    exact, sites, whole, at, spans = J.load(sys.argv[1]); fa = pysam.FastaFile(sys.argv[2]); ref = set(chains(sys.argv[3]))
    S = collections.defaultdict(list)
    for c, a, b, st in spans:
        for k in range(a // BIN, b // BIN + 1): S[(c, k)].append((a, b, st))
    def where(c, a, b, strand):
        hit = {st for k in range(a // BIN, b // BIN + 1) for x, y, st in S.get((c, k), ()) if x < b and a < y}
        return 'same_strand' if strand in hit else 'other_strand_only' if hit else 'outside'
    cols = ['chains', 'median_reads', 'reads<=2', 'one_intron', 'new_introns_canonical', 'canonical_other_strand', 'no_motif', 'in_gene_same_strand', 'in_gene_other_strand_only', 'outside_genes', 'in_reference_assembly', 'new_intron_median_bp', 'shortest_new_intron<150bp', 'cut_at_5prime_only', 'cut_at_3prime_only', 'cut_at_both', 'inside_a_longer_assembled_chain']
    print('assembly\tclass\t' + '\t'.join(cols))
    for arg in sys.argv[4:]:
        name, gtf = arg.split('=', 1); G = collections.defaultdict(list)
        A = collections.defaultdict(list); all_ch = chains(gtf)
        for c, ch in all_ch:
            for i, x in enumerate(ch): A[(c,) + x].append((ch, i))
        for (c, ch), v in all_ch.items(): G[J.chain_class(c, ch, exact, sites, whole, at)].append((c, ch) + v)
        for k in ('annotated', 'part', 'known_introns', 'near', 'far'):
            g = G[k]; n = max(1, len(g)); m = collections.Counter(); w = collections.Counter(); L = []; cut = collections.Counter()
            for c, ch, strand, reads, a, b in g:
                new = [motif(fa, c, x, y, strand) for x, y in ch if (c, x, y) not in exact]
                if new: m['none' if 'none' in new else 'other_strand' if 'other_strand' in new else 'canonical'] += 1
                w[where(c, a, b, strand)] += 1; L.append(min([y - x for x, y in ch if (c, x, y) not in exact] or [0]))
                cut['in'] += any(len(o) > len(ch) and o[i:i + len(ch)] == ch for o, i in A[(c,) + ch[0]])
                if k == 'part':                                     # against the annotated chain that needs the fewest cuts
                    lo, hi = min(((i > 0, i + len(ch) < len(o)) for o, i in at[(c,) + ch[0]] if o[i:i + len(ch)] == ch), key=sum)
                    five, three = (lo, hi) if strand == '+' else (hi, lo); cut['both' if five and three else '5' if five else '3'] += 1
            f = lambda x: f'{x / n:.3f}'
            print(name, k, len(g), statistics.median([x[3] for x in g]) if g else 0, f(sum(x[3] <= 2 for x in g)), f(sum(len(x[1]) == 1 for x in g)),
                  f(m['canonical']), f(m['other_strand']), f(m['none']), f(w['same_strand']), f(w['other_strand_only']), f(w['outside']),
                  f(sum((x[0], x[1]) in ref for x in g)), statistics.median(L) if L else 0, f(sum(0 < x < 150 for x in L)), f(cut['5']), f(cut['3']), f(cut['both']), f(cut['in']), sep='\t')
