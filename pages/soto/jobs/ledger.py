#!/usr/bin/env python3
"""Row 2605: one line per member of every family set used for Rustle (Compara 419 families + hand-picked + the 362 Soto genes), with read support
and, per arm, whether the member is found.  ledger.py BAM OUT LABEL=GTF ...
found (as on the page): single-exon gene = single-exon transcript, same strand, reciprocal overlap >= 0.5; spliced gene = spliced transcript that
map_copy assigns to it (F); c = not F, but a same-strand transcript covers >= half of the gene's exon bases and has >= half of its own bases there
(spliced ones: or map_copy assigns it), e.g. a spliced transcript over a gene annotated without its 5' UTR exons; Soto gene = any exon of a transcript inside its span on its strand (o = other strand only).
reads: sense primary records (read strand x ts; Iso-Seq reads are oriented; anti = the others) with >= half of their aligned bases in the gene's exons; full: those that also cover >= half of the gene's exon bases;
spl: those with an intron; uniq: MAPQ > 0."""
import sys, os, re, collections, bisect
from multiprocessing import Pool
sys.path.insert(0, os.environ['RUSTLE'] + '/bench/denovo_eval')
import famtruth as F, pysam
M = os.path.dirname(os.path.abspath(__file__)) + '/../tables/truth/'
bam, out, arms = sys.argv[1], sys.argv[2], [a.split('=', 1) for a in sys.argv[3:]]
def refseq(p):   # RefSeq GTF / GFF -> the shape of load_cat, gene id = symbol (+ contig when it is on several)
    ex = collections.defaultdict(list); bt = {}
    for l in open(p):
        c = l.rstrip('\n').split('\t')
        if len(c) < 9 or c[2] not in ('exon', 'gene'): continue
        m = re.search(r'(?:^|;)\s*gene(?:_name)?[ =]"?([^";]+)', c[8])
        if not m: continue
        if c[2] == 'gene': b = re.search(r'gene_biotype[ =]"?([^";]+)', c[8]); bt[m[1]] = b[1] if b else '.'
        else: ex[m[1], c[0], c[6]].append((int(c[3]) - 1, int(c[4])))
    g = {f'{n}|{c}|{st}': dict(name=n, biotype=bt.get(n, '.'), chrom=c, strand=st, exons=F._union(v), ens=set()) for (n, c, st), v in ex.items()}
    F.GENES.clear(); F.GENES.update(g); return g
RS = os.environ.get('LEDGER_REFSEQ'); H = F.load_cat(); G = refseq(RS) if RS else H; idx = F.exon_index(G); fam = {}
for f, s in (('t_compara.tsv', 'compara'), ('t_hand.tsv', 'hand')):
    for l in list(open(M + f))[1:]:
        t, _, g = l.rstrip('\n').split('\t')[:3]; fam.setdefault(g, [set(), t])[0].add(s)
import json
for d in json.load(open(M + 'data80.json')):
    for x in d['g']: fam.setdefault(x[0], [set(), d['id']])[0].add('soto')
if RS:   # members by symbol
    sym = {H[g]['name']: v for g, v in fam.items() if 'soto' not in v[0] or len(v[0]) > 1}; fam = {g: sym[d['name']] for g, d in G.items() if d['name'] in sym}
U = {g: F._union(G[g]['exons']) for g in fam if g in G}
miss = [g for g in fam if g not in G]; print('not in annotation:', len(miss), file=sys.stderr)
by = collections.defaultdict(list)
for g, u in U.items(): by[G[g]['chrom']].append((u[0][0], u[-1][1], g))
def cov(a, b): return sum(max(0, min(e, y) - max(s, x)) for s, e in a for x, y in b)
def scan(a):
    tx = collections.defaultdict(list); meta = {}; r = {}
    for line in open(a[1]):
        f = line.split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        m = re.search(r'transcript_id "([^"]+)"', f[8])
        if m: tx[m[1]].append((int(f[3]) - 1, int(f[4]))); meta[m[1]] = (f[0], f[6])
    near = collections.defaultdict(list)
    for c, v in by.items():
        for s, e, g in v:
            for b in range(s >> 14, (e >> 14) + 1): near[c, b].append(g)
    any_, oth, mono, spl, half = set(), set(), set(), set(), set()
    for t, ex in tx.items():
        ex.sort(); c, st = meta[t]
        gs = {g for b in {k for s, e in ex for k in range(s >> 14, (e >> 14) + 1)} for g in near.get((c, b), ())}
        if not gs: continue
        for g in gs:
            s0, e0 = U[g][0][0], U[g][-1][1]
            if any(s < e0 and e > s0 for s, e in ex): (any_ if st == G[g]['strand'] else oth).add(g)
            if len(ex) == 1 and len(U[g]) == 1 and st == G[g]['strand']:
                o = cov(ex, U[g]); 
                if o >= .5 * (e0 - s0) and o >= .5 * (ex[0][1] - ex[0][0]): mono.add(g)
        mc = F.map_copy(idx, c, st if st in '+-' else '+', ex)
        if len(ex) > 1 and mc in U: spl.add(mc)
        L = sum(e - s for s, e in ex)
        for g in gs:
            if st != G[g]['strand']: continue
            o = cov(ex, U[g])
            if o >= .5 * sum(e - s for s, e in U[g]) and (o >= .5 * L or (mc == g and len(ex) > 1)): half.add(g)
    for g in U:
        r[g] = ''.join(('F' if (g in mono if len(U[g]) == 1 else g in spl) else 'c' if g in half else 'a' if g in any_ else 'o' if g in oth else '-'))
    return a[0], r
def reads(gs):
    b = pysam.AlignmentFile(bam); r = {}
    for g in gs:
        n = collections.Counter(); u = U[g]; L = sum(e - s for s, e in u)
        for x in b.fetch(G[g]['chrom'], u[0][0], u[-1][1]):
            if x.is_secondary or x.is_supplementary or x.is_unmapped: continue
            if (x.is_reverse ^ (x.has_tag('ts') and x.get_tag('ts') == '-')) != (G[g]['strand'] == '-'): n['anti'] += 1; continue
            bl = x.get_blocks(); o = cov(bl, u)
            if o < .5 * sum(e - s for s, e in bl): continue
            n['reads'] += 1; n['uniq'] += x.mapping_quality > 0; full = o >= .5 * L; n['full'] += full
            sp = any(op == 3 for op, _ in x.cigartuples); n['spl'] += sp; n['fullspl'] += sp and full; n['fulluns'] += full and not sp
        r[g] = n
    return r
if __name__ == '__main__':
    gs = sorted(U); P = Pool(int(os.environ.get("NP", 24))); A = P.map_async(scan, arms, 1); R = {}
    for r in P.imap_unordered(reads, [gs[i::200] for i in range(200)]): R.update(r)
    A = dict(A.get()); K = ('anti', 'reads', 'uniq', 'full', 'spl', 'fullspl', 'fulluns')
    with open(out, 'w') as f:
        print('gene', 'name', 'biotype', 'sets', 'family', 'locus', 'exons', *K, *[a for a, _ in arms], sep='\t', file=f)
        for g in gs: d = G[g]; print(g, d['name'], d['biotype'], ','.join(sorted(fam[g][0])), fam[g][1], f"{d['chrom']}:{U[g][0][0]+1}-{U[g][-1][1]}{d['strand']}", len(U[g]), *[R[g][k] for k in K], *[A[a][g] for a, _ in arms], sep='\t', file=f)
