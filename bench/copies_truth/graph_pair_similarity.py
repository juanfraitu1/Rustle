#!/usr/bin/env python3
"""Graph-to-graph similarity of two loci (exons, junctions, isoform chains) against plain sequence identity: which separates
same-family pairs from older relatives? (register 2036)

    graph_pair_similarity.py EXON_FAMILIES_PREFIX FAMILIES.gtf OUT_PREFIX      (env as pairscore.py; reads PREFIX.{loci.tsv,paf,edges.tsv} of row 2035)

Each locus = a splice graph over its merged exons (nodes), the junctions its isoforms use (edges) and its isoforms (paths).
Two loci are aligned exon to exon through the base-level alignment of their joined exons: exons CORRESPOND when the bases
aligned between them are >= half of the shorter one. Per linked pair (row 2035's spliced edges):
  E = corresponding exons / exons of the locus with fewer;  J = junctions of the locus with fewer junctions whose two exons
  correspond to the two exons of a junction of the other / its junctions;  P = 1 when a whole isoform chain of one maps onto
  an isoform chain of the other;  ID = aligned matches / aligned length.
Truth per gene pair (protein-coding both): SAME = Compara paralogues at the default level; OLDER = related at any level or one
HGNC group, not SAME; else UNRELATED. AUC of each score for SAME against OLDER."""
import sys, os, re, csv, bisect, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'denovo_eval'))

def pieces(cg, qs, ts, qcuts, tcuts):
    """Aligned bases per (query exon, target exon) for one alignment; qcuts / tcuts = sorted exon ends in walking direction."""
    out = collections.Counter(); q = qs; t = ts
    for n, o in re.findall(r'(\d+)([MIDN=X])', cg):
        n = int(n)
        if o in 'M=X':
            while n > 0:
                i = bisect.bisect_right(qcuts, q); j = bisect.bisect_right(tcuts, t)
                if i >= len(qcuts) or j >= len(tcuts): break
                k = min(n, qcuts[i] - q, tcuts[j] - t); out[(i, j)] += k; q += k; t += k; n -= k
        elif o == 'I': q += n
        elif o in 'DN': t += n
    return out

def auc(pos, neg):
    v = sorted([(s, 1) for s in pos] + [(s, 0) for s in neg]); r = 0.0; i = 0
    while i < len(v):
        j = i
        while j < len(v) and v[j][0] == v[i][0]: j += 1
        r += sum(x[1] for x in v[i:j]) * ((i + j + 1) / 2); i = j
    return (r - len(pos) * (len(pos) + 1) / 2) / max(1, len(pos) * len(neg))

def spans(pre, fasta, out, repeats, which='edges'):
    """Register 2037: the whole span (introns included, repeats as N) of every locus in a spliced edge of row 2035 -> OUT.spans.fa;
    which='spliced' (register 2069): every locus with >= 2 exons -> OUT.spliced.fa; which=FILE (register 2070): the loci listed
    one per line in FILE -> OUT.listed.fa"""
    import pysam
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from lookalike import mask; from exon_families import union
    rp = collections.defaultdict(list)
    for l in open(repeats): f = l.split('\t'); rp[f[0]].append((int(f[1]), int(f[2])))
    rp = {c: union(v) for c, v in rp.items()}; rs = {c: [a for a, _ in v] for c, v in rp.items()}
    need = set()
    for l in list(open(pre + '.edges.tsv'))[1:]:
        f = l.split('\t')
        if f[6].strip() == 'spliced': need.update(f[:2])
    fa = pysam.FastaFile(fasta)
    listed = set(open(which).read().split()) if which not in ('edges', 'spliced') else None
    with open(out + {'edges': '.spans.fa', 'spliced': '.spliced.fa'}.get(which, '.listed.fa'), 'w') as w:
        for l in open(pre + '.loci.tsv'):
            g, c, st, rd, e = l.rstrip('\n').split('\t')
            if (g in listed) if listed is not None else (g in need) if which == 'edges' else (',' in e): a = int(e.split(',')[0].split('-')[0]); b = int(e.rsplit('-', 1)[1]); w.write(f'>{g}\n{mask(fa.fetch(c, a, b).upper(), a, rs.get(c, []), rp.get(c, []))}\n')

def main(pre, gtf, out, span_paf=None):
    import famtruth as F
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from exon_families import union
    L = {}
    for l in open(pre + '.loci.tsv'):
        g, c, st, rd, e = l.rstrip('\n').split('\t'); e = [tuple(map(int, x.split('-'))) for x in e.split(',')]; ends = []; x = 0
        for a, b in e: x += b - a; ends.append(x)
        L[g] = (c, st, e, ends, [a for a, _ in e])
    tx = collections.defaultdict(list); gof = {}; treads = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon': t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); tx[t].append(int(f[3]) - 1); gof[t] = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        elif len(f) > 8 and f[2] == 'transcript': treads[re.search(r'transcript_id "([^"]+)"', f[8]).group(1)] = max(1, int((re.search(r'reads "(\d+)"', f[8]) or [0, 0])[1]))
    junc = collections.defaultdict(set); chains = collections.defaultdict(set); creads = collections.defaultdict(collections.Counter)
    for t, starts in tx.items():
        g = gof[t]; st = L[g][4]; ch = sorted({bisect.bisect_right(st, s) - 1 for s in starts}); chains[g].add(tuple(ch)); creads[g][tuple(ch)] += treads.get(t, 1)
        for a, b in zip(ch, ch[1:]): junc[g].add((a, b))
    want = set()
    for l in list(open(pre + '.edges.tsv'))[1:]:
        f = l.split('\t')
        if f[6].strip() == 'spliced': want.add((f[0], f[1]))
    M = collections.defaultdict(collections.Counter); idn = collections.defaultdict(lambda: [0, 0])
    for l in open(pre + '.paf'):
        f = l.rstrip('\n').split('\t'); a, b = f[0], f[5]; key = (a, b) if (a, b) in want else (b, a) if (b, a) in want else None
        if key is None: continue
        cg = re.search(r'cg:Z:(\S+)', l).group(1); qe = L[a][3]; te = L[b][3]; n = len(qe)
        if f[4] == '+': P = pieces(cg, int(f[2]), int(f[7]), qe, te); P = {(i, j): v for (i, j), v in P.items()}
        else:   # the query runs backwards: walk it in reversed coordinates, then turn the exon index back
            Lq = qe[-1]; rcuts = [Lq - x for x in ([0] + qe[:-1])[::-1]]; P = pieces(cg, Lq - int(f[3]), int(f[7]), rcuts, te); P = {(n - 1 - i, j): v for (i, j), v in P.items()}
        for (i, j), v in P.items(): M[key][(i, j) if key == (a, b) else (j, i)] += v
        idn[key][0] += int(f[9]); idn[key][1] += int(f[10])
    SP = collections.defaultdict(lambda: ([], [])); SL = {}
    if span_paf:
        for l in open(span_paf):
            f = l.split('\t', 10); SL[f[0]] = int(f[1]); SL[f[5]] = int(f[6]); a, b = f[0], f[5]
            if (a, b) in want: SP[(a, b)][0].append((int(f[2]), int(f[3]))); SP[(a, b)][1].append((int(f[7]), int(f[8])))
            elif (b, a) in want: SP[(b, a)][1].append((int(f[2]), int(f[3]))); SP[(b, a)][0].append((int(f[7]), int(f[8])))
    G = F.load_genes('human'); idx = F.exon_index(G); gene = {}
    need = {x for k in want for x in k}
    for g in need: c, st, e, _, _ = L[g]; gene[g] = F.map_copy(idx, c, st if st in '+-' else '+', e)
    truth, universe = F.truth_pairs(G, F.PARALOGS, F.levels('simiiformes')); truth = {tuple(sorted(p)) for p in truth}
    anyp = set()
    for r in csv.reader(F._open(F.PARALOGS), delimiter='\t'):
        if len(r) < 2 or r[0].startswith('Gene'): continue
        x, y = r[0].split('.')[0], r[1].split('.')[0]
        if x and y: anyp.add((min(x, y), max(x, y)))
    groups = collections.defaultdict(set); hg = os.environ.get('DENOVO_HGNC')
    if hg:
        for r in csv.DictReader(open(hg), delimiter='\t'):
            for k in r['gene_group_id'].split('|'):
                if k and r['ensembl_gene_id']: groups[r['ensembl_gene_id']].add(k)
    def related(x, y):
        ex, ey = {e.split('.')[0] for e in G[x]['ens']}, {e.split('.')[0] for e in G[y]['ens']}
        return any((min(p, q), max(p, q)) in anyp for p in ex for q in ey) or any(groups[p] & groups[q] for p in ex for q in ey)
    best = {}
    with open(out + '.pairs.tsv', 'w') as w:
        w.write('a\tb\tE\tJ\tP\tID\tCexon\tCjunction\tCreads\tClocus\tgene_a\tgene_b\tclass\n')
        for (a, b) in want:
            ea, eb = L[a][2], L[b][2]; la = [y - x for x, y in ea]; lb = [y - x for x, y in eb]
            cor = {(i, j) for (i, j), v in M[(a, b)].items() if v * 2 >= min(la[i], lb[j])}
            ca = {i for i, _ in cor}; cb = {j for _, j in cor}; E = (len(ca) / len(ea)) if len(ea) <= len(eb) else (len(cb) / len(eb))
            a2b = collections.defaultdict(set); b2a = collections.defaultdict(set)
            for i, j in cor: a2b[i].add(j); b2a[j].add(i)
            def jshare(js, m, other):
                if not js: return None
                return sum(1 for x, y in js if any((p, q) in other or (q, p) in other for p in m[x] for q in m[y])) / len(js)
            J = jshare(junc[a], a2b, junc[b]) if len(junc[a]) <= len(junc[b]) and junc[a] else jshare(junc[b], b2a, junc[a])
            def pmatch(cs, m, other):
                oth = {frozenset(c) for c in other}
                for c in cs:
                    if len(c) >= 2 and all(m[x] for x in c) and any(frozenset(k) <= set().union(*(m[x] for x in c)) and len(k) == len(c) for k in oth): return 1
                return 0
            P = max(pmatch(chains[a], a2b, chains[b]), pmatch(chains[b], b2a, chains[a])); I = idn[(a, b)][0] / max(1, idn[(a, b)][1])
            # the coverage analogues (register 2037): how much of EACH graph the alignment covers, the smaller of the two sides
            ba = collections.Counter(); bb = collections.Counter()
            for (i, j), v in M[(a, b)].items(): ba[i] += v; bb[j] += v
            Cex = min(sum(min(v, la[i]) for i, v in ba.items()) / sum(la), sum(min(v, lb[j]) for j, v in bb.items()) / sum(lb))
            ja, jb = jshare(junc[a], a2b, junc[b]), jshare(junc[b], b2a, junc[a]); Cj = min(ja or 0.0, jb or 0.0)
            def rshare(cr, m, other):   # reads on isoforms all of whose junctions the other locus has
                tot = sum(cr.values()); ok = sum(n for c, n in cr.items() if len(c) >= 2 and all(any((p, q) in other or (q, p) in other for p in m[x] for q in m[y]) for x, y in zip(c, c[1:])))
                return ok / max(1, tot)
            Cr = min(rshare(creads[a], a2b, junc[b]), rshare(creads[b], b2a, junc[a]))
            Cl = min(sum(y - x for x, y in union(SP[(a, b)][0])) / max(1, SL.get(a, 1)), sum(y - x for x, y in union(SP[(a, b)][1])) / max(1, SL.get(b, 1))) if span_paf else 0.0
            x, y = gene.get(a), gene.get(b); cl = 'unjudged'
            if x and y and x != y and G[x]['biotype'] == 'protein_coding' and G[y]['biotype'] == 'protein_coding':
                k = tuple(sorted((x, y))); cl = 'same' if k in truth else 'older' if related(x, y) else 'unrelated'
                v = (E, J if J is not None else 0.0, P, I, Cex, Cj, Cr, Cl)
                if k not in best or v[3] > best[k][0][3]: best[k] = (v, cl)
            w.write(f'{a}\t{b}\t{E:.3f}\t{"." if J is None else f"{J:.3f}"}\t{P}\t{I:.4f}\t{Cex:.3f}\t{Cj:.3f}\t{Cr:.3f}\t{Cl:.3f}\t{x}\t{y}\t{cl}\n')
    C = collections.Counter(c for _, c in best.values()); print(f'gene pairs judged: {dict(C)}')
    S = [v for v, c in best.values() if c == 'same']; O = [v for v, c in best.values() if c == 'older']; U = [v for v, c in best.values() if c == 'unrelated']
    print('score\tAUC same v older\tAUC same v unrelated\tmedian same\tmedian older\tmedian unrelated')
    med = lambda v, k: sorted(x[k] for x in v)[len(v) // 2] if v else float('nan')
    for k, nm in enumerate(('E exons', 'J junctions', 'P isoform chain', 'ID identity', 'C exon coverage, both graphs', 'C junction coverage, both graphs', 'C read-weighted isoform coverage', 'C whole-locus coverage (introns)')):
        print(nm, f'{auc([x[k] for x in S], [x[k] for x in O]):.3f}', f'{auc([x[k] for x in S], [x[k] for x in U]):.3f}', f'{med(S, k):.3f}', f'{med(O, k):.3f}', f'{med(U, k):.3f}', sep='\t')
    g3 = lambda v: (v[0] + v[1] + v[2]) / 3
    print('E+J+P mean', f'{auc([g3(x) for x in S], [g3(x) for x in O]):.3f}', f'{auc([g3(x) for x in S], [g3(x) for x in U]):.3f}', sep='\t')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert pieces('10=5I10=', 0, 0, [8, 30], [12, 40]) == {(0, 0): 8, (1, 0): 4, (1, 1): 8} and auc([1, 1], [0, 0]) == 1
        print('graph_pair_similarity selftest ok')
    elif sys.argv[1] == 'spans': spans(*sys.argv[2:7])
    else: main(*sys.argv[1:5])
