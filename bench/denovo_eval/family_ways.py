#!/usr/bin/env python3
"""Ways of building gene families from one assembly, side by side (register 2228).

    family_ways.py gtf long|union|all IN.gtf OUT.gtf        one transcript per locus (longest / exon union), or every isoform as its own locus,
                                                            as input of the default `families` stage
    family_ways.py relabel COPIES.tsv OUT.tsv               stage run on `all`: families that share a gene (gene__isoform ids) become one
    family_ways.py seqs most|long|union|all IN.gtf GENOME.fa OUT   spliced sequences -> OUT.fa, OUT.seqs.tsv (name, gene, length), OUT.genes.tsv
    family_ways.py fam pairs|graph PAF|GFA OUT_OF_SEQS OUT  families from the pairwise alignments or from the seqwish graph, ONE rule:
                                                            two genes are linked when the bases they share are >= SHARE (0.5) of the
                                                            shorter one and >= MINBP (100). pairs: bases of the shorter sequence under
                                                            records of identity >= 0.7 (best isoform pair). graph: bases on nodes both
                                                            genes walk over the gene's bases in the graph. Families = MCL 2.0 inside each
                                                            connected component (OUT.mcl.copies.tsv) and the components (OUT.cc.copies.tsv)
    family_ways.py --selftest
Copies tables carry family_id, chrom, strand, exons (the gene's exon union), gene_id: what pairscore.py reads."""
import sys, os, re, csv, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
SHARE, MINBP, IDENT = float(os.environ.get('FW_SHARE', 0.5)), int(os.environ.get('FW_MINBP', 100)), 0.7
GID, TID, RD = (re.compile(k + r' "([^"]*)"') for k in ('gene_id', 'transcript_id', 'reads'))


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out


def read_gtf(p):
    """-> {gene: {tid: dict(chrom, strand, reads, exons [(start, end)] 1-based inclusive, lines)}}"""
    G = collections.defaultdict(dict)
    for l in open(p):
        f = l.split('\t')
        if len(f) < 9 or f[2] not in ('transcript', 'exon'): continue
        g, t = GID.search(f[8]).group(1), TID.search(f[8]).group(1)
        d = G[g].setdefault(t, dict(chrom=f[0], strand=f[6], reads=0.0, exons=[], lines=[])); d['lines'].append(l)
        if f[2] == 'exon': d['exons'].append((int(f[3]), int(f[4])))
        elif RD.search(f[8]): d['reads'] = float(RD.search(f[8]).group(1))
    return G


def pick(T, mode):
    """the transcript of a gene for `most` (reads) or `long` (spliced length); ties: the other measure, then the id"""
    ln = lambda d: sum(e - s + 1 for s, e in d['exons'])
    return max(T, key=lambda t: ((T[t]['reads'], ln(T[t])) if mode == 'most' else (ln(T[t]), T[t]['reads']), t))


def union(T): return merge([e for d in T.values() for e in d['exons']])


def gtf(mode, src, out):
    G = read_gtf(src)
    with open(out, 'w') as w:
        for g, T in G.items():
            if mode == 'long': w.writelines(T[pick(T, 'long')]['lines'])
            elif mode == 'all':
                for t, d in T.items(): w.writelines(l.replace(f'gene_id "{g}"', f'gene_id "{g}__{t}"') for l in d['lines'])
            else:
                d = next(iter(T.values())); ex = union(T); a = f'gene_id "{g}"; transcript_id "{g}.union"; reads "{sum(x["reads"] for x in T.values()):g}";'
                w.write('\t'.join([d['chrom'], 'rustle', 'transcript', str(ex[0][0]), str(ex[-1][1]), '.', d['strand'], '.', a]) + '\n')
                for s, e in ex: w.write('\t'.join([d['chrom'], 'rustle', 'exon', str(s), str(e), '.', d['strand'], '.', a]) + '\n')
    print(f'{mode}: {len(G)} genes, {sum(len(T) for T in G.values())} transcripts read')


class UF(dict):
    def find(self, x):
        self.setdefault(x, x)
        while self[x] != x: self[x] = self[self[x]]; x = self[x]
        return x
    def join(self, a, b): self[self.find(a)] = self.find(b)


def relabel(copies, out):
    R = list(csv.DictReader(open(copies), delimiter='\t')); u = UF()
    for r in R: u.join('F' + r['family_id'], 'G' + r['gene_id'].split('__')[0])
    with open(out, 'w') as w:
        w.write('family_id\tchrom\tstrand\texons\tgene_id\n')
        for r in R: w.write('\t'.join([u.find('F' + r['family_id']), r['chrom'], r['strand'], r['exons'], r['gene_id'].split('__')[0]]) + '\n')
    print(f'relabel: {len({r["family_id"] for r in R})} families of isoforms -> {len({u.find("F" + r["family_id"]) for r in R})} of genes')


COMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')


def seqs(mode, src, genome, out):
    import pysam
    G = read_gtf(src); fa = pysam.FastaFile(genome); n = 0
    with open(out + '.fa', 'w') as w, open(out + '.seqs.tsv', 'w') as ws, open(out + '.genes.tsv', 'w') as wg:
        for g, T in G.items():
            d0 = next(iter(T.values())); ux = union(T)
            wg.write(f"{g}\t{d0['chrom']}\t{d0['strand']}\t{','.join(f'{s - 1}-{e}' for s, e in ux)}\n")
            for name, ex in ([(g + '|u', ux)] if mode == 'union' else [(g + '|' + t, merge(T[t]['exons'])) for t in (T if mode == 'all' else [pick(T, mode)])]):
                s = ''.join(fa.fetch(d0['chrom'], a - 1, b) for a, b in ex)
                if d0['strand'] == '-': s = s.translate(COMP)[::-1]
                w.write(f'>{name}\n{s}\n'); ws.write(f'{name}\t{g}\t{len(s)}\n'); n += 1
    print(f'{mode}: {len(G)} genes, {n} sequences')


def pair_weights(paf, S):
    """S {name: (gene, length)} -> {(gene a, gene b): (share, shared bp)}, the best isoform pair of each gene pair"""
    iv = collections.defaultdict(lambda: ([], []))
    for l in open(paf):
        f = l.split('\t', 11); q, t = f[0], f[5]
        if S[q][0] == S[t][0] or int(f[9]) < IDENT * int(f[10]): continue
        a = iv[(q, t)]; a[0].append((int(f[2]), int(f[3]))); a[1].append((int(f[7]), int(f[8])))
    W = {}
    for (q, t), (x, y) in iv.items():
        short = x if S[q][1] <= S[t][1] else y; bp = sum(e - s for s, e in merge(short)); sh = bp / min(S[q][1], S[t][1])
        k = tuple(sorted((S[q][0], S[t][0])))
        if sh > W.get(k, (0, 0))[0]: W[k] = (sh, bp)
    return W


def graph_weights(gfa, S):
    """gene = the nodes any of its sequences walks; -> {(gene a, gene b): (shared node bases / the smaller gene's, shared bp)}"""
    import numpy as np, scipy.sparse as sp
    ln = {}; gi = {}; rows = []; cols = []
    for l in open(gfa):
        if l[0] == 'S': f = l.split('\t', 3); ln[f[1]] = len(f[2].rstrip('\n'))
        elif l[0] == 'P':
            f = l.split('\t', 3); g = gi.setdefault(S[f[1]][0], len(gi))
            for x in set(f[2].split(',')): rows.append(g); cols.append(x[:-1])
    ni = {n: i for i, n in enumerate(ln)}; L = np.array([ln[n] for n in ln], dtype=np.float64)
    M = sp.csr_matrix((np.ones(len(rows)), (rows, [ni[c] for c in cols])), shape=(len(gi), len(ni))); M.data[:] = 1   # an isoform pair walking one node twice counts once
    tot = M @ L; P = sp.triu((M.multiply(L)) @ M.T, k=1).tocoo(); names = list(gi)
    return {tuple(sorted((names[i], names[j]))): (v / min(tot[i], tot[j]), int(v)) for i, j, v in zip(P.row, P.col, P.data)}


def families(W):
    """edges passing the rule -> (MCL 2.0 families inside each component, the components), lists of gene lists of size >= 2"""
    from lib import mcl
    E = {k: v[0] for k, v in W.items() if v[0] >= SHARE and v[1] >= MINBP}; u = UF(); comp = collections.defaultdict(list); ce = collections.defaultdict(dict)
    for a, b in E: u.join(a, b)
    for g in list(u): comp[u.find(g)].append(g)
    for (a, b), w in E.items(): ce[u.find(a)][(a, b)] = w
    M = []
    for r, gs in comp.items(): M += [gs] if len(gs) == 2 else [c for c in mcl(ce[r], inflation=2.0) if len(c) >= 2]
    return M, list(comp.values()), len(E)


def fam(method, src, pre, out):
    S = {f[0]: (f[1], int(f[2])) for f in csv.reader(open(pre + '.seqs.tsv'), delimiter='\t')}
    row = {f[0]: f[1:] for f in csv.reader(open(pre + '.genes.tsv'), delimiter='\t')}
    W = pair_weights(src, S) if method == 'pairs' else graph_weights(src, S); M, C, ne = families(W)
    for tag, F in (('mcl', M), ('cc', C)):
        with open(f'{out}.{tag}.copies.tsv', 'w') as w:
            w.write('family_id\tchrom\tstrand\texons\tgene_id\n')
            for i, gs in enumerate(F):
                for g in gs: w.write(f'F{i}\t' + '\t'.join(row[g]) + f'\t{g}\n')
        print(f'{method} {tag}: gene pairs with any shared base {len(W)}, linked {ne}, families {len(F)}, genes {sum(map(len, F))}, largest {max(map(len, F), default=0)}')


def selftest():
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        e = lambda g, t, r, ex: ''.join(f'c\tx\t{k}\t{s}\t{b}\t.\t+\t.\tgene_id "{g}"; transcript_id "{t}"; reads "{r}";\n' for k, s, b in [('transcript', ex[0][0], ex[-1][1])] + [('exon', s, b) for s, b in ex])
        open(d + '/i.gtf', 'w').write(e('G', 'a', 9, [(1, 10), (21, 30)]) + e('G', 'b', 2, [(1, 10), (21, 30), (41, 80)]) + e('H', 'c', 1, [(5, 9)]))
        G = read_gtf(d + '/i.gtf'); assert pick(G['G'], 'most') == 'a' and pick(G['G'], 'long') == 'b' and union(G['G']) == [[1, 10], [21, 30], [41, 80]]
        for m, n in (('long', 6), ('union', 6), ('all', 9)):
            gtf(m, d + '/i.gtf', d + '/o.gtf'); assert sum(1 for _ in open(d + '/o.gtf')) == n, m
        assert len(read_gtf(d + '/o.gtf')) == 3
        S = {'A|1': ('A', 100), 'A|2': ('A', 400), 'B|1': ('B', 200), 'C|1': ('C', 1000)}
        open(d + '/p', 'w').write('A|1\t100\t0\t60\t+\tB|1\t200\t0\t60\t60\t60\t0\nA|1\t100\t40\t100\t+\tB|1\t200\t90\t150\t60\t60\t0\nA|2\t400\t0\t50\t+\tB|1\t200\t0\t50\t50\t50\t0\n'
                                  'B|1\t200\t0\t150\t+\tC|1\t1000\t0\t150\t90\t150\t0\nA|1\t100\t0\t100\t+\tA|2\t400\t0\t100\t100\t100\t0\n')
        W = pair_weights(d + '/p', S); assert W == {('A', 'B'): (1.0, 100)}, W        # best isoform pair; B-C under 0.7 identity; same gene skipped
        open(d + '/g', 'w').write('S\t1\t' + 'A' * 80 + '\nS\t2\t' + 'C' * 20 + '\nS\t3\t' + 'G' * 300 + '\nP\tA|1\t1+,2+\t*\nP\tA|2\t1+,1+\t*\nP\tB|1\t1+,3+\t*\nP\tC|1\t3+\t*\n')
        W = graph_weights(d + '/g', S); assert W[('A', 'B')] == (0.8, 80) and W[('B', 'C')] == (1.0, 300) and ('A', 'C') not in W, W
        open(d + '/c', 'w').write('family_id\tchrom\tstrand\texons\tgene_id\n1\tc\t+\t1-2\tG__a\n2\tc\t+\t1-2\tG__b\n2\tc\t+\t1-2\tH__c\n3\tc\t+\t1-2\tK__d\n')
        relabel(d + '/c', d + '/r'); R = [l.split('\t')[0] for l in open(d + '/r')][1:]; assert R[0] == R[1] == R[2] != R[3]
    print('family_ways selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    else: dict(gtf=gtf, relabel=relabel, seqs=seqs, fam=fam)[a[0]](*a[1:])
