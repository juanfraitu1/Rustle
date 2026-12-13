#!/usr/bin/env python3
"""Unspliced loci joined to spliced families through junction-spanning alignments (register 2008).

    retro_edges.py prep  FAMILIES.gtf GENOME.fa OUT_PREFIX          -> OUT_PREFIX.{u.fa,s.fa,loci.tsv}
    minimap2 -x asm20 -c -N 50 OUT_PREFIX.s.fa OUT_PREFIX.u.fa > OUT_PREFIX.paf
    retro_edges.py score OUT_PREFIX FAM.copies.tsv RELATED.gtf RELATIONS.tsv [REPEATS.bed]   (the BED adds rule C, register 2009:
        >= 0.70 of U aligned at identity >= 0.80, under half of it repeat; arm J2+C = the junction edge, else C's)

U = loci (gene_id) whose transcripts are all single-exon (the longest one); S = the most-reads spliced transcript of every
other locus, exons joined in genome order. An alignment SPANS a junction of S when it covers PAD bases on both sides with
no insertion / deletion >= GAP bases there. Edge = >= J junctions spanned at identity >= 0.80; U overlapping S's span is
skipped. Each U keeps one edge (most junctions, then identity): a leaf of that S locus's family, so no family merges."""
import sys, re, os, bisect, collections
PAD = 15; GAP = 10; IDENT = 0.80

def spanned(ts, te, cg, junc):
    """Junctions of the target covered by PAD on both sides with no indel >= GAP within PAD of them."""
    p = ts; bad = []
    for n, o in re.findall(r'(\d+)([MIDN=X])', cg):
        n = int(n)
        if o in 'ID' and n >= GAP: bad.append((p, p + (n if o == 'D' else 0)))
        if o in 'MD=XN': p += n
    return sum(1 for j in junc if ts <= j - PAD and te >= j + PAD and not any(a - PAD <= j <= b + PAD for a, b in bad))

def read_loci(gtf):
    tx = collections.defaultdict(list); meta = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9: continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'transcript': meta[t] = (re.search(r'gene_id "([^"]+)"', f[8]).group(1), f[0], f[6], int((re.search(r'reads "(\d+)"', f[8]) or [0, 0])[1]))
        elif f[2] == 'exon': tx[t].append((int(f[3]) - 1, int(f[4])))
    loci = collections.defaultdict(list)
    for t, e in tx.items(): e.sort(); loci[meta[t][0]].append((t, e))
    out = {}  # gene_id -> (kind, chrom, strand, exons, span)
    for g, ts in loci.items():
        c, s = meta[ts[0][0]][1:3]; span = (min(e[0][0] for _, e in ts), max(e[-1][1] for _, e in ts))
        if all(len(e) == 1 for _, e in ts): out[g] = ('U', c, s, max((e for _, e in ts), key=lambda e: e[0][1] - e[0][0]), span)
        else: out[g] = ('S', c, s, max((x for x in ts if len(x[1]) > 1), key=lambda x: meta[x[0]][3])[1], span)
    return out

def prep(gtf, fasta, out):
    import pysam
    fa = pysam.FastaFile(fasta); L = read_loci(gtf)
    with open(out + '.u.fa', 'w') as u, open(out + '.s.fa', 'w') as s, open(out + '.loci.tsv', 'w') as w:
        for g, (k, c, st, e, span) in L.items():
            (u if k == 'U' else s).write(f'>{g}\n' + ''.join(fa.fetch(c, a, b) for a, b in e) + '\n'); x = 0; j = []
            for a, b in e[:-1]: x += b - a; j.append(x)
            w.write(f'{g}\t{k}\t{c}\t{st}\t{span[0]}\t{span[1]}\t{",".join(map(str, j))}\t{",".join(f"{a}-{b}" for a, b in e)}\n')

def gene_of(loci, gtf):
    """Locus -> annotated gene with most exon overlap (sorted exon starts per contig, the interval lookup)."""
    ex = collections.defaultdict(list); grp = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9: continue
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'gene': m = re.search(r'related_group "([^"]+)"', f[8]); grp[g] = m.group(1) if m and m.group(1) != '.' else None
        elif f[2] == 'exon': ex[f[0]].append((int(f[3]) - 1, int(f[4]), g))
    longest = {}
    for c in ex: ex[c].sort(); longest[c] = max(b - a for a, b, _ in ex[c])
    out = {}
    for g, (k, c, st, a0, b0, j, exs) in loci.items():
        ov = collections.Counter(); E = ex.get(c, [])
        for a, b in exs:
            i = bisect.bisect_left(E, (a - longest.get(c, 0),))
            while i < len(E) and E[i][0] < b:
                o = min(b, E[i][1]) - max(a, E[i][0])
                if o > 0: ov[E[i][2]] += o
                i += 1
        if ov: out[g] = ov.most_common(1)[0][0]
    return out, grp

def score(pre, copies, rgtf, rels, repeats=None):
    loci = {}
    for l in open(pre + '.loci.tsv'):
        g, k, c, st, a, b, j, e = l.rstrip('\n').split('\t'); loci[g] = (k, c, st, int(a), int(b), [int(x) for x in j.split(',')] if j else [], [tuple(map(int, x.split('-'))) for x in e.split(',')])
    gene, grp = gene_of(loci, rgtf); rel = set(); orphan = set()  # orphan = pseudogenes with no parent in the truth
    for l in open(rgtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'gene' and 'pseudogene' in (re.search(r'gene_biotype "([^"]+)"', f[8]) or ['', ''])[1] and 'pseudogene_parent "' not in f[8]: orphan.add(re.search(r'gene_id "([^"]+)"', f[8]).group(1))
    for l in list(open(rels))[1:]:
        a, _, b, _, r, _ = l.rstrip('\n').split('\t')
        if r in ('pseudogene_of', 'same_source', 'paralog_recent'): rel.add((a, b)); rel.add((b, a))
    related = lambda a, b: a != b and ((a, b) in rel or (grp.get(a) is not None and grp.get(a) == grp.get(b)))
    rep = collections.defaultdict(list)  # contig -> sorted (start, end), row 2009
    if repeats:
        for l in open(repeats): f = l.split('\t'); rep[f[0]].append((int(f[1]), int(f[2])))
        for c in rep: rep[c].sort()
    def rep_share(c, a, b):
        E = rep.get(c, []); i = max(0, bisect.bisect_left(E, (a,)) - 1); n = 0
        while i < len(E) and E[i][0] < b: n += max(0, min(b, E[i][1]) - max(a, E[i][0])); i += 1
        return n / max(1, b - a)
    fam = {}; size = collections.Counter()
    for l in list(open(copies))[1:]:
        f = l.split('\t'); fam[f[12]] = f[0]; size[f[0]] += 1
    fam = {g: f for g, f in fam.items() if size[f] >= 2}
    cand = collections.defaultdict(list)  # U -> [(junctions spanned, identity, S, matching bases, share of U aligned, repeat share of the aligned part)]
    for l in open(pre + '.paf'):
        f = l.split('\t', 12); u, s = f[0], f[5]
        if u not in loci or s not in loci: continue
        U, S = loci[u], loci[s]
        if U[1] == S[1] and U[3] < S[4] and U[4] > S[3]: continue
        nm = re.search(r'\tNM:i:(\d+)', l); cg = re.search(r'\tcg:Z:(\S+)', l); idt = 1 - int(nm.group(1)) / max(1, int(f[10]))
        if idt >= IDENT: cand[u].append((spanned(int(f[7]), int(f[8]), cg.group(1), S[5]), idt, s, int(f[9]), (int(f[3]) - int(f[2])) / int(f[1]), rep_share(U[1], U[3] + int(f[2]), U[3] + int(f[3])) if repeats else 0.0))
    nU = sum(1 for v in loci.values() if v[0] == 'U'); print(f'loci: {nU} single-exon (U), {len(loci) - nU} spliced (S); U with an annotated gene {sum(1 for g, v in loci.items() if v[0] == "U" and g in gene)}; U in a family of >= 2 today {sum(1 for g, v in loci.items() if v[0] == "U" and g in fam)}')
    s_by_gene = collections.defaultdict(set)
    for g, v in loci.items():
        if v[0] == 'S' and g in gene: s_by_gene[gene[g]].add(g)
    partners = collections.defaultdict(set)
    for a, b in rel: partners[a].add(b)
    bygrp = collections.defaultdict(set)
    for g, r in grp.items():
        if r: bygrp[r].add(g)
    def rel_s(u):
        a = gene.get(u)
        if a is None: return set()
        gs = set(partners[a]) | (bygrp[grp[a]] - {a} if grp.get(a) else set()); return {s for b in gs for s in s_by_gene.get(b, ())}
    truthU = {u: rel_s(u) for u, v in loci.items() if v[0] == 'U'}; truthU = {u: v for u, v in truthU.items() if v}
    today = sum(1 for u, v in truthU.items() if u in fam and any(fam.get(s) == fam[u] for s in v))
    print(f'reach truth: {len(truthU)} single-exon loci with an assembled spliced locus on a related gene; in one family with it today {today} ({today / max(1, len(truthU)):.3f})')
    def pick(v, J): v = [x for x in v if x[0] >= J]; return max(v)[:3] if v else None
    def contain(v, filt): v = [x for x in v if x[4] >= 0.70 and (not filt or x[5] < 0.50)]; return max(v, key=lambda x: x[3])[:3] if v else None
    arms = [('J1', lambda v: pick(v, 1)), ('J2', lambda v: pick(v, 2)), ('J3', lambda v: pick(v, 3))]
    if repeats: arms += [('C', lambda v: contain(v, 1)), ('C no repeat filter', lambda v: contain(v, 0)), ('J2+C', lambda v: pick(v, 2) or contain(v, 1))]
    print('arm\tattachments\tU on nothing annotated\tS on nothing annotated\tjudged\trelated\tprecision\tpseudogene without a parent in the truth\tprecision without those\tsame gene\treach\treach share\tU already in another family\tnew families (S had none)')
    with open(pre + '.edges.tsv', 'w') as w:
        w.write('arm\tunspliced\tspliced\tjunctions\tidentity\tgene_u\tgene_s\tverdict\n')
        for name, fn in arms:
            C = collections.Counter(); att = {u: e for u, e in ((u, fn(v)) for u, v in cand.items()) if e}
            for u, (nj, idt, s) in att.items():
                a, b = gene.get(u), gene.get(s)
                verdict = 'U unannotated' if a is None else 'S unannotated' if b is None else 'same gene' if a == b else 'related' if related(a, b) else 'unrelated'
                C[verdict] += 1; w.write(f'{name}\t{u}\t{s}\t{nj}\t{idt:.3f}\t{a}\t{b}\t{verdict}\n')
                if verdict == 'unrelated' and a in orphan: C['orphan'] += 1
                if u in fam and fam.get(s) != fam[u]: C['other family'] += 1
                if s not in fam: C['new family'] += 1
            reach = sum(1 for u, v in truthU.items() if u in att and (att[u][2] in v or (att[u][2] in fam and any(fam.get(s) == fam[att[u][2]] for s in v))))
            j = C['related'] + C['unrelated']
            print(name, len(att), C['U unannotated'], C['S unannotated'], j, C['related'], f'{C["related"] / max(1, j):.3f}', C['orphan'], f'{C["related"] / max(1, j - C["orphan"]):.3f}', C['same gene'], reach, f'{reach / max(1, len(truthU)):.3f}', C['other family'], C['new family'], sep='\t')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert spanned(0, 300, '300M', [100, 200]) == 2 and spanned(90, 300, '210M', [100, 200]) == 1 and spanned(0, 400, '100M50I300M', [100, 200]) == 1 and spanned(0, 300, '95M5D200M', [100]) == 1
        print('retro_edges selftest ok')
    elif sys.argv[1] == 'prep': prep(*sys.argv[2:5])
    else: score(*sys.argv[2:7])
