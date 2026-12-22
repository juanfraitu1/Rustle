#!/usr/bin/env python3
"""Expression of named gene families counted on ANNOTATED genes, straight from the BAM (no assembly; register 2596).

    annot_expression.py genes ANNOT.gtf|gff GENOME.fa OUT [--chrom C] [--families FILE]   -> OUT.genes.tsv, OUT.genes.fa
    annot_expression.py count OUT.genes.tsv BAM OUT [--threads N] [--reads]                -> OUT.expression.tsv (+ OUT.reads.tsv)
    annot_expression.py --selftest

genes: every annotated gene (on chromosome C, when given) whose name or description fits a family. Default families =
the Y ampliconic genes; FILE = lines `family<TAB>name regex<TAB>description regex`. The exons of the gene's longest
transcript are its sequence. A GROUP = genes of one family linked by either rule: the sequences align over >= 0.8 of
the shorter at >= 0.99 identity (minimap2 asm20), or no read can tell them apart (the transcript, or its 3' 70 %, mapped
to the genome like a read has a place with the same `ms` on the other gene). count: the rule of tools/family_expression.py on those genes. A read
belongs to the gene its primary alignment covers (>= 50 exon bases) and to every place where it aligns with the SAME
`ms`. All of those in one group: the group gets the read. Several groups of one family: the family alone
(`unresolved`). A tied place in another family or on no listed gene: counted nowhere, tallied `tied_outside`.
A near-tie (rival within 10 ms, not equal) stays with the primary; `contested` counts those reads.
Rows: level family / group / gene (gene: reads whose primary is there; `tied` = of those, with an equal place elsewhere)."""
import sys, os, re, subprocess, tempfile, collections

YAG = [('TSPY', r'TSPY\d+P?', r'testis-specific Y-encoded protein'), ('RBMY', r'RBMY\w+', r'RNA-binding motif protein, Y chromosome'),
       ('DAZ', r'DAZ\d+', r'deleted in azoospermia(?! ?-?(like|associated))'), ('CDY', r'CDY\d+\w*', r'testis-specific chromodomain protein Y'),
       ('BPY2', r'BPY2\w*', r'testis-specific basic protein Y 2'), ('VCY', r'VCY\w*', r'testis-specific basic protein Y 1|variable charge.* Y'),
       ('XKRY', r'XKRY\w*', r'XK-related protein.*Y'), ('HSFY', r'HSFY\w+', r'heat shock transcription factor.*Y'), ('PRY', r'PRY\w*', r'PTPN13-like protein.*Y')]

def attrs(s):
    return dict(re.findall(r'(\w+) "([^"]*)"', s)) if '"' in s and '=' not in s.split('"')[0] else dict(x.split('=', 1) for x in s.strip().split(';') if '=' in x)

def read_annot(path, chrom, fams):
    """-> {gene: (family, name, chrom, strand)}, {gene: {transcript: [(start0, end)]}}"""
    par, gene, ex = {}, {}, collections.defaultdict(lambda: collections.defaultdict(list))
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or (chrom and f[0] != chrom): continue
        a = attrs(f[8]); i = a.get('ID') or (a.get('gene_id') if f[2] == 'gene' else a.get('transcript_id'))
        if f[2] in ('gene', 'pseudogene'):
            nm = a.get('gene_name') or a.get('gene') or a.get('Name') or i; d = a.get('description', '').replace('%2C', ',')
            fam = next((k for k, rn, rd in fams if re.fullmatch(rn, nm) or (rd and re.search(rd, d))), None)
            if fam: gene[i] = (fam, nm, f[0], f[6])
        elif f[2] == 'exon':
            p = a.get('Parent'); g = a.get('gene_id') or par.get(p, p); ex[g][a.get('transcript_id') or p].append((int(f[3]) - 1, int(f[4])))
        elif i and (a.get('Parent') or a.get('gene_id')): par[i] = a.get('Parent') or a.get('gene_id')
    return gene, ex

def components(nodes, edges):
    p = {n: n for n in nodes}
    def f(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for a, b in edges: p[f(a)] = f(b)
    return {n: f(n) for n in nodes}

def gene_at(idx, ch, blocks):
    """the listed gene an alignment covers with the most exon bases (>= 50), or None"""
    best = (49, None)
    for g, e in idx.get(ch, ()):
        if e[0][0] < blocks[-1][1] and e[-1][1] > blocks[0][0]:
            o = sum(max(0, min(b, y) - max(a, x)) for a, b in blocks for x, y in e)
            if o > best[0]: best = (o, g)
    return best[1]

def equal_places(rows, genome, chrom, out):
    """pairs of genes of one family no read can tell apart: the transcript (and its 3' 70 %) mapped like a read has a place with the same `ms` on the other"""
    import pysam
    G = pysam.FastaFile(genome); rc = lambda x: x.translate(str.maketrans('ACGT', 'TGCA'))[::-1]; fam = {r[0]: r[1] for r in rows}; idx = collections.defaultdict(list); E = set()
    for k, fm, ch, st, e in rows: idx[ch].append((k, e))
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(out))) as d:
        ref = genome
        if chrom: ref = d + '/c.fa'; open(ref, 'w').write(f'>{chrom}\n{G.fetch(chrom)}\n')
        with open(d + '/q.fa', 'w') as w:
            for k, fm, ch, st, e in rows:
                x = ''.join(G.fetch(ch, a, b) for a, b in e).upper(); x = rc(x) if st == '-' else x; w.write(f'>{k} f\n{x}\n>{k} t\n{x[int(0.3 * len(x)):]}\n')
        sam = subprocess.run([os.environ.get('RUSTLE_MINIMAP2', 'minimap2'), '-a', '-x', 'splice:hq', '-uf', '--secondary=yes', '-N', '100', '-p', '0.5', '-t', '8', ref, d + '/q.fa'], capture_output=True, text=True, check=True).stdout
        open(d + '/q.sam', 'w').write(sam); A = collections.defaultdict(list)
        for x in pysam.AlignmentFile(d + '/q.sam'):
            if not x.is_unmapped and not x.is_supplementary: A[x.query_name, x.query_sequence is not None and not x.is_secondary and len(x.query_sequence)].append((not x.is_secondary, x.get_tag('ms'), gene_at(idx, x.reference_name, x.get_blocks())))
    by = collections.defaultdict(list)
    for (q, _), v in A.items(): by[q].extend(v)
    for q, v in by.items():      # the two forms of one gene share a name: judge each primary with the secondaries that have its `ms`
        for p in (a for a in v if a[0]):
            E |= {(q, a[2]) for a in v if a[1] == p[1] and a[2] and a[2] != q and fam[a[2]] == fam[q]}
    return E

def genes(annot, genome, out, chrom=None, famfile=None):
    import pysam
    fams = [l.rstrip('\n').split('\t') for l in open(famfile) if l.strip()] if famfile else YAG
    gene, ex = read_annot(annot, chrom, fams); G = pysam.FastaFile(genome); rows = []
    for g, (fam, nm, ch, st) in gene.items():
        if not ex.get(g): continue
        e = sorted(max(ex[g].values(), key=lambda v: sum(b - a for a, b in v))); rows.append([f'{nm}@{ch}:{e[0][0]}', fam, ch, st, e])
    if not rows: sys.exit(f'annot_expression: no gene of the listed families in {annot}' + (f' on {chrom}' if chrom else ''))
    with open(out + '.genes.fa', 'w') as w:
        for k, fam, ch, st, e in rows: w.write(f'>{k}\n' + ''.join(G.fetch(ch, a, b) for a, b in e).upper() + '\n')
    P = subprocess.run([os.environ.get('RUSTLE_MINIMAP2', 'minimap2'), '-x', 'asm20', '-c', '-X', '-N', '100', '-p', '0.1', out + '.genes.fa', out + '.genes.fa'], capture_output=True, text=True, check=True).stdout
    fam = {r[0]: r[1] for r in rows}; E = set()
    for l in P.splitlines():
        f = l.split('\t')
        if fam[f[0]] == fam[f[5]] and int(f[3]) - int(f[2]) >= 0.8 * min(int(f[1]), int(f[6])) and int(f[9]) >= 0.99 * int(f[10]): E.add((f[0], f[5]))
    E |= equal_places(rows, genome, chrom, out)
    c = components([r[0] for r in rows], E); n = {}
    with open(out + '.genes.tsv', 'w') as w:
        w.write('gene\tfamily\tgroup\tchrom\tstrand\texons\n')
        for k, fm, ch, st, e in rows:
            g = n.setdefault(c[k], f'{fm}.G{sum(1 for x in n.values() if x.startswith(fm + ".G")) + 1}'); w.write(f"{k}\t{fm}\t{g}\t{ch}\t{st}\t{','.join(f'{a}-{b}' for a, b in e)}\n")
    by = collections.Counter(r[1] for r in rows); print('annot_expression:', len(rows), 'genes;', ', '.join(f'{k} {v} in {len({g for g in n.values() if g.startswith(k + ".G")})} groups' for k, v in sorted(by.items())), '->', out + '.genes.tsv')

def decide(places, group, family):
    """places = genes (None = no listed gene) of the primary and of its equal-`ms` alignments -> ('group', G) / ('family', F) / ('outside', F)"""
    g0 = places[0]
    if None in places or len({family[g] for g in places}) > 1: return 'outside', family[g0]
    return ('group', group[g0]) if len({group[g] for g in places}) == 1 else ('family', family[g0])

def count(gt, bam, out, threads=8, reads=False):
    import pysam
    RD = open(out + '.reads.tsv', 'w') if reads else None   # --reads: read, gene of the primary, equal places, near-tie, decision
    R = [l.rstrip('\n').split('\t') for l in list(open(gt))[1:]]; group = {r[0]: r[2] for r in R}; family = {r[0]: r[1] for r in R}; idx = collections.defaultdict(list)
    for r in R: idx[r[3]].append((r[0], [tuple(map(int, x.split('-'))) for x in r[5].split(',')]))
    gene_of = lambda ch, blocks: gene_at(idx, ch, blocks)
    B = pysam.AlignmentFile(bam); names = set()
    for ch, v in idx.items():
        if ch not in B.references: sys.exit(f'annot_expression: {ch} of {gt} is not in {bam}')
        for g, e in v:
            for x in B.fetch(ch, e[0][0], e[-1][1]):
                if not x.is_supplementary and gene_of(ch, x.get_blocks()): names.add(x.query_name)
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(out))) as d:
        open(d + '/n', 'w').write('\n'.join(names) + '\n'); subprocess.run(['samtools', 'view', '-@', str(threads), '-b', '-F', '0x804', '-N', d + '/n', '-o', d + '/r.bam', bam], check=True)
        A = collections.defaultdict(list)
        for x in pysam.AlignmentFile(d + '/r.bam'): A[x.query_name].append((not x.is_secondary, x.get_tag('ms'), gene_of(x.reference_name, x.get_blocks())))
    fam = collections.defaultdict(collections.Counter); grp = collections.Counter(); gen = collections.defaultdict(collections.Counter)
    for q, v in A.items():
        p = [a for a in v if a[0]]
        if len(p) != 1 or p[0][2] is None: continue
        ms, g0 = p[0][1], p[0][2]; tie = [a[2] for a in v if not a[0] and a[1] == ms]; near = any(not a[0] and ms - 10 <= a[1] < ms for a in v)
        k, w = decide([g0] + tie, group, family); gen[g0]['reads'] += 1; RD and RD.write(f'{q}\t{g0}\t{len(tie)}\t{int(near)}\t{k}\t{w}\n'); gen[g0]['tied'] += bool(tie); gen[g0]['contested'] += near and not tie
        if k == 'group': grp[w] += 1; fam[w.rsplit('.G', 1)[0]]['reads'] += 1
        elif k == 'family': fam[w]['reads'] += 1; fam[w]['unresolved'] += 1
        else: fam[w]['tied_outside'] += 1
    with open(out + '.expression.tsv.tmp', 'w') as w:
        w.write('family\tlevel\tname\tgenes\treads\tunresolved\ttied_outside\ttied\tcontested\n')
        for f in sorted(set(family.values())):
            w.write(f"{f}\tfamily\t.\t{sum(v == f for v in family.values())}\t{fam[f]['reads']}\t{fam[f]['unresolved']}\t{fam[f]['tied_outside']}\t.\t.\n")
            for g in sorted({v for k, v in group.items() if family[k] == f}): w.write(f"{f}\tgroup\t{g}\t{sum(v == g for v in group.values())}\t{grp[g]}\t.\t.\t.\t.\n")
            for g in sorted(k for k in family if family[k] == f): w.write(f"{f}\tgene\t{g}\t1\t{gen[g]['reads']}\t.\t.\t{gen[g]['tied']}\t{gen[g]['contested']}\n")
    os.replace(out + '.expression.tsv.tmp', out + '.expression.tsv')
    RD and RD.close()
    t = sum(v['reads'] for v in fam.values()); print(f"annot_expression: {t} reads on {len(fam)} families ({sum(grp.values())} in a group, {sum(v['unresolved'] for v in fam.values())} family only), {sum(v['tied_outside'] for v in fam.values())} tied outside -> {out}.expression.tsv")

def selftest():
    grp = {'a': 'T.G1', 'b': 'T.G1', 'c': 'T.G2', 'd': 'R.G1'}; fam = {'a': 'T', 'b': 'T', 'c': 'T', 'd': 'R'}
    assert decide(['a'], grp, fam) == ('group', 'T.G1') and decide(['a', 'b'], grp, fam) == ('group', 'T.G1')
    assert decide(['a', 'c'], grp, fam) == ('family', 'T') and decide(['a', 'd'], grp, fam) == ('outside', 'T') and decide(['a', None], grp, fam) == ('outside', 'T')
    assert components('abc', [('a', 'b')])['a'] == components('abc', [('a', 'b')])['b'] != components('abc', [('a', 'b')])['c']
    assert attrs('gene_id "G1"; gene_name "TSPY3";')['gene_name'] == 'TSPY3' and attrs('ID=gene-X;description=testis-specific Y-encoded protein 3')['ID'] == 'gene-X'
    with tempfile.TemporaryDirectory() as d:
        open(d + '/a.gff', 'w').write('Y\tx\tgene\t1\t900\t.\t+\t.\tID=gene-L1;Name=L1;description=testis-specific Y-encoded protein 3-like\nY\tx\tmRNA\t1\t900\t.\t+\t.\tID=rna-1;Parent=gene-L1\nY\tx\texon\t1\t100\t.\t+\t.\tParent=rna-1\nY\tx\texon\t801\t900\t.\t+\t.\tParent=rna-1\n'
                                    'Y\tx\tgene\t1\t900\t.\t+\t.\tID=gene-L2;Name=TSPYL1;description=testis-specific Y-encoded-like protein 1\n')
        g, e = read_annot(d + '/a.gff', 'Y', YAG); assert list(g) == ['gene-L1'] and g['gene-L1'][0] == 'TSPY' and e['gene-L1']['rna-1'] == [(0, 100), (800, 900)], (g, dict(e))
    print('annot_expression: selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]; opt = lambda k, d=None: a[a.index(k) + 1] if k in a else d
    if a == ['--selftest']: selftest()
    elif len(a) >= 4 and a[0] == 'genes': genes(a[1], a[2], a[3], opt('--chrom'), opt('--families'))
    elif len(a) >= 4 and a[0] == 'count': count(a[1], a[2], a[3], int(opt('--threads', 8)), '--reads' in a)
    else: sys.exit(__doc__)
