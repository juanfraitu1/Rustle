#!/usr/bin/env python3
"""Expression of named gene families counted on ANNOTATED genes, straight from the BAM (no assembly; register 2596).

    annot_expression.py genes ANNOT.gtf|gff GENOME.fa OUT [--chrom C] [--families FILE] [--attr KEY=VALUE=FAMILY] [--alleles A.fa [--least N]]   -> OUT.genes.tsv, OUT.genes.fa
    annot_expression.py alleles OUT.genes.tsv GENOME.fa PANEL.txt OUT [--threads N]        -> OUT.alleles.fa, OUT.alleles.tsv (PANEL.txt: one haplotype FASTA per line)
    annot_expression.py count OUT.genes.tsv BAM OUT [--threads N] [--reads]                -> OUT.expression.tsv (+ OUT.reads.tsv)
    annot_expression.py --selftest

genes: every annotated gene (on chromosome C, when given) whose name or description fits a family. Default families =
the Y ampliconic genes; FILE = lines `family<TAB>name regex<TAB>description regex`; --attr adds the genes whose
annotation attribute KEY is VALUE (e.g. related_group=RG00060=NPIP). An annotated gene outside the list on which a
member's WHOLE transcript has a place within 10 `ms` of its best, and whose own whole transcript has one on a member, joins that
member's family and group: a copy under another name. --alleles: FASTA `GENE|NAME` of the genes' transcripts as other
individuals carry them; two genes are also linked when >= N (--least, default 2) alleles of the one have their best place on the other
(copies that trade sequence between people are one group). The exons of the gene's longest
transcript are its sequence. A GROUP = genes of one family linked by either rule: the sequences align over >= 0.8 of
the shorter at >= 0.99 identity (minimap2 asm20), or no read can tell them apart (the transcript, or its 3' 70 %, mapped
to the genome like a read has a place with the same `ms` on the other gene). count: the rule of tools/family_expression.py on those genes. A read
belongs to the gene its primary alignment covers (>= 50 exon bases) and to every place where it aligns with the SAME
`ms`. All of those in one group: the group gets the read. Several groups of one family: the family alone
(`unresolved`). A tied place in another family or on no listed gene: counted nowhere, tallied `tied_outside`.
A near-tie (rival within 10 ms, not equal) stays with the primary; `contested` counts those reads.
Rows: level family / group / gene (gene: reads whose primary is there; `tied` = of those, with an equal place elsewhere)."""
import sys, os, re, subprocess, tempfile, collections
from concurrent.futures import ThreadPoolExecutor

YAG = [('TSPY', r'TSPY\d+P?', r'testis-specific Y-encoded protein'), ('RBMY', r'RBMY\w+', r'RNA-binding motif protein, Y chromosome'),
       ('DAZ', r'DAZ\d+', r'deleted in azoospermia(?! ?-?(like|associated))'), ('CDY', r'CDY\d+\w*', r'testis-specific chromodomain protein Y'),
       ('BPY2', r'BPY2\w*', r'testis-specific basic protein Y 2'), ('VCY', r'VCY\w*', r'testis-specific basic protein Y 1|variable charge.* Y'),
       ('XKRY', r'XKRY\w*', r'XK-related protein.*Y'), ('HSFY', r'HSFY\w+', r'heat shock transcription factor.*Y'), ('PRY', r'PRY\w*', r'PTPN13-like protein.*Y')]

def attrs(s):
    return dict(re.findall(r'(\w+) "([^"]*)"', s)) if '"' in s and '=' not in s.split('"')[0] else dict(x.split('=', 1) for x in s.strip().split(';') if '=' in x)

def read_annot(path, chrom, fams, attr=None):
    """-> {gene: (family, name, chrom, strand)} of the listed families, {gene: {transcript: [(start0, end)]}} and {gene: (None, name, chrom, strand)} of every gene"""
    par, gene, ex, allg = {}, {}, collections.defaultdict(lambda: collections.defaultdict(list)), {}
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or (chrom and f[0] != chrom): continue
        a = attrs(f[8]); i = a.get('ID') or (a.get('gene_id') if f[2] == 'gene' else a.get('transcript_id'))
        if f[2] in ('gene', 'pseudogene'):
            nm = a.get('gene_name') or a.get('gene') or a.get('Name') or i; d = a.get('description', '').replace('%2C', ',')
            fam = next((k for k, rn, rd in fams if re.fullmatch(rn, nm) or (rd and re.search(rd, d))), None)
            if not fam and attr and a.get(attr[0]) == attr[1]: fam = attr[2]
            allg[i] = (None, nm, f[0], f[6])
            if fam: gene[i] = (fam, nm, f[0], f[6])
        elif f[2] == 'exon':
            p = a.get('Parent'); g = a.get('gene_id') or par.get(p, p); ex[g][a.get('transcript_id') or p].append((int(f[3]) - 1, int(f[4])))
        elif i and (a.get('Parent') or a.get('gene_id')): par[i] = a.get('Parent') or a.get('gene_id')
    return gene, ex, allg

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

def like_reads(fa, ref, idx, threads=8):
    """sequences mapped to the genome as the reads are -> {name: [(is primary, ms, listed gene or None)]}"""
    import pysam
    sam = subprocess.run([os.environ.get('RUSTLE_MINIMAP2', 'minimap2'), '-a', '-x', 'splice:hq', '-uf', '--secondary=yes', '-N', '100', '-p', '0.5', '-t', str(threads), ref, fa], capture_output=True, text=True, check=True).stdout
    open(fa + '.sam', 'w').write(sam); by = collections.defaultdict(list)
    for x in pysam.AlignmentFile(fa + '.sam'):
        if not x.is_unmapped and not x.is_supplementary: by[x.query_name].append((not x.is_secondary, x.get_tag('ms'), gene_at(idx, x.reference_name, x.get_blocks())))
    return by

def tx(G, r):
    x = ''.join(G.fetch(r[2], a, b) for a, b in r[4]).upper(); return x.translate(str.maketrans('ACGT', 'TGCA'))[::-1] if r[3] == '-' else x

def both_forms(G, rows, path):      # the transcript, and its 3' 70 % as NAME|3: a read rarely starts at the first base
    with open(path, 'w') as w:
        for r in rows: x = tx(G, r); w.write(f'>{r[0]}\n{x}\n>{r[0]}|3\n{x[int(0.3 * len(x)):]}\n')

def equal_places(rows, G, ref, d, cand=()):
    """-> pairs of genes of one family no read can tell apart (a place with the same `ms` as the best), and the genes outside the list that are
    copies under another name: a member's transcript scores within 10 ms of its best on them AND theirs does so on a member"""
    fam = {r[0]: r[1] for r in rows}; idx = collections.defaultdict(list); E, extra = set(), {}
    for r in list(rows) + list(cand): idx[r[2]].append((r[0], r[4]))
    both_forms(G, rows, d + '/q.fa')
    for name, v in like_reads(d + '/q.fa', ref, idx).items():      # each primary with the secondaries of its `ms`
        q = name.split('|3')[0]
        for p in (a for a in v if a[0]):
            E |= {(q, a[2]) for a in v if a[1] == p[1] and a[2] and a[2] != q and fam.get(a[2]) == fam[q]}
            if name == q: extra.update({a[2]: (fam[q], q) for a in v if a[1] >= p[1] - 10 and a[2] and a[2] not in fam})   # whole transcripts only: a shared part is not a copy
    if extra:      # the reverse condition: a neighbour that only shares an exon with a long member transcript does not come back
        both_forms(G, [r for r in cand if r[0] in extra], d + '/c.fa'); back = set()
        for q, v in like_reads(d + '/c.fa', ref, idx).items():
            if q in extra and any(a[1] >= p[1] - 10 and fam.get(a[2]) == extra[q][0] for p in v if p[0] for a in v): back.add(q)
        extra = {k: v for k, v in extra.items() if k in back}
    return E, extra

def allele_pairs(fa, ref, rows, d, least=2):
    """FASTA of alleles `GENE|NAME` (a gene's transcript as other individuals carry it, transcript strand) -> pairs of genes of one family
    where at least `least` alleles of the one have their best place (or one with the same `ms`) on the other"""
    fam = {r[0]: r[1] for r in rows}; idx = collections.defaultdict(list); n = collections.Counter()
    for r in rows: idx[r[2]].append((r[0], r[4]))
    for q, v in like_reads(fa, ref, idx).items():
        g = q.split('|')[0]; p = [a for a in v if a[0]]
        if g in fam and p: n.update({(g, b) for b in {a[2] for a in v if a[1] == p[0][1]} if b and b != g and fam.get(b) == fam[g]})
    return {k for k, c in n.items() if c >= least}

def project(f):
    """PAF line with cs -> function: gene position (0-based) -> haplotype position, or None where the gene base is not aligned"""
    up = f[4] == '+'; q = int(f[2]) if up else int(f[3]); t = int(f[7]); B = []
    for o in re.findall(r'(:\d+|\*[a-z][a-z]|[+-][a-z]+)', next(x[5:] for x in f[12:] if x.startswith('cs:Z:'))):
        n = int(o[1:]) if o[0] == ':' else 1 if o[0] == '*' else len(o) - 1
        if o[0] in ':*': B.append((q, t, n) if up else (q - n, t, n)); q += n if up else -n; t += n
        elif o[0] == '+': q += n if up else -n
        else: t += n
    def at(p):
        for q0, t0, n in B:
            if q0 <= p < q0 + n: return t0 + (p - q0) if up else t0 + (q0 + n - 1 - p)
        return None
    return at

def alleles(gt, genome, panel, out, threads=8):
    """the listed genes as each panel haplotype carries them AT THE GENE'S OWN PLACE -> OUT.alleles.fa (`GENE|HAPLOTYPE`, transcript strand; for
    `genes --alleles`) and OUT.alleles.tsv. The gene's genomic span is searched in the haplotype (asm20, >= 0.8 of it aligned), each hit's
    place is carried to the genome through 200 kb flanks (placed_label.lift), the best hit that comes back onto the gene is its allele, and the
    exons are cut out of the haplotype along the alignment (substitutions and indels as the haplotype has them)."""
    import pysam
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from placed_label import lift, FL
    R = [l.rstrip('\n').split('\t') for l in list(open(gt))[1:]]; G = pysam.FastaFile(genome); mm2 = os.environ.get('RUSTLE_MINIMAP2', 'minimap2')
    H = [l.strip() for l in open(panel) if l.strip() and l[0] != '#']; miss = [h for h in H if not os.path.exists(h)]
    if miss or not H: sys.exit(f'annot_expression: {panel}: ' + (f'no file {miss[0]}' if miss else 'no haplotype listed'))
    ex = {r[0]: [tuple(map(int, x.split('-'))) for x in r[5].split(',')] for r in R}; span = {r[0]: (r[3], ex[r[0]][0][0], ex[r[0]][-1][1]) for r in R}
    rc = lambda x: x.translate(str.maketrans('ACGTacgt', 'TGCAtgca'))[::-1]; per = min(14, threads)
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(out))) as d:
        with open(d + '/q.fa', 'w') as w:
            for g, (ch, a, z) in span.items(): w.write(f'>{g}\n{G.fetch(ch, a, z)}\n')
        def one(i):
            paf = subprocess.run([mm2, '-x', 'asm20', '-c', '--cs', '-N', '50', '-p', '0.3', '-I', '8G', '-t', str(per), H[i], d + '/q.fa'], capture_output=True, text=True, check=True).stdout
            F = pysam.FastaFile(H[i]); best = collections.defaultdict(list)
            for l in paf.splitlines():
                f = l.split('\t')
                if int(f[3]) - int(f[2]) >= 0.8 * int(f[1]): best[f[0]].append(f)
            with open(f'{d}/h{i}.hits', 'w') as w, open(f'{d}/h{i}.win.fa', 'w') as g, open(f'{d}/h{i}.paf', 'w') as k:
                for n, v in best.items():
                    for j, f in enumerate(sorted(v, key=lambda f: -int(f[9]))[:8]):
                        c, a, z = f[5], int(f[7]), int(f[8]); lo = max(0, a - FL); hi = min(int(f[6]), z + FL); key = f'h{i}~{n}~{j}'
                        w.write(f'{key}\th{i}\t{n}\t{j}\t{f[9]}\t0\t{c}\t{a}\t{z}\t{a - lo}\t{z - lo}\n'); g.write(f'>{key}\n{F.fetch(c, lo, hi)}\n'); k.write(key + '\t' + '\t'.join(f) + '\n')
        with ThreadPoolExecutor(max(1, threads // per)) as e: list(e.map(one, range(len(H))))
        with open(d + '/all.fa', 'w') as g, open(d + '/all.hits', 'w') as w:
            for i in range(len(H)): g.write(open(f'{d}/h{i}.win.fa').read()); w.write(open(f'{d}/h{i}.hits').read())
        with open(d + '/all.paf', 'w') as w: subprocess.run([mm2, '-x', 'asm5', '-r2k,200k', '-c', '--secondary=no', '-I', '8G', '-t', str(threads), genome, d + '/all.fa'], stdout=w, stderr=subprocess.DEVNULL, check=True)
        lift(d + '/all.hits', d + '/all.paf', d + '/places.tsv'); own = {}
        for l in open(d + '/places.tsv'):      # rows are best hit first per haplotype and gene
            p = l.rstrip('\n').split('\t'); ch, a, z = span[p[2]]
            if p[11] == 'ref' and p[12] == ch and min(int(p[14]), z) - max(int(p[13]), a) >= 0.5 * (z - a): own.setdefault((p[1], p[2]), p[0])
        n = collections.Counter(); st = {r[0]: r[4] for r in R}
        with open(out + '.alleles.fa.tmp', 'w') as w, open(out + '.alleles.tsv.tmp', 'w') as t:
            t.write('gene\thaplotype\tcontig\tstart\tend\tstrand\tsame_as_reference\n')
            for i in range(len(H)):
                F = pysam.FastaFile(H[i]); name = os.path.basename(H[i]).split('.fa')[0]
                for l in open(f'{d}/h{i}.paf'):
                    f = l.rstrip('\n').split('\t'); key, f = f[0], f[1:]; g = f[0]
                    if own.get((f'h{i}', g)) != key: continue
                    at = project(f); a0 = span[g][1]; parts = []
                    for a, b in ex[g]:
                        x, y = at(a - a0), at(b - 1 - a0)
                        if x is None or y is None: parts = None; break      # an exon end the haplotype does not have: no allele from this haplotype
                        parts.append(F.fetch(f[5], min(x, y), max(x, y) + 1).upper() if f[4] == '+' else rc(F.fetch(f[5], min(x, y), max(x, y) + 1).upper()))
                    if parts is None: n['exon end not aligned'] += 1; continue
                    seq = ''.join(parts); ref = ''.join(G.fetch(span[g][0], a, b) for a, b in ex[g]).upper(); n['alleles'] += 1; n['same as the reference'] += seq == ref
                    w.write(f">{g}|{name}\n{rc(seq) if st[g] == '-' else seq}\n"); t.write(f'{g}\t{name}\t{f[5]}\t{f[7]}\t{f[8]}\t{f[4]}\t{int(seq == ref)}\n')
    os.replace(out + '.alleles.fa.tmp', out + '.alleles.fa'); os.replace(out + '.alleles.tsv.tmp', out + '.alleles.tsv')
    print(f"annot_expression: {n['alleles']} alleles of {len({k[1] for k in own})} of {len(R)} genes in {len(H)} haplotypes ({n['same as the reference']} equal to the reference; {n['exon end not aligned']} left out, an exon end not aligned) -> {out}.alleles.fa")

def genes(annot, genome, out, chrom=None, famfile=None, attr=None, allele_fa=None, least=2):
    import pysam, shutil
    fams = [l.rstrip('\n').split('\t') for l in open(famfile) if l.strip()] if famfile else YAG
    gene, ex, allg = read_annot(annot, chrom, fams, attr and attr.split('=')); G = pysam.FastaFile(genome)
    def row(g, m):
        e = sorted(max(ex[g].values(), key=lambda v: sum(b - a for a, b in v))); return [f'{m[1]}@{m[2]}:{e[0][0]}', m[0], m[2], m[3], e]
    rows = [row(g, m) for g, m in gene.items() if ex.get(g)]; cand = {r[0]: r for r in (row(g, m) for g, m in allg.items() if g not in gene and ex.get(g))}
    if not rows: sys.exit(f'annot_expression: no gene of the listed families in {annot}' + (f' on {chrom}' if chrom else ''))
    added, near = [], set()
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(out))) as d:
        ref = genome
        if chrom: ref = d + '/ref.fa'; open(ref, 'w').write(f'>{chrom}\n{G.fetch(chrom)}\n')
        for _ in range(3):
            EQ, extra = equal_places(rows, G, ref, d, cand.values())
            if not extra: break
            for k, (fm, q) in extra.items(): r = cand.pop(k); r[1] = fm; rows.append(r); added.append(k); near.add((q, k))   # and its group: it takes that member's reads
        AL = set()
        if allele_fa: shutil.copy(allele_fa, d + '/a.fa'); AL = allele_pairs(d + '/a.fa', ref, rows, d, least)
    with open(out + '.genes.fa', 'w') as w:
        for r in rows: w.write(f'>{r[0]}\n' + ''.join(G.fetch(r[2], a, b) for a, b in r[4]).upper() + '\n')
    P = subprocess.run([os.environ.get('RUSTLE_MINIMAP2', 'minimap2'), '-x', 'asm20', '-c', '-X', '-N', '100', '-p', '0.1', out + '.genes.fa', out + '.genes.fa'], capture_output=True, text=True, check=True).stdout
    fam = {r[0]: r[1] for r in rows}; E = set()
    for l in P.splitlines():
        f = l.split('\t')
        if fam[f[0]] == fam[f[5]] and int(f[3]) - int(f[2]) >= 0.8 * min(int(f[1]), int(f[6])) and int(f[9]) >= 0.99 * int(f[10]): E.add((f[0], f[5]))
    E |= {(a, b) for a, b in EQ | near | AL if a in fam and b in fam}
    c = components([r[0] for r in rows], E); n = {}
    with open(out + '.genes.tsv', 'w') as w:
        w.write('gene\tfamily\tgroup\tchrom\tstrand\texons\n')
        for k, fm, ch, st, e in rows:
            g = n.setdefault(c[k], f'{fm}.G{sum(1 for x in n.values() if x.startswith(fm + ".G")) + 1}'); w.write(f"{k}\t{fm}\t{g}\t{ch}\t{st}\t{','.join(f'{a}-{b}' for a, b in e)}\n")
    by = collections.Counter(r[1] for r in rows); print('annot_expression:', len(rows), 'genes;', ', '.join(f'{k} {v} in {len({g for g in n.values() if g.startswith(k + ".G")})} groups' for k, v in sorted(by.items())), '->', out + '.genes.tsv'
          + (f'; joined as copies under another name: {", ".join(added)}' if added else '') + (f'; {len(AL)} pairs linked by alleles' if allele_fa else ''))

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
        g, e, al = read_annot(d + '/a.gff', 'Y', YAG); assert len(al) == 2 and list(g) == ['gene-L1'] and g['gene-L1'][0] == 'TSPY' and e['gene-L1']['rna-1'] == [(0, 100), (800, 900)], (g, dict(e))
    f = ['g', '20', '0', '20', '+', 'h', '100', '50', '67', '19', '20', '60', 'cs:Z::5*ag:4-ttt:10']; at = project(f)
    assert (at(0), at(5), at(9), at(10), at(19)) == (50, 55, 59, 63, 72), [at(i) for i in (0, 5, 9, 10, 19)]
    f[4] = '-'; at = project(f); assert (at(19), at(0)) == (50, 72), (at(19), at(0))
    print('annot_expression: selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]; opt = lambda k, d=None: a[a.index(k) + 1] if k in a else d
    if a == ['--selftest']: selftest()
    elif len(a) >= 4 and a[0] == 'genes': genes(a[1], a[2], a[3], opt('--chrom'), opt('--families'), opt('--attr'), opt('--alleles'), int(opt('--least', 2)))
    elif len(a) >= 5 and a[0] == 'alleles': alleles(a[1], a[2], a[3], a[4], int(opt('--threads', 8)))
    elif len(a) >= 4 and a[0] == 'count': count(a[1], a[2], a[3], int(opt('--threads', 8)), '--reads' in a)
    else: sys.exit(__doc__)
