#!/usr/bin/env python3
"""Trans-species polymorphism scan on phased ape assemblies (row 2060).

One human CDS per gene is aligned (minimap2 splice:hq, --cs=long) to both haplotypes of each individual; every
haplotype base is projected onto the human CDS coordinate. A species is heterozygous at a column when its two
haplotypes carry different bases. A shared site of a species pair = both heterozygous with the same two alleles.
A haplotype candidate = two shared sites in one gene whose alleles sit on the haplotypes the same way in both
species, <= MAX_SPAN bp apart on the human mat haplotype, with no site between them where the two species are
each homozygous for different bases (that site would group the four haplotypes by species, not by allele).

  tsp_scan.py pick GFF3.gz > ids.txt              one NM_ transcript per gene (longest CDS, not a Liftoff extra copy)
  tsp_scan.py scan CDS.fa SPECIES.tsv OUTDIR      SPECIES.tsv: species, label, paf (two rows per species)
  tsp_scan.py test
"""
import gzip, itertools, re, sys
from collections import defaultdict

MIN_COVER, TIE, MAX_SPAN = 0.90, 0.98, 10_000
COMP = str.maketrans('acgtnACGTN', 'tgcanTGCAN')
WITHIN = {frozenset(('PTR', 'PPA')), frozenset(('PPY', 'PAB'))}  # recent splits: shared variation mostly ILS
MHC = {'HLA-A', 'HLA-B', 'HLA-C', 'HLA-DRB1', 'HLA-DQA1', 'HLA-DQB1', 'HLA-DPA1', 'HLA-DPB1'}


def pick(gff):
    cds, gene, bad = defaultdict(int), {}, set()
    for line in gzip.open(gff, 'rt'):
        f = line.split('\t')
        if len(f) < 9 or f[2] != 'CDS':
            continue
        a = dict(kv.split('=', 1) for kv in f[8].strip().split(';') if '=' in kv)
        t = a.get('Parent', '')
        if not t.startswith('NM_') or f[0] in ('chrX', 'chrY', 'chrM'):  # males carry one X: the other haplotype would align to a paralog
            continue
        if a.get('extra_copy_number', '0') != '0':
            bad.add(t)
        cds[t] += int(f[4]) - int(f[3]) + 1
        gene[t] = a.get('gene', t)
    best = {}
    for t, n in cds.items():
        if t not in bad and n % 3 == 0 and n > best.get(gene[t], ('', 0))[1]:
            best[gene[t]] = (t, n)
    for g, (t, _) in sorted(best.items()):
        print(t)


def walk(qlen, strand, qs, qe, ts, cs):
    base, tpos = ['N'] * qlen, [None] * qlen
    k, t = (qs if strand == '+' else qlen - qe), ts
    for op, s in re.findall(r'([=*+\-~])([a-z]{2}\d+[a-z]{2}|[A-Za-z]+)', cs):
        if op in '=*':
            for b in (s if op == '=' else s[0]):  # '*ab': target a, query b
                o = k if strand == '+' else qlen - 1 - k
                base[o] = (b if strand == '+' else b.translate(COMP)).upper()
                tpos[o] = t
                k, t = k + 1, t + 1
        elif op == '+':  # query bases absent from the haplotype
            for _ in s:
                base[k if strand == '+' else qlen - 1 - k] = '-'
                k += 1
        elif op == '-':
            t += len(s)
        else:  # '~gt123ag' intron
            t += int(re.search(r'\d+', s).group())
    return base, tpos


def read_paf(path, only=None):
    """Per query: (bases, target positions) of the best primary, or None when it covers < MIN_COVER or a
    secondary scores >= TIE x the primary (a near-equal second place = possible paralog or collapse)."""
    hits = defaultdict(list)
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        if only is not None and f[0] not in only:
            continue
        tags = dict((x[:2], x[5:]) for x in f[12:])
        hits[f[0]].append((int(tags.get('AS', 0)), tags.get('tp', 'P'), f))
    out = {}
    for q, hs in hits.items():
        prim = [h for h in hs if h[1] == 'P']
        if not prim:
            continue
        best = max(prim, key=lambda h: h[0])
        f = best[2]
        qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
        if (qe - qs) / qlen < MIN_COVER or any(h is not best and h[0] >= TIE * best[0] for h in hs):
            out[q] = None
            continue
        cs = next(x[5:] for x in f[12:] if x.startswith('cs:Z:'))
        out[q] = (f[5],) + walk(qlen, f[4], qs, qe, int(f[7]), cs)
    return out


def cpg(seq, i):
    return (seq[i] == 'C' and seq[i + 1:i + 2] == 'G') or (seq[i] == 'G' and i > 0 and seq[i - 1] == 'C')


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip().upper())
    return {k: ''.join(v) for k, v in seqs.items()}


def scan(cds_fa, species_tsv, outdir):
    seqs = read_fasta(cds_fa)
    names = {}
    for line in open(cds_fa):
        if line.startswith('>'):
            m = re.search(r'gene(?:_name)?=([^;\s]+)', line)
            names[line[1:].split()[0]] = m.group(1) if m else line[1:].split()[0]
    sp = defaultdict(list)
    for line in open(species_tsv):
        if line.strip() and not line.startswith('#'):
            s, label, paf = line.split()[:3]
            sp[s].append((label, read_paf(paf)))
    species = list(sp)
    assert all(len(v) == 2 for v in sp.values()), 'two haplotypes per species'
    hap = defaultdict(dict)       # hap[s][q] = (haplotype 1 bases, haplotype 2 bases), genes passing both
    het = defaultdict(dict)       # het[s][(q, i)] = (b1, b2)
    span_pos = {}                 # target position on the first species' first haplotype (human mat)
    stats = {s: [0, 0, 0] for s in species}  # genes passed, failed, columns
    for q, seq in seqs.items():
        for s in species:
            (_, a), (_, b) = sp[s]
            ha, hb = a.get(q), b.get(q)
            if not ha or not hb:
                stats[s][1] += q in a or q in b
                continue
            stats[s][0] += 1
            x, y = ''.join(ha[1]), ''.join(hb[1])
            hap[s][q] = (x, y)
            if s == species[0]:
                span_pos[q] = ha[2]
            for i in range(len(seq)):
                if x[i] in 'ACGT' and y[i] in 'ACGT':
                    stats[s][2] += 1
                    if x[i] != y[i]:
                        het[s][(q, i)] = (x[i], y[i])
    called = lambda s, q, i: hap[s][q][0][i] in 'ACGT' and hap[s][q][1][i] in 'ACGT'
    homo = lambda s, q, i: called(s, q, i) and hap[s][q][0][i] == hap[s][q][1][i]
    with open(f'{outdir}/species.tsv', 'w') as o:
        o.write('species\tgenes_pass\tgenes_fail\tcolumns\thet_sites\thet_per_kb\thet_cpg\n')
        for s in species:
            n = len(het[s]); c = stats[s][2]
            o.write(f'{s}\t{stats[s][0]}\t{stats[s][1]}\t{c}\t{n}\t{1000 * n / max(c, 1):.3f}\t'
                    f'{sum(cpg(seqs[q], i) for q, i in het[s])}\n')
    sites_o = open(f'{outdir}/shared_sites.tsv', 'w')
    sites_o.write('pair\tkind\tgene\ttranscript\tcds_pos\talleles\tcpg\n')
    cand_o = open(f'{outdir}/candidates.tsv', 'w')
    cand_o.write('pair\tkind\tgene\ttranscript\tpos1\tpos2\tspan_bp\tshared_in_gene\tspecies_split_between\n')
    summ = open(f'{outdir}/pairs.tsv', 'w')
    summ.write('pair\tkind\tgenes_both\tshared_sites\texpected_by_chance\tratio\tshared_noMHC\texpected_noMHC\t'
               'candidate_genes\tcandidate_genes_noMHC\n')
    for x, y in itertools.combinations(species, 2):
        kind = 'within_genus' if frozenset((x, y)) in WITHIN else 'cross_genus'
        both = set(hap[x]) & set(hap[y])
        # chance: sites placed uniformly within a class (CpG or not, unordered allele pair) over the columns
        # both species call; expected coincidences = sum over classes n_x * n_y / columns of that class
        res = {}
        for tag, genes in (('all', both), ('noMHC', {q for q in both if names.get(q) not in MHC})):
            nx, ny, cols = defaultdict(int), defaultdict(int), defaultdict(int)
            for s, o, n in ((x, y, nx), (y, x, ny)):
                for (q, i), al in het[s].items():
                    if q in genes and called(o, q, i):
                        n[(cpg(seqs[q], i), frozenset(al))] += 1
            for q in genes:
                for i, b in enumerate(seqs[q]):
                    if called(x, q, i) and called(y, q, i):
                        for alt in 'ACGT':
                            if alt != b:
                                cols[(cpg(seqs[q], i), frozenset((b, alt)))] += 1
            exp = sum(nx[c] * ny[c] / cols[c] for c in nx if cols.get(c))
            shared = [(q, i) for (q, i) in het[x] if q in genes and (q, i) in het[y]
                      and set(het[x][(q, i)]) == set(het[y][(q, i)])]
            res[tag] = (shared, exp)
        shared, exp = res['all']
        for q, i in sorted(shared):
            sites_o.write(f'{x}-{y}\t{kind}\t{names.get(q, q)}\t{q}\t{i}\t{"".join(sorted(het[x][(q, i)]))}\t'
                          f'{int(cpg(seqs[q], i))}\n')
        by_gene = defaultdict(list)
        for q, i in shared:
            by_gene[q].append(i)
        cands = set()
        for q, pos in by_gene.items():
            pos.sort()
            for i, j in itertools.combinations(pos, 2):
                if not phase_ok(het[x][(q, i)], het[x][(q, j)], het[y][(q, i)], het[y][(q, j)]):
                    continue
                tp = span_pos.get(q)
                ti, tj = (tp[i], tp[j]) if tp else (None, None)
                span = abs(tj - ti) if ti is not None and tj is not None else -1
                split = sum(1 for k in range(i + 1, j) if homo(x, q, k) and homo(y, q, k)
                            and hap[x][q][0][k] != hap[y][q][0][k])
                if 0 <= span <= MAX_SPAN and split == 0:
                    cands.add(q)
                    cand_o.write(f'{x}-{y}\t{kind}\t{names.get(q, q)}\t{q}\t{i}\t{j}\t{span}\t{len(pos)}\t{split}\n')
        sh2, exp2 = res['noMHC']
        summ.write(f'{x}-{y}\t{kind}\t{len(both)}\t{len(shared)}\t{exp:.2f}\t{len(shared) / exp if exp else 0:.2f}\t'
                   f'{len(sh2)}\t{exp2:.2f}\t{len(cands)}\t{sum(names.get(q) not in MHC for q in cands)}\n')
    for f in (sites_o, cand_o, summ):
        f.close()


def phase_ok(x_i, x_j, y_i, y_j):
    """Haplotypes as (allele at i, allele at j): same two haplotypes in both species."""
    return {(x_i[0], x_j[0]), (x_i[1], x_j[1])} == {(y_i[0], y_j[0]), (y_i[1], y_j[1])}


def test():
    # + strand, 10 bp query, one substitution (target a, query c at query pos 3), intron, 1 bp query insertion
    b, t = walk(10, '+', 0, 10, 100, '=ACG*ac~gt50ag=TG+t=CCA')
    assert ''.join(b) == 'ACGATG-CCA', b
    assert t[3] == 103 and t[4] == 104 + 50, t
    # - strand: query AACGT, target-strand query ACGTT; the haplotype has T where it shows C (oriented pos 1)
    b, t = walk(5, '-', 0, 5, 0, '=A*tc=GTT')
    assert ''.join(b) == 'AACAT', b
    assert phase_ok(('A', 'G'), ('C', 'T'), ('G', 'A'), ('T', 'C'))
    assert not phase_ok(('A', 'G'), ('C', 'T'), ('A', 'G'), ('T', 'C'))
    assert cpg('ACGT', 1) and cpg('ACGT', 2) and not cpg('ACGT', 0)
    print('self-test ok')


if __name__ == '__main__':
    {'pick': lambda: pick(sys.argv[2]), 'scan': lambda: scan(*sys.argv[2:5]), 'test': test}[sys.argv[1]]()
