#!/usr/bin/env python3
"""Row 2082: when did each copy of a multi-copy family arise on the ape tree, and does it have an assembled transcript.

    copy_age.py SPECIES.tsv FAMILIES.tsv OUT_DIR      (minimap2 on PATH; python with pysam)
    copy_age.py --selftest                            (minimap2 on PATH)

SPECIES.tsv: tag <tab> genome.fa <tab> annotation.gff[.gz] [<tab> assembly.gtf]   (as gene_graph.py)
FAMILIES.tsv: family <tab> seed species tag <tab> regex, searched in the seed species' gene symbols and descriptions.
Members are found by sequence, not by name (ape copies are RefSeq LOC genes): the longest transcript of every gene of
every species is aligned to the seed transcripts (minimap2 asm20); a gene is a member when one alignment covers
>= COVER of the shorter sequence and >= MINALN bases. The distance of two copies is the gap-compressed divergence (`de`) of their
longest pairwise alignment (minimap2 asm20, >= MINCOL matching columns, else no distance). Amendment 1 of row 2082: one
multiple alignment of the longest transcripts put unrelated isoform parts in one column (two orangutan BRCA2 at 0.13).
Class of a copy, from its nearest copy in its own species (same) and in each other species X:
  single      no other member in its species
  specific    same is nearer than every X by >= LEAD differences: the duplication is younger than every split
  shared      some X is nearer than same by >= LEAD differences: the copy predates the split from X (listed)
  unresolved  neither
`asm_tx` = assembled transcripts on the copy's contig and strand that share an intron with an annotated transcript of
the gene (single-exon gene: overlap >= half the gene). Primary alignments only: not proof of expression of a copy.
Writes OUT_DIR/FAMILY/{seeds.fa,members.fa,pairs.paf,copies.tsv} and OUT_DIR/summary.tsv; caches OUT_DIR/tx.fa, genes.pkl.
shortcut: nearest-neighbour rule on transcript sequence, no tree, no reconciliation; gene conversion makes old copies
look young. Use genomic sequence and a reconciliation tool before quoting a branch for a single copy.
shortcut: annotated genes only; a copy the annotation lacks is not seen (align the seeds to the genome for those)."""
import sys, os, re, gzip, pickle, subprocess, collections
COVER, MINALN, MINCOL, LEAD = 0.5, 500, 300, 2

def attr(s, k):
    m = re.search(r'(?:^|;)' + k + r'=([^;]+)', s); return m.group(1) if m else ''

def genes_of(gff):                                              # gene id -> {symbol, desc, contig, strand, tx: {id: [(s0, e)]}}
    par, G, ex = {}, {}, []
    for l in (gzip.open(gff, 'rt') if gff.endswith('.gz') else open(gff)):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9: continue
        i, p = attr(f[8], 'ID'), attr(f[8], 'Parent')
        if f[2] == 'exon': ex.append((p, f[0], f[6], int(f[3]) - 1, int(f[4])))
        elif not p and i: G[i] = {'symbol': attr(f[8], 'gene') or i, 'desc': attr(f[8], 'description'), 'contig': f[0], 'strand': f[6], 'tx': collections.defaultdict(list)}
        elif i and p: par[i] = p
    for p, c, st, s, e in ex:
        g = par.get(p, p)                                       # an exon may hang on the gene itself (RefSeq pseudogenes)
        if g in G and G[g]['contig'] == c: G[g]['tx'][p].append((s, e))
    return {g: v for g, v in G.items() if v['tx']}

def introns(ex):
    ex = sorted(ex); return {(a[1], b[0]) for a, b in zip(ex, ex[1:])}

def prep(sp, out):                                              # -> {tag: genes}; writes the longest transcript of every gene
    pk, fa = os.path.join(out, 'genes.pkl'), os.path.join(out, 'tx.fa')
    if os.path.exists(pk) and os.path.exists(fa): return pickle.load(open(pk, 'rb'))
    import pysam
    comp = str.maketrans('ACGTN', 'TGCAN'); A = {}
    with open(fa + '.tmp', 'w') as f:
        for tag, genome, gff, *_ in sp:
            A[tag] = genes_of(gff); F = pysam.FastaFile(genome)
            for g, v in A[tag].items():
                v['tx'] = dict(v['tx']); t = max(v['tx'], key=lambda t: sum(e - s for s, e in v['tx'][t]))
                seq = ''.join(F.fetch(v['contig'], s, e) for s, e in sorted(v['tx'][t])).upper()
                f.write(f'>{tag}|{g}\n{seq if v["strand"] != "-" else seq.translate(comp)[::-1]}\n')
    os.replace(fa + '.tmp', fa); pickle.dump(A, open(pk, 'wb')); return A

def fasta(path):
    S, n = {}, None
    for l in open(path):
        if l[0] == '>': n = l[1:].split()[0]; S[n] = []
        else: S[n].append(l.strip())
    return {k: ''.join(v).upper() for k, v in S.items()}

def distances(paf):                                             # pairwise PAF -> {(a, b): (differences, columns)} of the longest alignment
    D = {}
    for l in open(paf):
        c = l.rstrip('\n').split('\t'); n = int(c[9]); de = next((float(x[5:]) for x in c[12:] if x.startswith('de:f:')), None)
        if c[0] != c[5] and de is not None and n >= MINCOL and n > D.get((c[0], c[5]), (0, 0))[1]: D[c[0], c[5]] = D[c[5], c[0]] = (de * n, n)
    return D

def classify(names, D):                                         # names 'TAG|gene' -> {name: (class, older_than, nearest same, {X: nearest})}
    sp = lambda n: n.split('|')[0]; tags = sorted({sp(n) for n in names}); R = {}
    for c in names:
        near = {}                                               # species -> (rate, columns, name) of the nearest copy
        for o in names:
            if o != c and (c, o) in D:
                d, n = D[c, o]
                if sp(o) not in near or d / n < near[sp(o)][0]: near[sp(o)] = (d / n, n, o)
        same, others = near.get(sp(c)), {x: near[x] for x in tags if x != sp(c) and x in near}
        if not any(sp(o) == sp(c) for o in names if o != c): cls, old = 'single', []
        elif same is None: cls, old = 'unresolved', []
        else:
            lead = {x: (v[0] - same[0]) * min(v[1], same[1]) for x, v in others.items()}   # > 0: the same-species copy is nearer
            old = [x for x in others if lead[x] <= -LEAD]
            cls = 'shared' if old else 'specific' if others and all(v >= LEAD for v in lead.values()) else 'unresolved'
        R[c] = (cls, old, same, others)
    return R

def expressed(sp, A):                                           # {(tag, gene): assembled transcripts sharing an intron}; needs the 4th column
    N = {}
    for tag, _, _, *asm in sp:
        if not asm or not asm[0]: continue
        T = collections.defaultdict(list)
        for l in open(asm[0]):
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon': T[f[0], f[6], re.search(r'transcript_id "([^"]+)"', f[8]).group(1)].append((int(f[3]) - 1, int(f[4])))
        I, S = collections.defaultdict(set), collections.defaultdict(list)
        for (c, st, t), ex in T.items():
            for i in introns(ex): I[c, st, i].add(t)
            if len(ex) == 1: S[c, st].append((ex[0][0], ex[0][1], t))
        for g, v in A[tag].items():
            hit = set().union(*[I.get((v['contig'], v['strand'], i), set()) for ex in v['tx'].values() for i in introns(ex)] or [set()])
            if all(len(ex) == 1 for ex in v['tx'].values()):
                a, b = min(s for ex in v['tx'].values() for s, _ in ex), max(e for ex in v['tx'].values() for _, e in ex)
                hit |= {t for s, e, t in S[v['contig'], v['strand']] if min(e, b) - max(s, a) >= (b - a) / 2}
            N[tag, g] = len(hit)
    return N

PAIRS = ['minimap2', '-c', '-x', 'asm20', '-X', '-N', '5000', '-p', '0']   # every pair once, no cut on weaker hits

def sh(cmd, out):
    r = subprocess.run(cmd, stdout=open(out, 'w'), stderr=subprocess.PIPE, text=True)
    if r.returncode: sys.exit(f'{cmd[0]} failed: {r.stderr[-400:]}')

def main(species, families, out):
    sp = [(l.rstrip('\n').split('\t') + [''])[:4] for l in open(species) if l.strip() and not l.startswith('#')]
    os.makedirs(out, exist_ok=True); A = prep(sp, out); N = expressed(sp, A); TX = fasta(os.path.join(out, 'tx.fa'))
    tags = [x[0] for x in sp]; rows = []
    for l in open(families):
        if not l.strip() or l.startswith('#'): continue
        fam, seed, rx = l.rstrip('\n').split('\t'); d = os.path.join(out, fam); os.makedirs(d, exist_ok=True); p = lambda x: os.path.join(d, x)
        seeds = [f'{seed}|{g}' for g, v in A[seed].items() if re.search(rx, v['symbol']) or re.search(rx, v['desc'])]
        if not seeds: print(f'{fam}: no seed gene matches'); continue
        open(p('seeds.fa'), 'w').write(''.join(f'>{s}\n{TX[s]}\n' for s in seeds))
        if not os.path.exists(p('hits.paf')):
            sh(['minimap2', '-c', '-x', 'asm20', '-N', '50', '-t', str(os.cpu_count() or 4), p('seeds.fa'), os.path.join(out, 'tx.fa')], p('hits.paf.tmp')); os.replace(p('hits.paf.tmp'), p('hits.paf'))
        mem = set(seeds)
        for h in open(p('hits.paf')):
            c = h.split('\t'); aln = int(c[3]) - int(c[2])
            if aln >= MINALN and aln >= COVER * min(int(c[1]), int(c[6])): mem.add(c[0])
        mem = sorted(mem); open(p('members.fa'), 'w').write(''.join(f'>{m}\n{TX[m]}\n' for m in mem))
        if len(mem) < 2: print(f'{fam}: one member'); continue
        sh(PAIRS + ['-t', str(os.cpu_count() or 4), p('members.fa'), p('members.fa')], p('pairs.paf'))
        R = classify(mem, distances(p('pairs.paf')))
        with open(p('copies.tsv'), 'w') as f:
            f.write('family\tspecies\tgene\tsymbol\tcontig\tstart\tstrand\tseed\tclass\tolder_than_split_from\tnearest_same\trate_same\t' + '\t'.join('rate_' + t for t in tags) + '\tasm_tx\n')
            for m in mem:
                tag, g = m.split('|'); v = A[tag][g]; cls, old, same, oth = R[m]
                f.write('\t'.join([fam, tag, g, v['symbol'], v['contig'], str(min(s for ex in v['tx'].values() for s, _ in ex) + 1), v['strand'], str(int(m in seeds)), cls, ','.join(old) or '.',
                                   same[2] if same else '.', f'{same[0]:.4f}' if same else '.'] + [f'{oth[t][0]:.4f}' if t in oth else '.' for t in tags] + [str(N.get((tag, g), '.'))]) + '\n')
                rows.append((fam, tag, cls, N.get((tag, g))))
        print(fam, len(seeds), 'seeds', len(mem), 'members', dict(collections.Counter(m.split('|')[0] for m in mem)), flush=True)
    with open(os.path.join(out, 'summary.tsv'), 'w') as f:
        f.write('family\tspecies\tclass\tcopies\twith_asm_tx\n')
        for (fam, tag, cls), v in sorted(collections.Counter((r[0], r[1], r[2]) for r in rows).items()):
            f.write(f'{fam}\t{tag}\t{cls}\t{v}\t{sum(1 for r in rows if r[:3] == (fam, tag, cls) and r[3])}\n')

def selftest():
    import random, tempfile
    random.seed(3); mut = lambda s, k: ''.join(random.choice('ACGT') if random.random() < k else c for c in s)
    anc = ''.join(random.choice('ACGT') for _ in range(2000)); a1, a2 = mut(anc, .05), mut(anc, .05)   # old duplication
    S = {'X|a1': mut(a1, .01), 'X|a2': mut(a2, .01), 'Y|a1': mut(a1, .01), 'Y|a2': mut(a2, .01), 'Z|a': mut(anc, .08)}
    S['X|a1b'] = mut(S['X|a1'], .004)                           # young duplication in X
    with tempfile.TemporaryDirectory() as d:
        open(d + '/m.fa', 'w').write(''.join(f'>{k}\n{v[:len(v) - 30 * i]}\n' for i, (k, v) in enumerate(S.items()))); sh(PAIRS + [d + '/m.fa', d + '/m.fa'], d + '/a.paf')
        R = classify(sorted(S), distances(d + '/a.paf'))
    got = {k: (v[0], v[1]) for k, v in R.items()}
    assert got == {'X|a1': ('specific', []), 'X|a1b': ('specific', []), 'X|a2': ('shared', ['Y']), 'Y|a1': ('shared', ['X']), 'Y|a2': ('shared', ['X']), 'Z|a': ('single', [])}, got
    assert introns([(0, 10), (50, 60), (20, 30)]) == {(10, 20), (30, 50)}
    print('selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    elif len(sys.argv) == 4: main(*sys.argv[1:])
    else: sys.exit(__doc__)
