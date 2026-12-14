#!/usr/bin/env python3
"""Rows 2284 / 2285: what the family layers find when every gene is expressed (docs/PREREG_ceiling_expression_2026-12-10.md).

    ceiling.py assembly REFSEQ.gtf OUT.gtf DEPTH             level A: curated transcripts (NM_, NR_) as an assembly
    ceiling.py reads ASSEMBLY.gtf GENOME.fa OUT.fq DEPTH SEED   level B: DEPTH reads from every transcript (plant.py's read model)
    ceiling.py bars NAME=FAMILIES.gtf,HITS.tsv,PAIRSCORE.txt ...   first NAME = level A, last = the real sample (env as pairscore.py)
    ceiling.py causes A.gtf PF_PREFIX HITS.tsv                every truth pair missed at level A, by cause
    ceiling.py largest UNION.copies.tsv
    ceiling.py copies A.fam.copies.tsv A.gtf B.gtf B.bam      level B: copies of multi-copy families, and their tied reads
    ceiling.py --selftest

assembly: a locus (gene_id) = same-strand transcripts joined through overlapping exons; no gene name or gene id of the
annotation is written. Every transcript gets reads = cov = DEPTH.
reads: name TRANSCRIPT.k, so the origin of every read is known; sample = reference (no private variants).
causes, first that applies: no open frame of 100 amino acids (a gene has no transcript with a protein unit), other: open
frame inside repeats, other: the locus's protein is a neighbour's, under the score floor (no alignment at the floor),
similar positions under 50 %, single exon (a gene with only single-exon transcripts), other: cover under 35 %, other:
linked by the rule and apart after clustering."""
import sys, os, re, csv, collections, bisect
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'copies_families'))


def read_gtf(path, keep=None):                                  # -> {tid: [chrom, strand, [(s, e) 1-based closed], gene_id]}
    T = {}
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if keep and not keep(t): continue
        g = re.search(r'gene_id "([^"]+)"', f[8])
        T.setdefault(t, [f[0], f[6], [], g.group(1) if g else t])[2].append((int(f[3]), int(f[4])))
    for v in T.values(): v[2].sort()
    return T


def loci(T):                                                    # {tid: locus number}: same strand, exons overlap, single linkage
    p = {t: t for t in T}
    def find(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    by = collections.defaultdict(list)
    for t, (c, s, ex, _) in T.items():
        for a, b in ex: by[(c, s)].append((a, b, t))
    for v in by.values():
        v.sort(); end, cur = -1, None
        for a, b, t in v:
            if a <= end: p[find(t)] = find(cur)
            else: cur = t
            end = max(end, b)
    ids = {}
    return {t: ids.setdefault(find(t), len(ids)) for t in sorted(T)}


def chain(ex): return tuple((a[1], b[0]) for a, b in zip(ex, ex[1:]))


class Index:                                                    # exon intervals per (chrom, strand) -> exon bases shared with a set of exons
    def __init__(self): self.d = collections.defaultdict(list); self.ready = False
    def add(self, c, s, ex, key):
        for a, b in ex: self.d[(c, s)].append((a, b, key))
    def share(self, c, s, ex):                                  # {key: shared bases}
        if not self.ready:
            self.st = {}
            for k, v in self.d.items(): v.sort(); self.st[k] = ([x[0] for x in v], max(x[1] - x[0] for x in v) + 1)
            self.ready = True
        out = collections.Counter(); v = self.d.get((c, s))
        if not v: return out
        st, m = self.st[(c, s)]
        for a, b in ex:
            i = bisect.bisect_left(st, a - m)
            while i < len(v) and v[i][0] <= b:
                o = min(b, v[i][1]) - max(a, v[i][0]) + 1
                if o > 0: out[v[i][2]] += o
                i += 1
        return out


def cause(own_a, own_b, best, single):
    """own_x: 'protein' | 'none' | 'masked' | 'neighbour'; best = (percent similar, aligned length, len a, len b) or None."""
    for w, name in (('none', 'no open frame of 100 amino acids'), ('masked', 'other: open frame inside repeats'), ('neighbour', "other: the locus's protein is a neighbour's")):
        if w in (own_a, own_b): return name
    if best is None: return 'under the score floor'
    if best[0] < 50: return 'similar positions under 50 %'
    if single: return 'single exon'
    return 'other: cover under 35 %' if best[1] / max(best[2], best[3]) < 0.35 else 'other: linked by the rule, apart after clustering'


def tie_bin(n, tied): return 'no read' if not n else 'no tied read' if not tied else 'under half tied' if 2 * tied < n else 'half or more tied'


def cmd_assembly(src, out, depth):
    T = read_gtf(src, lambda t: t.startswith(('rna-NM_', 'rna-NR_', 'NM_', 'NR_'))); L = loci(T)
    with open(out + '.tmp', 'w') as o:
        for t in sorted(T, key=lambda t: (T[t][0], T[t][2][0][0], t)):
            c, s, ex, _ = T[t]; a = f'gene_id "CL_{L[t]}"; transcript_id "{t}";'
            o.write(f'{c}\tcurated\ttranscript\t{ex[0][0]}\t{ex[-1][1]}\t.\t{s}\t.\t{a} reads "{depth}"; cov "{depth}.0"; TPM "1.0";\n')
            for i, (x, y) in enumerate(ex): o.write(f'{c}\tcurated\texon\t{x}\t{y}\t.\t{s}\t.\t{a} exon_number "{i + 1}";\n')
    os.replace(out + '.tmp', out)
    print(f'assembly: {len(T)} transcripts ({sum(t.split("-")[-1].startswith("NM_") for t in T)} NM_), {len(set(L.values()))} loci, '
          f'{sum(len(v[2]) == 1 for v in T.values())} single-exon transcripts -> {out}')


def cmd_reads(gtf, fa, out, depth, seed):
    import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
    import random, plant
    T = read_gtf(gtf); G = plant.Fai(fa); rng = random.Random(seed); n = 0
    with open(out + '.tmp', 'w') as o:
        for t in sorted(T):
            c, s, ex, _ = T[t]; q = ''.join(G.fetch(c, a - 1, b) for a, b in ex).upper()
            if s == '-': q = q.translate(plant.COMP)[::-1]
            for k in range(depth):
                r = plant.mutate(q, rng, 0.001, 0.002, 0.002, 0.7, 20)   # plant.py's defaults: substitutions, insertions, deletions, share full length, ragged ends
                o.write(f'@{t}.{k}\n{r}\n+\n{"I" * len(r)}\n'); n += 1
    os.replace(out + '.tmp', out); print(f'reads: {n} reads from {len(T)} transcripts, depth {depth}, seed {seed} -> {out}')


def cmd_bars(specs):
    import famtruth as F
    G = F.genes_from_argv([], 'human'); idx = F.exon_index(G); P = F.need(F.PARALOGS, 'DENOVO_PARALOGS')
    U = {tuple(sorted(p)) for p in F.truth_pairs(G, P, F.levels('eutheria'))[0]}
    prim = {tuple(sorted(p)) for p in F.truth_pairs(G, P, F.levels('primates'))[0]}
    R = collections.OrderedDict()
    for s in specs:
        name, rest = s.split('=', 1); gtf, hits, txt = rest.split(',')
        ex = F.expressed_from_gtf(gtf, idx); H = {tuple(sorted(l.split('\t')[:2])) for l in open(hits) if l.strip()}
        row = [l.split('\t') for l in open(txt) if '\t' in l and not l.startswith('run')][-1]
        R[name] = (ex, H, {p for p in U if p[0] in ex and p[1] in ex}, int(row[1]), int(row[4]) - int(row[5]))
    def rec(h, t): return f'{len(h & t)} of {len(t)} ({len(h & t) / max(1, len(t)):.3f})'
    print(f'truth pairs up to Eutheria among all protein-coding genes: {len(U)}; duplicated within primates {len(U & prim)}, before {len(U - prim)}')
    print('level\tgenes with a transcript\trecall, own expressed genes\t... within primates\t... before primates\trecall, all genes\tpredicted pairs\tunrelated false\tshare unrelated')
    for n, (ex, H, T, pred, unrel) in R.items():
        print(f'{n}\t{len(ex)}\t{rec(H, T)}\t{rec(H, T & prim)}\t{rec(H, T - prim)}\t{rec(H, U)}\t{pred}\t{unrel}\t{unrel / max(1, pred):.4f}')
    names = list(R); A = R[names[0]]; S = R[names[-1]]
    def ok(b): return 'HOLDS' if b else 'FAILS'
    r1 = len(A[1] & A[2]) / len(A[2]); t2 = A[2] & prim; r2 = len(A[1] & t2) / max(1, len(t2))
    print(f'E1 level A recall {r1:.3f} (bar 0.90): {ok(r1 >= 0.90)}'); print(f'E2 level A recall within primates {r2:.3f} (bar 0.95): {ok(r2 >= 0.95)}')
    gap = U - S[1]; unexp = {p for p in gap if p[0] not in S[0] or p[1] not in S[0]}; r3 = len(unexp & A[1]) / max(1, len(unexp))
    print(f'{names[-1]}: {len(S[1] & U)} of {len(U)} pairs found; of the {len(gap)} not found, {len(unexp)} have a gene without a transcript ({len(unexp) / max(1, len(gap)):.3f}), {len(gap) - len(unexp)} have both genes expressed')
    print(f'E3 of those {len(unexp)} pairs, found at level A {len(unexp & A[1])} ({r3:.3f}; bar 0.90): {ok(r3 >= 0.90)}')
    print(f'   of the {len(gap) - len(unexp)} missed with both genes expressed, found at level A {len((gap - unexp) & A[1])}')
    for n in names[1:-1]:
        B = R[n]; rb = len(B[1] & A[2]) / len(A[2])
        print(f'E4 {n} recall on level A\'s truth pairs {rb:.3f} against {r1:.3f}: loses {r1 - rb:.3f} (bar 0.05): {ok(r1 - rb <= 0.05)}')
        print(f'   pairs found at level A and not at {n}: {len((A[1] & A[2]) - B[1])}; found at {n} only: {len((B[1] & A[2]) - A[1])}; genes of level A without a transcript at {n}: {len(A[0] - B[0])}')
    sh = S[4] / max(1, S[3])
    for n in names[:-1]: print(f'E5 {n} share of unrelated false pairs {R[n][4] / max(1, R[n][3]):.4f} against {names[-1]} {sh:.4f}: {ok(R[n][4] / max(1, R[n][3]) <= sh)}')


def gene_map(T):                                                # level A transcript -> gene of the truth annotation
    import famtruth as F
    G = F.genes_from_argv([], 'human'); idx = F.exon_index(G)
    return G, idx, {t: F.map_copy(idx, c, s if s in '+-' else '+', sorted((a - 1, b) for a, b in ex)) for t, (c, s, ex, _) in T.items()}


def cmd_causes(gtf, pf, hits):
    import famtruth as F
    T = read_gtf(gtf); G, idx, tg = gene_map(T)
    ex = {g for g in tg.values() if g}; U = {tuple(sorted(p)) for p in F.truth_pairs(G, F.need(F.PARALOGS, 'DENOVO_PARALOGS'), F.levels('eutheria'))[0]}
    prim = {tuple(sorted(p)) for p in F.truth_pairs(G, F.need(F.PARALOGS, 'DENOVO_PARALOGS'), F.levels('primates'))[0]}
    H = {tuple(sorted(l.split('\t')[:2])) for l in open(hits) if l.strip()}
    missed = sorted(p for p in U if p[0] in ex and p[1] in ex and p not in H)
    unit = dict(l.rstrip('\n').split('\t')[:2] for l in open(pf + '.units.tsv'))            # transcript with an open frame -> unit
    rep = {}; aa = {}
    for l in list(open(pf + '.all.tsv'))[1:]:
        f = l.rstrip('\n').split('\t'); rep[f[0]] = f[2]; aa[f[2]] = int(f[3])
    masked = {f[0] for f in (l.split('\t') for l in open(pf + '.masked.tsv')) if float(f[1]) >= 0.5} if os.path.exists(pf + '.masked.tsv') else set()
    by = collections.defaultdict(list)
    for t, g in tg.items():
        if g: by[g].append(t)
    def own(g):                                                 # -> (state, proteins of the gene's own units)
        ts = by[g]; us = {unit[t] for t in ts if t in unit and unit[t] in rep}
        mine = [rep[u] for u in us if tg.get(rep[u]) == g]
        if mine: return 'protein', mine
        if us: return 'neighbour', []
        return ('masked' if any(t in masked for t in ts) else 'none'), []
    need = set(); O = {}
    for p in missed:
        for g in p:
            if g not in O: O[g] = own(g); need.update(O[g][1])
    sw = {}
    for l in open(pf + '.sw.tsv'):
        f = l.split('\t', 3)
        if f[0] in need and f[1] in need: g = l.rstrip('\n').split('\t'); sw[(g[0], g[1])] = (float(g[2]), int(g[3]), int(g[4]), int(g[5]))
    single = {g for g in O if all(len(T[t][2]) == 1 for t in by[g])}
    C = collections.Counter(); S1 = collections.Counter(); PR = collections.Counter(); rows = []
    for a, b in missed:
        c = [sw[(x, y)] for x in O[a][1] for y in O[b][1] if (x, y) in sw]
        best = max(c, key=lambda r: (r[0] >= 50 and r[1] / max(r[2], r[3]) >= 0.35, r[0])) if c else None
        k = cause(O[a][0], O[b][0], best, a in single or b in single); C[k] += 1; S1[k] += a in single or b in single; PR[k] += (a, b) in prim
        rows.append(f"{G[a]['name']}\t{G[b]['name']}\t{'within primates' if (a, b) in prim else 'before'}\t{k}\t{best[0] if best else ''}\n")
    with open(pf + '.missed_pairs.tsv.tmp', 'w') as o: o.write('gene_a\tgene_b\tage\tcause\tpercent_similar\n' + ''.join(rows))
    os.replace(pf + '.missed_pairs.tsv.tmp', pf + '.missed_pairs.tsv')
    print(f'truth pairs among genes with a transcript {sum(1 for p in U if p[0] in ex and p[1] in ex)}, missed {len(missed)} -> {pf}.missed_pairs.tsv')
    print('cause\tpairs\tshare\twith a single-exon gene\tduplicated within primates')
    for k, n in C.most_common(): print(f'{k}\t{n}\t{n / max(1, len(missed)):.3f}\t{S1[k]}\t{PR[k]}')


def cmd_largest(union):
    import famtruth as F
    G = F.genes_from_argv([], 'human'); idx = F.exon_index(G); fam = collections.defaultdict(list)
    for r in csv.DictReader(open(union), delimiter='\t'):     # exons of the tables: 1-based closed
        fam[r['family_id']].append((r['chrom'], r['strand'], sorted((int(a) - 1, int(b)) for a, b in (x.split('-') for x in r['exons'].split(',')))))
    sizes = sorted(map(len, fam.values()), reverse=True); big = max(fam, key=lambda k: len(fam[k]))
    names = collections.Counter(re.sub(r'\d+[A-Z]?\d*$', '', G[g]['name']) for g in (F.map_copy(idx, *u) for u in fam[big]) if g)
    print(f'families {len(fam)}, of two or more loci {sum(s > 1 for s in sizes)}; largest {sizes[:5]} loci; the largest by name stem: {names.most_common(8)}')


def cmd_copies(copies, agtf, bgtf, bam):
    import pysam
    fam = collections.defaultdict(list)
    for r in csv.DictReader(open(copies), delimiter='\t'):
        fam[r['family_id']].append((r['chrom'], r['strand'], sorted((int(a), int(b)) for a, b in (x.split('-') for x in r['exons'].split(',')))))
    C = [(k, i) for k, v in fam.items() if len(v) > 1 for i in range(len(v))]; cx = Index()
    for k, i in C: cx.add(*fam[k][i], (k, i))
    A = read_gtf(agtf); B = read_gtf(bgtf); origin = {}; chains = collections.defaultdict(set)
    for t, (c, s, ex, _) in A.items():                         # a curated transcript belongs to the copy holding most of its exon bases (half or more)
        sh = cx.share(c, s, ex)
        if sh and 2 * max(sh.values()) >= sum(b - a + 1 for a, b in ex):
            k = max(sh, key=sh.get); origin[t] = k
            if len(ex) > 1: chains[k].add((c, s) + chain(ex))
    bx = Index(); bch = set()
    for t, (c, s, ex, g) in B.items():
        bx.add(c, s, ex, g)
        if len(ex) > 1: bch.add((c, s) + chain(ex))
    best = {}
    for k, i in C:
        c, s, ex = fam[k][i]; sh = bx.share(c, s, ex)
        if sh and 2 * max(sh.values()) >= sum(b - a + 1 for a, b in ex): best[(k, i)] = max(sh, key=sh.get)
    used = collections.Counter(best.values())
    rd = collections.defaultdict(list)                          # read -> [(ms, chrom, start, end, strand, primary)]
    for r in pysam.AlignmentFile(bam).fetch(until_eof=True):
        if r.is_unmapped or r.is_supplementary: continue
        t = r.query_name.rsplit('.', 1)[0]
        if t in origin and r.has_tag('ms'): rd[r.query_name].append((r.get_tag('ms'), r.reference_name, r.reference_start + 1, r.reference_end, '-' if r.is_reverse else '+', not r.is_secondary))
    n = collections.Counter(); tied = collections.Counter(); home = collections.Counter()
    def at(k, x):                                               # the record lies on the copy (its exon span, either strand: -uf reads keep the strand)
        c, s, ex = fam[k[0]][k[1]]; return x[1] == c and x[2] <= ex[-1][1] and x[3] >= ex[0][0]
    for q, v in rd.items():
        k = origin[q.rsplit('.', 1)[0]]; m = max(x[0] for x in v); n[k] += 1
        tied[k] += any(x[0] == m and not at(k, x) for x in v); home[k] += any(x[5] and at(k, x) for x in v)
    T = collections.defaultdict(lambda: [0, 0, 0, 0, 0, 0, 0])   # copies, recovered, separate, with curated chain, exact chain, reads, primary at home
    for k in C:
        b = T[tie_bin(n[k], tied[k])]; b[0] += 1; b[1] += k in best; b[2] += k in best and used[best[k]] == 1
        b[3] += bool(chains[k]); b[4] += bool(chains[k] & bch); b[5] += n[k]; b[6] += home[k]
    print(f'multi-copy families at level A: {sum(len(v) > 1 for v in fam.values())}, copies {len(C)}; a tied read = its best score also at a place off its copy')
    print('copies by share of their reads that tie\tcopies\ta level B locus on it\ta locus of its own\twith a spliced curated model\tan exact curated intron chain assembled\treads\tprimary on its own copy')
    for name in ('no tied read', 'under half tied', 'half or more tied', 'no read'):
        b = T[name]; print(f'{name}\t{b[0]}\t{b[1]}\t{b[2]}\t{b[3]}\t{b[4]}\t{b[5]}\t{b[6]} ({b[6] / max(1, b[5]):.3f})')
    t = [sum(T[x][j] for x in T) for j in range(7)]; print(f'all\t' + '\t'.join(map(str, t[:6])) + f'\t{t[6]} ({t[6] / max(1, t[5]):.3f})')


def selftest():
    T = {'a': ['c', '+', [(1, 10), (50, 60)], ''], 'b': ['c', '+', [(55, 70)], ''], 'd': ['c', '-', [(55, 70)], ''], 'e': ['c', '+', [(20, 30)], '']}
    L = loci(T); assert L['a'] == L['b'] and L['a'] != L['d'] and L['e'] != L['a'], L     # an intron holding another gene does not join them
    assert chain([(1, 10), (50, 60), (90, 99)]) == ((10, 50), (60, 90))
    x = Index(); x.add('c', '+', [(1, 10), (50, 60)], 'k'); x.add('c', '+', [(100, 200)], 'm')
    assert x.share('c', '+', [(5, 55)]) == {'k': 12} and not x.share('c', '-', [(5, 55)])
    assert cause('none', 'protein', None, False).startswith('no open frame') and cause('protein', 'masked', None, False) == 'other: open frame inside repeats'
    assert cause('protein', 'protein', None, True) == 'under the score floor' and cause('protein', 'protein', (40, 300, 300, 300), True) == 'similar positions under 50 %'
    assert cause('protein', 'protein', (60, 300, 300, 300), True) == 'single exon' and cause('protein', 'protein', (60, 90, 300, 300), False) == 'other: cover under 35 %'
    assert cause('protein', 'protein', (60, 300, 300, 300), False).endswith('clustering') and cause('neighbour', 'protein', None, False).endswith("neighbour's")
    assert [tie_bin(0, 0), tie_bin(10, 0), tie_bin(10, 4), tie_bin(10, 5)] == ['no read', 'no tied read', 'under half tied', 'half or more tied']
    import random, plant
    r = plant.mutate('ACGT' * 300, random.Random(1), 0.001, 0.002, 0.002, 0.7, 20); assert 500 <= len(r) <= 1210
    print('ceiling selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif len(a) == 4 and a[0] == 'assembly': cmd_assembly(a[1], a[2], int(a[3]))
    elif len(a) == 6 and a[0] == 'reads': cmd_reads(a[1], a[2], a[3], int(a[4]), int(a[5]))
    elif len(a) >= 3 and a[0] == 'bars': cmd_bars(a[1:])
    elif len(a) == 4 and a[0] == 'causes': cmd_causes(*a[1:])
    elif len(a) == 2 and a[0] == 'largest': cmd_largest(a[1])
    elif len(a) == 5 and a[0] == 'copies': cmd_copies(*a[1:])
    else: sys.exit(__doc__)
