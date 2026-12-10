#!/usr/bin/env python3
"""Register 2274: a sample's OWN gene families as graphs of loci, with and without codon links. The loci are the units
of the pipeline's gene-family table (multi-copy family or protein family), the transcripts are the sample's assembled
transcripts; gene names are used only afterwards, as the truth.

    sample_graphs.py panel UNION.copies.tsv STAGE.fam.copies.tsv ASSEMBLY.gtf ANNOTATION.gff HGNC.txt OUT_DIR [SEEN_GENES.txt]
    sample_graphs.py build GENOME.fa ASSEMBLY.gtf OUT_DIR BATCH ARM      ARM = dna | links | unaligned (pixi `graph` env, minimap2, samtools, parasail)
    sample_graphs.py score HGNC.txt PARALOGS.tsv OUT_DIR
    sample_graphs.py use ARM OUT_DIR...                                  (register 2277)
    sample_graphs.py --selftest

panel: a unit is eligible when its exons span at most 100 kb and an assembled transcript on its strand overlaps its
exons, lies inside the locus (exons +- 2 kb) and has at least two introns. Families of the union table with 3-12
eligible units, at least one of them outside every multi-copy (stage) locus, in md5 order of their member list, 60
families; no family with a gene of SEEN_GENES (a line `chrom start end` there is a region: no family with a unit on it). Per member one control unit from the families of one (intron count within
1, span within 1.5 x). Five families + controls = one batch = one graph. A unit's name = the curated protein-coding gene
(annotation, same strand) with the most exon bases on the unit's exons; units without one take no part in the claims.
build: `gene_graph.build` on the batch's loci; ARM links sets PAN_CODON_LINKS=1 (proteins = open reading frames of the
assembled transcripts), ARM unaligned sets PAN_CODON_LINKS=unaligned (register 2275: only pairs without a DNA alignment). Per ordered pair: junctions of a that b uses (graph_compare, by position).
score: joined = a junction in common in either direction. same = the two names share an HGNC gene group; unrelated = no
shared group, different name stem, not Ensembl paralogs; pairs with one name twice are left out.
use: per spliced locus its nearest locus = the other spliced locus sharing most graph bases (none when it shares no
base with any); of the locus's junctions, those carried to the nearest (by position) and those the nearest uses.
Split by the locus's tier, by whether the nearest is of its pipeline family, and by coding (the intron lies inside the
locus's longest open reading frame) against non-coding."""
import sys, os, csv, collections, bisect, shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import graph_names as N
PAD = 2000; ARMS = ('dna', 'links', 'unaligned')

def units(path):                                                # -> [(family, chrom, strand, exons 0-based)]
    U = []
    for r in csv.DictReader(open(path), delimiter='\t'):
        ex = sorted((int(a) - 1, int(b)) for a, b in (x.split('-') for x in r['exons'].split(',')))
        U.append((r['family_id'], r['chrom'], r['strand'], ex))
    return U

class Index:                                                    # intervals per (chrom, strand): which overlap a span
    def __init__(self, items):                                  # items: (chrom, strand, start, end, value)
        self.by = collections.defaultdict(list)
        for c, s, a, b, v in items: self.by[c, s].append((a, b, v))
        self.far = {}
        for k in self.by: self.by[k].sort(key=lambda x: x[:2]); self.far[k] = max(b - a for a, b, _ in self.by[k])
        self.keys = {k: [x[0] for x in v] for k, v in self.by.items()}
    def hits(self, c, s, a, b):
        L = self.by.get((c, s), ())
        if not L: return []
        i = bisect.bisect_left(self.keys[c, s], a - self.far[c, s])
        out = []
        while i < len(L) and L[i][0] < b:
            if L[i][1] > a: out.append(L[i])
            i += 1
        return out

def ovl(ex, a, b): return sum(max(0, min(e, b) - max(s, a)) for s, e in ex)

def transcripts(asm_idx, c, strand, ex):                        # assembled transcripts of a unit: {id: exons}, on its exons and inside its locus
    a, b = ex[0][0] - PAD, ex[-1][1] + PAD
    return {t: x for s, e, (t, x) in asm_idx.hits(c, strand, ex[0][0], ex[-1][1]) if s >= a and e <= b and any(ovl(ex, p, q) for p, q in x)}

def assembly(gtf):
    import gene_graph
    T = collections.defaultdict(list)
    for c, rows in gene_graph.assembled(gtf).items():
        for strand, s, e, t in rows: T[c, strand, t].append((s, e))
    return Index((c, strand, min(x)[0], max(e for _, e in x), (t, sorted(x))) for (c, strand, t), x in T.items())

def panel(union, stage, gtf, gff, hg, out, seen=None, n_fam=60, per_batch=5):
    U = units(union); asm = assembly(gtf); H = N.hgnc(hg)
    st = Index((r['chrom'], r['strand'], int(r['locus_start']), int(r['locus_end']), r['family_id']) for r in csv.DictReader(open(stage), delimiter='\t'))
    A = N.annotation(gff); gi = Index((c, s, min(a for ex in v['tx'].values() for a, _ in ex), max(b for ex in v['tx'].values() for _, b in ex), g)
                                      for g, v in A.items() if len(v['where']) == 1 and g in H and H[g][1] for c, s in v['where'])
    lines = [l.split() for l in open(seen)] if seen else []; seen = {l[0] for l in lines if len(l) == 1}; R = []
    reg = Index((l[0], st, int(l[1]), int(l[2]), 1) for l in lines if len(l) == 3 for st in '+-')
    for i, (f, c, s, ex) in enumerate(U):
        span = ex[-1][1] - ex[0][0]; T = transcripts(asm, c, s, ex) if span <= N.MAXSPAN else {}
        intr = max((len(x) - 1 for x in T.values()), default=0)
        cand = {g: sum(ovl(ex, p, q) for p, q in {y for x in A[g]['tx'].values() for y in x}) for _, _, g in gi.hits(c, s, ex[0][0], ex[-1][1])}
        name = max(cand, key=lambda g: (cand[g], g)) if cand and max(cand.values()) > 0 else ''
        R.append(dict(i=i, fam=f, chrom=c, strand=s, start=ex[0][0], end=ex[-1][1], span=span, introns=intr, ok=intr >= 2,
                      tier='stage' if st.hits(c, s, ex[0][0], ex[-1][1]) else 'protein', name=name))
    fam = collections.defaultdict(list)
    for r in R: fam[r['fam']].append(r)
    key = lambda m: N.md5(','.join(sorted(f"{r['chrom']}:{r['start']}" for r in m)))
    good = [m for m in fam.values() if len(m) >= 3 and 3 <= sum(r['ok'] for r in m) <= 12 and any(r['ok'] and r['tier'] == 'protein' for r in m) and not any(r['name'] in seen for r in m if r['name'])
            and not any(reg.hits(r['chrom'], r['strand'], r['start'], r['end']) for r in m)]
    chosen = sorted(good, key=key)[:n_fam]
    pool = sorted((m[0] for m in fam.values() if len(m) == 1 and m[0]['ok'] and m[0]['name'] not in seen), key=lambda r: N.md5(f"{r['chrom']}:{r['start']}")); taken = set()
    def control(g):
        for c in pool:
            if c['i'] not in taken and abs(c['introns'] - g['introns']) <= 1 and max(c['span'], g['span']) <= 1.5 * min(c['span'], g['span']): taken.add(c['i']); return c
    os.makedirs(out, exist_ok=True); shutil.copyfile(union, os.path.join(out, 'union.copies.tsv'))   # build reads the units from the copy
    with open(os.path.join(out, 'panel.tsv'), 'w') as w:
        w.write('batch\tunit\tchrom\tstrand\tstart\tend\tfamily\ttier\tname\n'); n = collections.Counter()
        for k, m in enumerate(chosen):
            b = f'b{k // per_batch + 1:02d}'; mem = [r for r in m if r['ok']]
            for r, tier in [(r, r['tier']) for r in mem] + [(c, 'control') for g in mem for c in [control(g)] if c]:
                fid = r['fam'] if tier != 'control' else 'control'
                w.write(f"{b}\tu{r['i']}\t{r['chrom']}\t{r['strand']}\t{r['start']}\t{r['end']}\t{fid}\t{tier}\t{r['name']}\n"); n[tier] += 1; n['named'] += bool(r['name'])
    print(f"{len(chosen)} families of {len(good)} eligible ({len(fam)} in the table); units: {dict(n)}")

def build(genome, gtf, out, batch, arm):
    import gene_graph, graph_compare
    if arm not in ARMS: sys.exit('ARM: dna, links or unaligned')
    U = [r for r in csv.DictReader(open(os.path.join(out, 'panel.tsv')), delimiter='\t') if r['batch'] == batch]; asm = assembly(gtf); loci = {}
    allu = {'u%d' % i: x for i, x in enumerate(units(os.path.join(out, 'union.copies.tsv')))}
    for r in U:
        _, c, s, ex = allu[r['unit']]; T = transcripts(asm, c, s, ex)
        mine = {c: [(s, p, q, t) for t, x in T.items() for p, q in x]}
        loci['HSA.' + r['unit']] = gene_graph.locus(genome, [(c, s, p, q, 'unit') for p, q in ex], mine)
    os.environ['PAN_CODON_LINKS'] = {'dna': '0', 'links': '1', 'unaligned': 'unaligned'}[arm]
    d = os.path.join(out, arm, batch); s = gene_graph.build(d, loci); print(batch, arm, s, flush=True)
    G = graph_compare.Graph(d)
    with open(os.path.join(d, 'pairs.tsv.tmp'), 'w') as f:
        f.write('a\tb\tshared_bases\tjunctions_a\tgraph_shared\n')
        for a, b, sh, nj, carried, uses, *_ in graph_compare.g2g(G): f.write(f'{a[4:]}\t{b[4:]}\t{sh}\t{nj}\t{uses}\n')
    os.replace(os.path.join(d, 'pairs.tsv.tmp'), os.path.join(d, 'pairs.tsv'))

def score(hg, par, out):
    H = N.hgnc(hg); PAR = N.paralogs(par, H); P = {(r['batch'], r['unit']): r for r in csv.DictReader(open(os.path.join(out, 'panel.tsv')), delimiter='\t')}
    F = lambda a, b: f'{a} of {b} ({a / b:.3f})' if b else '0 of 0'; J, REL = {}, {}; B = sorted({k[0] for k in P})
    def truth(x, y):
        a, b = x['name'], y['name']
        if not a or not b or a == b: return None
        return 'same' if H[a][0] & H[b][0] else 'unrelated' if N.stem(a) != N.stem(b) and frozenset((a, b)) not in PAR else 'other'
    pairs = [(b, frozenset((x, y))) for b in B for x in sorted(u for bb, u in P if bb == b) for y in sorted(u for bb, u in P if bb == b) if x < y]
    T = {k: truth(*(P[k[0], u] for u in sorted(k[1]))) for k in pairs}
    fam = {k: len({P[k[0], u]['family'] for u in k[1]}) == 1 and all(P[k[0], u]['tier'] != 'control' for u in k[1]) for k in pairs}
    for arm in ARMS:
        if not os.path.isdir(os.path.join(out, arm)): continue
        j = J[arm] = set(); built = 0; links = 0
        for b in B:
            p = os.path.join(out, arm, b, 'pairs.tsv')
            if not os.path.exists(p): print(f'{arm} {b}: NOT BUILT'); continue
            built += 1; links += len({frozenset((c[0], c[5])) for c in (l.split('\t') for l in open(os.path.join(out, arm, b, 'loci.paf'))) if len(c) == 13 and c[9] == c[10] and c[11] == '60'}) if arm != 'dna' else 0
            for r in csv.DictReader(open(p), delimiter='\t'):
                if int(r['graph_shared']): j.add((b, frozenset((r['a'], r['b']))))
        named = [k for k in j if T[k]]
        print(f'\n== {arm}: {built} graphs, {len(P)} loci; protein links {links}; pairs sharing a junction {len(j)}, with two names {len(named)}')
        print(f"   in one HGNC group: {F(sum(T[k] == 'same' for k in named), len(named))}; same group, stem or paralog {F(sum(T[k] != 'unrelated' for k in named), len(named))}")
        un = [k for k in pairs if T[k] == 'unrelated']; print(f'   unrelated pairs sharing a junction: {F(sum(k in j for k in un), len(un))}')
        ctl = [k for k in pairs if any(P[k[0], u]['tier'] == 'control' for u in k[1])]; print(f'   pairs with a control unit sharing a junction: {F(sum(k in j for k in ctl), len(ctl))}')
        print(f"   pairs of one pipeline family sharing a junction: {F(sum(k in j for k in pairs if fam[k]), sum(fam.values()))}; joined pairs NOT of one pipeline family {sum(not fam[k] for k in j)}")
        REL[arm] = {(k[0], u) for k in j if fam[k] for u in k[1] if P[k[0], u]['tier'] == 'protein'}
        print(f"   protein-tier-only units sharing a junction with a member of their family: {F(len(REL[arm]), sum(r['tier'] == 'protein' for r in P.values()))}")
    for arm in ARMS[1:]:
        if arm not in J or 'dna' not in J: continue
        print(f"\n{arm} against dna: protein-tier-only relatives that GAIN a shared junction {len(REL[arm] - REL['dna'])}; lose one {len(REL['dna'] - REL[arm])}; pairs lost {len(J['dna'] - J[arm])}, gained {len(J[arm] - J['dna'])}")
        for k in sorted(J[arm] - J['dna'], key=str)[:400]:
            x, y = (P[k[0], u] for u in sorted(k[1])); print('gained', arm, k[0], x['unit'], x['tier'], x['name'] or '-', y['unit'], y['tier'], y['name'] or '-', sep='\t')

def use(arm, outs):
    import graph_compare as C
    tot = collections.Counter()
    for out in outs:
        P = {(r['batch'], r['unit']): r for r in csv.DictReader(open(os.path.join(out, 'panel.tsv')), delimiter='\t')}
        for b in sorted({k[0] for k in P}):
            d = os.path.join(out, arm, b); G = C.Graph(d); T = C.gtf_tx(os.path.join(d, 'tx.gtf')); inv = collections.defaultdict(dict)
            for (t, i), k in G.key.items(): inv[t].setdefault(k, i)
            for a in G.spliced:
                r = P[b, a[4:]]; n = G.nearest(a); tier = r['tier']
                if not n or not G.share(a, n): tot[(tier,), 'loci without a neighbour'] += 1; continue
                rn = P[b, n[4:]]; rel = 'nearest in its family' if r['family'] == rn['family'] and tier != 'control' else 'nearest outside its family'
                w = N.orf_protein(G.seq[a], T.get(a, {}))[2]; tot[(tier,), 'loci'] += 1; tot[(tier, rel), 'loci'] += 1
                for e in G.junc[a]:
                    i = inv[a][e]; c = bool(G.carry_all(e, n)); u = c and e in G.junc[n]
                    for k in ((tier,), (tier, rel), (tier, 'coding' if w and w[0] <= i[0] and i[1] <= w[-1] + 1 else 'non-coding')):
                        tot[k, 'junctions'] += 1; tot[k, 'carried'] += c; tot[k, 'used'] += u
    print('tier\tsplit\tloci\tjunctions\tcarried\tused\tused / carried')
    for k in sorted({k for k, _ in tot}):
        print(k[0], k[1] if len(k) > 1 else 'all', tot[k, 'loci'] or '', tot[k, 'junctions'], tot[k, 'carried'], tot[k, 'used'], f"{tot[k, 'used'] / tot[k, 'carried']:.3f}" if tot[k, 'carried'] else 'NA', sep='\t')
    for t in ('protein', 'stage', 'control'): print(f"{t}: loci without a neighbour {tot[(t,), 'loci without a neighbour']}")

def selftest():
    I = Index([('c', '+', 10, 20, 'a'), ('c', '+', 15, 300, 'b'), ('c', '-', 12, 18, 'x'), ('c', '+', 400, 410, 'd')])
    assert [v for _, _, v in I.hits('c', '+', 18, 30)] == ['a', 'b'] and I.hits('c', '+', 300, 400) == [] and [v for _, _, v in I.hits('c', '+', 405, 406)] == ['d']
    assert ovl([(0, 10), (20, 30)], 5, 25) == 10
    asm = Index([('c', '+', 100, 400, ('t1', [(100, 150), (200, 250), (350, 400)])), ('c', '+', 100, 9000, ('long', [(100, 150), (8900, 9000)])), ('c', '+', 2300, 2350, ('off', [(2300, 2350)]))])
    assert list(transcripts(asm, 'c', '+', [(120, 140), (360, 380)])) == ['t1']               # inside the locus and on its exons
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif len(a) in (7, 8) and a[0] == 'panel': panel(*a[1:])
    elif len(a) == 6 and a[0] == 'build': build(*a[1:])
    elif len(a) == 4 and a[0] == 'score': score(*a[1:])
    elif len(a) >= 3 and a[0] == 'use' and a[1] in ARMS: use(a[1], a[2:])
    else: sys.exit(__doc__)
