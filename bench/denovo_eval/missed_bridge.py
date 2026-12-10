#!/usr/bin/env python3
"""Row 2295: is there anything between the nucleotide stage and the protein tier for a bridge to find?
(docs/PREREG_missed_bridge_2026-12-10.md). A measure, no rule of the pipeline is touched.

    missed_bridge.py table A.gtf TRANSCRIPTS.fa PF_PREFIX UNION.hits.tsv STAGE.copies.tsv UNION.copies.tsv RELATIONS.tsv OUT_PREFIX [GAP_OPEN GAP_EXTEND]
    missed_bridge.py --selftest

TRANSCRIPTS.fa: gffread -w of A.gtf on a genome with repeats hard-masked (N), so a shared Alu is not an alignment.
A gene's sequence = its longest transcript. Alignment = exact local (Smith-Waterman, EDNAFULL, gap 10 / 1), identity =
matches / alignment columns. "Above chance" = score above the 99th percentile of 1,000 random gene pairs that are in
no truth pair and no listed relation. Frame state of a gene (as ceiling.py causes): own = a protein unit of its own
(100 amino acids or more); none = no such unit, the unit is a neighbour's, or the frame lies in repeats.
Groups: truth = truth pairs missed by both tiers; pseudogene = pseudogene and parent in no common family of either table."""
import sys, os, csv, random, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
BINS = ((0.90, '>= 0.90'), (0.80, '0.80-0.90'), (0.70, '0.70-0.80'), (0.60, '0.60-0.70'), (0.0, '< 0.60'))
NONE = 'no alignment above chance'; TARGET = 100


def ident_bin(score, matches, length, cut):
    if score <= cut or not length: return NONE
    return next(n for lo, n in BINS if matches / length >= lo)

def frames(a, b): return {2: 'both own protein', 1: 'one own protein, one none', 0: 'neither'}[(a == 'own') + (b == 'own')]

def is_target(fr, b): return fr == 'one own protein, one none' and b not in ('>= 0.90', '0.80-0.90')    # what a translated search could add

def fasta(path):
    S = {}; n = None
    for l in open(path):
        if l[0] == '>': n = l[1:].split()[0]; S[n] = []
        else: S[n].append(l.strip().upper())
    return {k: ''.join(v) for k, v in S.items()}

def table(gtf, fa, pf, hits, stage, union, relations, out, go=10, ge=1):   # go / ge other than 10 / 1: post hoc (outcome of row 2295)
    import parasail, ceiling as C, famtruth as F
    T = C.read_gtf(gtf); G, idx, tg = C.gene_map(T); S = fasta(fa)
    by = collections.defaultdict(list)
    for t, g in tg.items():
        if g and t in S: by[g].append(t)
    seq = {g: max((S[t] for t in ts), key=len) for g, ts in by.items()}
    unit = dict(l.rstrip('\n').split('\t')[:2] for l in open(pf + '.units.tsv'))
    rep = {f[0]: f[2] for f in (l.rstrip('\n').split('\t') for l in list(open(pf + '.all.tsv'))[1:])}
    def state(g): return 'own' if any(tg.get(rep[unit[t]]) == g for t in by[g] if t in unit and unit[t] in rep) else 'none'
    U = {tuple(sorted(p)) for p in F.truth_pairs(G, F.need(F.PARALOGS, 'DENOVO_PARALOGS'), F.levels('eutheria'))[0]}
    H = {tuple(sorted(l.split('\t')[:2])) for l in open(hits) if l.strip()}
    rel = collections.defaultdict(set)
    for r in csv.DictReader(open(relations), delimiter='\t'): rel[tuple(sorted((r['gene_a'], r['gene_b'])))].add(r['relation'])
    def P(path): return {(x, y) for v in F.load_catalog(path, G, idx)[0].values() for i, x in enumerate(sorted(v)) for y in sorted(v)[i + 1:]}
    joined = P(stage) | P(union)
    groups = {'truth': sorted(p for p in U if p[0] in seq and p[1] in seq and p not in H),
              'pseudogene': sorted(p for p, k in rel.items() if 'pseudogene_of' in k and p[0] in seq and p[1] in seq and p not in joined and p not in U)}
    rnd = random.Random(1); genes = sorted(seq); null = set()
    while len(null) < 1000:
        p = tuple(sorted(rnd.sample(genes, 2)))
        if p not in U and p not in rel: null.add(p)
    def sw(p):
        r = parasail.sw_stats_striped_sat(seq[p[0]], seq[p[1]], int(go), int(ge), parasail.dnafull); return r.score, r.matches, r.length
    ns = sorted(sw(p)[0] for p in sorted(null)); cut = ns[989]
    print(f'chance cut: score {cut} (99th percentile of {len(ns)} random pairs; median {ns[500]}, largest {ns[-1]})')
    cols = [n for _, n in BINS] + [NONE]; target = 0
    with open(out + '.pairs.tsv', 'w') as o:
        o.write('group\tgene_a\tgene_b\tframes\tscore\tidentity\taligned\tbin\n')
        for name, pairs in groups.items():
            c = collections.Counter()
            for p in pairs:
                s, m, n = sw(p); b = ident_bin(s, m, n, cut); fr = frames(state(p[0]), state(p[1])); c[fr, b] += 1; target += is_target(fr, b)
                o.write(f'{name}\t{p[0]}\t{p[1]}\t{fr}\t{s}\t{m / max(1, n):.3f}\t{n}\t{b}\n')
            print(f'\n{name}: {len(pairs)} pairs\nframes\t' + '\t'.join(cols) + '\tall')
            for fr in ('both own protein', 'one own protein, one none', 'neither'):
                print(fr + '\t' + '\t'.join(str(c[fr, b]) for b in cols) + f'\t{sum(c[fr, b] for b in cols)}')
            print('all\t' + '\t'.join(str(sum(c[fr, b] for fr in ('both own protein', 'one own protein, one none', 'neither'))) for b in cols) + f'\t{len(pairs)}')
    print(f'\nbridge target (one gene with its own protein, the other without, under 0.80 identity or no alignment): {target} pairs; '
          f'rule: a translated-search test is worth registering at {TARGET} or more: {"YES" if target >= TARGET else "NO"}')

def selftest():
    assert ident_bin(50, 90, 100, 100) == NONE and ident_bin(500, 95, 100, 100) == '>= 0.90' and ident_bin(500, 79, 100, 100) == '0.70-0.80'
    assert ident_bin(500, 10, 100, 100) == '< 0.60' and ident_bin(500, 0, 0, 100) == NONE
    assert frames('own', 'none') == 'one own protein, one none' and frames('none', 'none') == 'neither'
    assert is_target('one own protein, one none', NONE) and is_target('one own protein, one none', '0.70-0.80')
    assert not is_target('one own protein, one none', '0.80-0.90') and not is_target('both own protein', NONE)
    print('missed_bridge selftest ok')

if __name__ == '__main__':
    if sys.argv[1:2] == ['--selftest']: selftest()
    elif sys.argv[1:2] == ['table'] and len(sys.argv) in (10, 12): table(*sys.argv[2:])
    else: sys.exit(__doc__)
