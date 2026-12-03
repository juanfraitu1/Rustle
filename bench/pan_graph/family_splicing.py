#!/usr/bin/env python3
"""Row 2087: every copy of a family, of every species, as one path of one variation graph; does a copy splice like
its nearest copy in another species (its lineage) or like that species' other copies?

    family_splicing.py SPECIES.tsv COPY_AGE_OUT OUT_DIR FAMILY[,FAMILY...]   (pixi `graph` env + minimap2, samtools on PATH)
    family_splicing.py --selftest

SPECIES.tsv as gene_graph.py, 4th column = the assembled transcripts that count as evidence. COPY_AGE_OUT = the output
of copy_age.py (members, pairwise distances, genes.pkl). Per family the graph is gene_graph.build's: each member's locus
is a path `TAG.gene`, its assembled transcripts are paths on it, a junction is a graph edge.
similarity(a, b) = junctions both use / junctions either uses whose two nodes lie on both loci (a junction whose site
the other copy lacks is left out, so a deleted exon is not counted as a splicing difference).
Writes OUT_DIR/FAMILY/{graph files of gene_graph.py, pairs.tsv} and OUT_DIR/summary.tsv:
  site_kept   G1: of the junctions a spliced copy uses, the share whose site its nearest spliced copy has
  lineage     for a copy c and another species X: similarity to c's nearest copy in X, against the mean similarity to
              X's other spliced copies (same sample and depth on both sides): higher / lower / equal
  same_vs_other  similarity to the nearest same-species copy against the nearest other-species copy (depth differs
              between the two sides: description only)
shortcut: the nearest copy in X stands for the ortholog; no reconciliation (see copy_age.py)."""
import sys, os, pickle, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gene_graph, copy_age

def similarity(sa, sb):                                         # {junction: used / site / absent} of two copies
    both = [j for j in sa if sa[j] != 'absent' and sb[j] != 'absent' and 'used' in (sa[j], sb[j])]
    return sum(sa[j] == sb[j] == 'used' for j in both) / len(both) if both else None

def compare(S, D):                                              # S: {copy: {junction: status}}, D: copy_age distances -> counts, pair rows
    sp = lambda n: n.split('.')[0]
    spliced = [c for c in S if 'used' in S[c].values()]; C = collections.Counter(); rows = []
    def nearest(c, pool):
        pool = [o for o in pool if o != c and (c, o) in D]
        return min(pool, key=lambda o: D[c, o][0] / D[c, o][1]) if pool else None
    for c in spliced:
        n = nearest(c, spliced)
        if n:
            u = [j for j in S[c] if S[c][j] == 'used']; C['g1_used'] += len(u); C['g1_kept'] += sum(S[n][j] != 'absent' for j in u)
        same = nearest(c, [o for o in spliced if sp(o) == sp(c)]); other = nearest(c, [o for o in spliced if sp(o) != sp(c)])
        if same and other:
            a, b = similarity(S[c], S[same]), similarity(S[c], S[other])
            if a is not None and b is not None: C['sv_same' if a > b else 'sv_other' if b > a else 'sv_equal'] += 1
        for x in sorted({sp(o) for o in spliced} - {sp(c)}):
            mine = [o for o in spliced if sp(o) == x]; o = nearest(c, mine)
            if not o or similarity(S[c], S[o]) is None: continue
            rest = [v for v in (similarity(S[c], S[p]) for p in mine if p != o) if v is not None]
            if not rest: continue
            a, b = similarity(S[c], S[o]), sum(rest) / len(rest)
            C['lin_higher' if a > b else 'lin_lower' if a < b else 'lin_equal'] += 1; rows.append((c, x, o, a, b, len(rest)))
    C['copies'], C['spliced'] = len(S), len(spliced)
    return C, rows

def family(sp, A, asm, cao, out, fam):
    mem = list(copy_age.fasta(os.path.join(cao, fam, 'members.fa'))); D0 = copy_age.distances(os.path.join(cao, fam, 'pairs.paf'))
    name = lambda m: m.replace('|', '.'); D = {(name(a), name(b)): v for (a, b), v in D0.items()}; G = {x[0]: x[1] for x in sp}; loci = {}
    for m in mem:
        tag, g = m.split('|'); v = A[tag][g]
        loci[name(m)] = gene_graph.locus(G[tag], [(v['contig'], v['strand'], s, e, t) for t, ex in v['tx'].items() for s, e in ex], asm[tag] or {})
    d = os.path.join(out, fam); s = gene_graph.build(d, loci)
    rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(d, 'junctions.tsv'))]; head = rows[0][3:]
    S = {c: {(r[0], r[1]): r[3 + i] for r in rows[1:]} for i, c in enumerate(head)}
    C, pairs = compare(S, D)
    with open(os.path.join(d, 'pairs.tsv'), 'w') as f:
        f.write('copy\tother_species\tnearest_there\tsimilarity_nearest\tmean_similarity_others\tn_others\n')
        for r in pairs: f.write(f'{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.3f}\t{r[4]:.3f}\t{r[5]}\n')
    return {'family': fam, 'copies': C['copies'], 'spliced': C['spliced'], 'graph_bp': s['graph_bp'], 'longest_locus': s['longest_locus'], 'junctions': s['junctions'],
            'used_junctions': C['g1_used'], 'site_kept': C['g1_kept'], 'lineage_higher': C['lin_higher'], 'lineage_lower': C['lin_lower'], 'lineage_equal': C['lin_equal'],
            'nearer_same': C['sv_same'], 'nearer_other': C['sv_other'], 'nearer_equal': C['sv_equal']}

def selftest():
    u, s, a = 'used', 'site', 'absent'
    assert similarity({1: u, 2: u, 3: u}, {1: u, 2: s, 3: a}) == 0.5 and similarity({1: s}, {1: s}) is None
    # X.a1 / Y.a1 use junctions 1+2, X.a2 / Y.a2 use 1+3: splicing follows the copy
    S = {'X.a1': {1: u, 2: u, 3: s}, 'Y.a1': {1: u, 2: u, 3: s}, 'X.a2': {1: u, 2: s, 3: u}, 'Y.a2': {1: u, 2: s, 3: u}, 'Y.n': {1: s, 2: s, 3: s}}
    near, far = (2, 1000), (60, 1000); D = {}
    for p, q, v in [('X.a1', 'Y.a1', near), ('X.a2', 'Y.a2', near), ('X.a1', 'X.a2', far), ('Y.a1', 'Y.a2', far), ('X.a1', 'Y.a2', far), ('X.a2', 'Y.a1', far)]: D[p, q] = D[q, p] = v
    C, rows = compare(S, D)
    assert (C['spliced'], C['lin_higher'], C['lin_lower'], C['g1_used'], C['g1_kept'], C['sv_other'], C['sv_same']) == (4, 4, 0, 8, 8, 4, 0), C
    print('selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    table, cao, out, fams = sys.argv[1:5]
    sp = [(l.rstrip('\n').split('\t') + [''])[:4] for l in open(table) if l.strip() and not l.startswith('#')]
    A = pickle.load(open(os.path.join(cao, 'genes.pkl'), 'rb')); asm = {x[0]: gene_graph.assembled(x[3]) if x[3] else None for x in sp}
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'summary.tsv'), 'w') as f:
        for i, fam in enumerate(fams.split(',')):
            r = family(sp, A, asm, cao, out, fam)
            if not i: f.write('\t'.join(r) + '\n')
            f.write('\t'.join(str(v) for v in r.values()) + '\n'); f.flush(); print(r, flush=True)
