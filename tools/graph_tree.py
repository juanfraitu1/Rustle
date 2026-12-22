#!/usr/bin/env python3
"""Genome-wide tree from per-family cross-genome graphs (`xlift famgraphs --species`): several graphs that agree.

Each family graph holds every species' copies of the family as paths - and, when the source genome carries
PREFIX.hap.vcf phased hets, each copy's two haplotypes (HAP1: / HAP2: paths); g2g.tsv shares the graph bases of
every path pair. A species pair's distance in one family = 1 - the best (closest path: the closest copy, or its
closer phased haplotype) share; the genome-wide distance is the mean over the families that hold both species; neighbor-joining (stdlib, no packages) gives the tree. Per family the
family tree's Robinson-Foulds distance to the consensus tree is reported (ren_trees.compare): agreement is measured,
not assumed - families that disagree are the gene-tree discordance (ILS, duplication / loss), flagged, not hidden.

    graph_tree FAMGRAPHS_DIR [FAMGRAPHS_DIR...] --out OUT [--method best|median|mean]
        [--bootstrap B | --jackknife B [--keep F]] [--seed N]
        -> OUT.matrix.tsv       the averaged species x species distance matrix (mean over families; count column)
           OUT.tree.nwk         the neighbor-joining tree (Newick, unrooted at a two-way root; branch support
                                labels with a resampling option)
           OUT.families.tsv     per family: species, path pairs, mean distance, RF vs the consensus tree
           OUT.bootstraps.tsv   (--bootstrap) every split's replicate count and percent
           OUT.jackknife.tsv    (--jackknife) same, over without-replacement replicates
    graph_tree --selftest

Two resampling schemes estimate each split's support (both annotate the consensus tree's internal branches
with the percent of replicates containing them, Newick node labels, ren_trees' sup):

  --bootstrap B   resample families WITH replacement B times (--seed N, default 1, fully deterministic).
  --jackknife B   the without-replacement alternative: each replicate keeps a random --keep fraction
                  (default 0.5: the delete-half jackknife) of the families.

Families are the independent evidence units (the sites within one family's graph share one history), so
these are locus resamplings; a site-level column bootstrap would need per-site per-species alleles
(family.sites.tsv holds per-copy sites) and is the follow-up if a support surprises. A pair absent from a
resample falls back to the full-data mean distance.

The register's open question (docs/FAMILIES.md: what neighbour joining in place of IQ-TREE would change) is answered
by building this tree and `tools/ren_trees.py compare`-ing it against a per-family IQ-TREE tree on the same panel.

The Rust binary (src/graph_tree.rs) produces byte-identical outputs, bootstrap included (it reproduces CPython's
random module, so the seeded replicates match). This script hands off to it when a binary is at hand
(RUSTLE_GRAPH_TREE_BIN or graph_tree on PATH; RUSTLE_GRAPH_TREE_PYTHON=1 keeps this script).
"""
import sys, os, collections, random, shutil, subprocess

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ren_trees as rt

def read_paths(dirs):
    """famgraphs.paths.tsv rows -> {path: (species, family, dir)}; families per dir"""
    P = {}
    for d in dirs:
        for r in read_tsv(os.path.join(d, 'famgraphs.paths.tsv')):
            P[r['path']] = (r['species'], r['family'], r['dir'])
    return P

def read_tsv(p):
    with open(p) as f:
        h = f.readline().rstrip('\n').split('\t')
        return [dict(zip(h, l.rstrip('\n').split('\t'))) for l in f if l.strip()]

def family_distances(fam, root, dirn, P, method):
    """-> {(speciesA, speciesB): d} for one family from its g2g.tsv (shared_bases column, a share of the shorter
    path); d = 1 - the aggregate share of the path pairs between the two species (best = the closest copies)"""
    shares = collections.defaultdict(list)
    for r in read_tsv(os.path.join(root, dirn, 'g2g.tsv')):
        a, b = r['copy'], r['other']
        if a not in P or b not in P or P[a][1] != fam or P[b][1] != fam: continue
        A, B = P[a][0], P[b][0]
        if A == B: continue
        shares[tuple(sorted((A, B)))].append(float(r['shared_bases']))
    out = {}
    for k, v in shares.items():
        s = max(v) if method == 'best' else (sorted(v)[len(v) // 2] if method == 'median' else sum(v) / len(v))
        out[k] = 1.0 - s
    return out

def split_key(below, full):
    """canonical bipartition key: the sorted smaller side (ties: lexicographic)"""
    other = full - below
    if len(below) > len(other) or (len(below) == len(other) and sorted(below) > sorted(other)):
        below = other
    return tuple(sorted(below))

def internal_splits(root):
    """{canonical split key: node} over the nontrivial internal bipartitions (root skipped)"""
    full = {t.name for t in rt.tips(root)}
    out = {}
    for n in rt.postorder(root):
        if n.tip or n is root: continue
        below = {t.name for t in rt.tips(n)}
        if 1 < len(below) < len(full) - 1:
            out[split_key(below, full)] = n
    return out

def nj(names, D):
    """neighbor-joining over D[(a,b)] (symmetric, a<b); -> ren_trees root Node (unrooted at a two-way root), or None
    under 3 species. Deterministic: ties take the sorted-first pair."""
    names = sorted(names)
    if len(names) < 3: return None
    nodes, tip = {}, {}
    d = {}
    for a in names:
        n = rt.Node(); n.name, n.tip = a, True; nodes[a] = n; tip[a] = a
    def dist(a, b): return d[tuple(sorted((a, b)))]
    for i, a in enumerate(names):
        for b in names[i + 1:]: d[tuple(sorted((a, b)))] = float(D[(a, b)])
    active = list(names); z = 0
    while len(active) > 2:
        n = len(active)
        R = {a: sum(dist(a, b) for b in active if b != a) for a in active}
        best = None
        for i, a in enumerate(active):
            for b in active[i + 1:]:
                q = (n - 2) * dist(a, b) - R[a] - R[b]
                if best is None or q < best[0]: best = (q, a, b)
        _, a, b = best
        delta = 0.5 * dist(a, b) + (R[a] - R[b]) / (2 * (n - 2))
        m = f'*{z}'; z += 1
        u = rt.Node(); u.ch = [nodes[a], nodes[b]]; nodes[a].up = nodes[b].up = u
        nodes[a].len, nodes[b].len = max(0.0, delta), max(0.0, dist(a, b) - delta)
        for c in active:
            if c in (a, b): continue
            d[tuple(sorted((m, c)))] = (dist(a, c) + dist(b, c) - dist(a, b)) / 2
        active = [x for x in active if x not in (a, b)] + [m]; nodes[m] = u
    a, b = active
    root = rt.Node(); root.ch = [nodes[a], nodes[b]]
    nodes[a].up = nodes[b].up = root
    nodes[a].len = nodes[b].len = dist(a, b) / 2
    return root

def tree(dirs, out, method='best', boot=0, jack=0, keep=0.5, seed=1):
    if boot and jack: sys.exit('graph_tree: --bootstrap and --jackknife are alternatives; give only one')
    reps, scheme = (boot, 'bootstraps') if boot else ((jack, 'jackknife') if jack else (0, None))
    P = read_paths(dirs)
    fams = {}                                                  # family -> (root, family dir)
    for i, d in enumerate(dirs):
        for r in read_tsv(os.path.join(d, 'famgraphs.paths.tsv')):
            fams.setdefault(r['family'], (d, r['dir']))
    species = sorted({sp for _, (sp, _, _) in P.items()})
    sums = collections.defaultdict(float); cnt = collections.defaultdict(int)
    fam_d = {}
    for fam in sorted(fams):
        fd = family_distances(fam, fams[fam][0], fams[fam][1], P, method)
        if len({k for k in fd}) < 3: continue                  # no topology in a <3-species family
        fam_d[fam] = fd
        for k, v in fd.items(): sums[k] += v; cnt[k] += 1
    if len(species) < 3: sys.exit(f'graph_tree: {len(species)} species in the paths table; a tree needs 3')
    D = {k: sums[k] / cnt[k] for k in sums}
    consensus = nj(species, D)
    counts = collections.Counter()
    if reps:
        fams_l = sorted(fam_d)
        rng = random.Random(seed)
        for _ in range(reps):                      # resample the evidence units: families
            if scheme == 'bootstraps':            # with replacement (bootstrap) or a random --keep fraction
                draw = rng.choices(fams_l, k=len(fams_l))                   # without (delete-fraction jackknife)
            else:
                draw = rng.sample(fams_l, max(2, round(len(fams_l) * keep)))
            bsums = collections.defaultdict(float); bcnt = collections.defaultdict(int)
            for fam in draw:
                for k, v in fam_d[fam].items(): bsums[k] += v; bcnt[k] += 1
            Dr = {k: bsums[k] / bcnt[k] for k in bsums}
            for k in D:
                if k not in Dr: Dr[k] = D[k]            # pair never drawn: fall back to the full-data mean
            counts.update(internal_splits(nj(species, Dr)).keys())
        full_set = set(species)
        for n in rt.postorder(consensus):
            if n.tip or n is consensus: continue
            below = {t.name for t in rt.tips(n)}
            if 1 < len(below) < len(species) - 1:
                n.sup = 100.0 * counts[split_key(below, full_set)] / reps
    os.makedirs(os.path.dirname(out) or '.', exist_ok=True)
    with open(out + '.matrix.tsv', 'w') as w:
        w.write('species\t' + '\t'.join(species) + '\tfamilies\n')
        for a in species:
            na = sum(1 for k in cnt if a in k)
            w.write(a + '\t' + '\t'.join(f'{D.get(tuple(sorted((a, b))), float("nan")):.6f}' if a != b else '0' for b in species)
                    + f'\t{na}\n')
    open(out + '.tree.nwk', 'w').write(rt.write(consensus) + '\n')
    rows, rfs = [], []
    for fam in sorted(fam_d):
        fd = fam_d[fam]
        sp = sorted({x for k in fd for x in k})
        froot = nj(sp, fd)
        ntips, sa, sb, inter = rt.compare(consensus, froot)
        rf = sa + sb - 2 * inter
        rfs.append(rf)
        rows.append((fam, fams[fam][1], len(sp), len(fd), f'{sum(fd.values()) / len(fd):.6f}', ntips, sa, sb, inter, rf))
    with open(out + '.families.tsv', 'w') as w:
        w.write('family\tdir\tspecies\tpairs\tmean_distance\ttips\tsplits_tree\tsplits_family\tsplits_shared\trf_vs_consensus\n')
        w.writelines('\t'.join(map(str, r)) + '\n' for r in rows)
    if reps:
        with open(out + f'.{scheme}.tsv', 'w') as w:
            w.write('split\treplicates\tpercent\n')
            for k, c in counts.most_common():
                w.write(f'{"+".join(k)}|{"+".join(sorted(set(species) - set(k)))}\t{c}\t{100.0 * c / reps:.1f}\n')
    used = len(fam_d)
    print(f'graph_tree: {len(species)} species, {used} families with a topology (of {len(fams)}); '
          f'mean RF of a family tree vs the consensus {sum(rfs) / len(rfs):.1f} (max {max(rfs)}); '
          f'-> {out}.tree.nwk, {out}.matrix.tsv, {out}.families.tsv'
          + (f', {out}.{scheme}.tsv ({reps} replicates, seed {seed})' if reps else ''))

def selftest():
    import tempfile
    with tempfile.TemporaryDirectory() as t:
        d = os.path.join(t, 'fg'); os.makedirs(os.path.join(d, 'F1')); os.makedirs(os.path.join(d, 'F2'))
        open(os.path.join(d, 'famgraphs.paths.tsv'), 'w').write(
            'path\tspecies\tfamily\tkind\tdir\n'
            'F1.0\tSRC\tF1\tcopy\tF1\nF1.1\tA\tF1\tplace\tF1\nF1.2\tB\tF1\tplace\tF1\nF1.3\tC\tF1\tplace\tF1\n'
            'F2.0\tSRC\tF2\tcopy\tF2\nF2.1\tA\tF2\tplace\tF2\nF2.2\tB\tF2\tplace\tF2\nF2.3\tC\tF2\tplace\tF2\n')
        def g2g(path, s):
            head = 'copy\tother\tshared_bases\tjunctions\tcarried\tother_uses\tchains\tchains_carried\tother_has_chain\n'
            n = os.path.basename(path)
            rows = ''.join(f'{n}.{i}\t{n}.{j}\t{s[(i, j)]}\t0\t0\t0\t0\t0\t0\n'
                           for (i, j) in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)))
            open(os.path.join(path, 'g2g.tsv'), 'w').write(head + rows)
        g2g(os.path.join(d, 'F1'), {(0, 1): 0.995, (0, 2): 0.995, (0, 3): 0.99, (1, 2): 0.99, (1, 3): 0.98, (2, 3): 0.97})
        g2g(os.path.join(d, 'F2'), {(0, 1): 0.99, (0, 2): 0.99, (0, 3): 0.985, (1, 2): 0.985, (1, 3): 0.98, (2, 3): 0.975})
        P = read_paths([d])
        fd = family_distances('F1', d, 'F1', P, 'best')
        assert fd[('A', 'B')] == 1 - 0.99 and fd[('A', 'C')] == 1 - 0.98 and fd[('B', 'C')] == 1 - 0.97, fd
        r = nj(['A', 'B', 'C'], fd)
        s = rt.write(r)
        cherry = [set(t.name for t in rt.tips(c)) for c in r.ch if c.ch]
        assert cherry == [{'A', 'B'}], s                 # A and B are the cherry; C is the outgroup
        root = rt.parse('((A:1,B:1):1,C:2);'); other = rt.parse('((B:1,C:1):1,A:2);')
        ntips, sa, sb, inter = rt.compare(root, other)
        assert (ntips, sa, sb, inter) == (3, 0, 0, 0), (ntips, sa, sb, inter)   # 3 tips have no nontrivial split: RF is 0 by construction (the cherry check above is the 3-tip topology test)
        out = os.path.join(t, 'out')
        tree([d], out, 'best')
        m = open(out + '.matrix.tsv').read().splitlines()
        assert m[0] == 'species\tA\tB\tC\tSRC\tfamilies' and m[1].startswith('A\t0\t'), m[0]
        dAB = [l for l in m if l.startswith('A\t')][0].split('\t')[2]
        assert abs(float(dAB) - (0.01 + 0.015) / 2) < 1e-9, m
        nwk = open(out + '.tree.nwk').read()
        r2 = rt.parse(nwk)
        cherry = [set(t.name for t in rt.tips(c)) for c in r2.ch if c.ch]
        assert {'A', 'B'} in cherry, nwk                    # (A,B) is a cherry of the consensus tree
        fam = [l.split('\t') for l in open(out + '.families.tsv').read().splitlines()[1:]]
        assert len(fam) == 2 and all(int(f[-1]) == 0 for f in fam), fam   # both families agree with the consensus
        # a third family that disagrees (B,C) cherry: the vote goes 2:1, so the consensus keeps (A,B), and the
        # disagreement is visible in the matrix (mean of 0.01,0.015,0.02) and reported per family (RF is 0 only
        # because 4 tips still leave just one nontrivial split: {A,B}|{C,SRC})
        os.makedirs(os.path.join(d, 'F3'))
        open(os.path.join(d, 'famgraphs.paths.tsv'), 'a').write('F3.0\tSRC\tF3\tcopy\tF3\nF3.1\tA\tF3\tplace\tF3\nF3.2\tB\tF3\tplace\tF3\nF3.3\tC\tF3\tplace\tF3\n')
        g2g(os.path.join(d, 'F3'), {(0, 1): 0.99, (0, 2): 0.985, (0, 3): 0.99, (1, 2): 0.98, (1, 3): 0.985, (2, 3): 0.99})
        tree([d], out, 'best')
        fam = [l.split('\t') for l in open(out + '.families.tsv').read().splitlines()[1:]]
        assert len(fam) == 3 and [f[0] for f in fam] == ['F1', 'F2', 'F3'], fam
        nwk2 = open(out + '.tree.nwk').read()
        cherry = [set(t.name for t in rt.tips(c)) for c in rt.parse(nwk2).ch if c.ch]
        assert {'A', 'B'} in cherry, nwk2                   # (A,B) still wins the vote 2:1
        dAB = [l for l in open(out + '.matrix.tsv').read().splitlines() if l.startswith('A\t')][0].split('\t')[2]
        assert abs(float(dAB) - (0.01 + 0.015 + 0.02) / 3) < 1e-9, dAB
        # bootstrap: resampling the 3 families must be deterministic at a fixed seed, keep the (A,B) topology
        # (F1+F2 outvote F3), and annotate the tree's internal branches with a 0..100 support label
        tree([d], out, 'best', boot=200, seed=1)
        bt = open(out + '.bootstraps.tsv').read()
        tree([d], out, 'best', boot=200, seed=1)
        assert open(out + '.bootstraps.tsv').read() == bt
        rows = bt.splitlines()
        assert rows[0] == 'split\treplicates\tpercent', rows[0]
        ab = [l for l in rows if l.startswith('A+B|')]
        assert ab and 50 < float(ab[0].split('\t')[2]) < 100, ab       # (A,B) wins most but not all replicates
        r3 = rt.parse(open(out + '.tree.nwk').read())
        sup = {frozenset(t.name for t in rt.tips(n)): n.sup
               for n in rt.postorder(r3) if not n.tip and n is not r3}
        assert len(sup) == 2 and all(s is not None and 0 <= s <= 100 for s in sup.values()), sup
        cherry = [set(t.name for t in rt.tips(c)) for c in r3.ch if c.ch]
        assert {'A', 'B'} in cherry, open(out + '.tree.nwk').read()
        # jackknife: the without-replacement alternative; same fixture, deterministic, (A,B) again wins most
        # 2-of-3 draws (only {F2,F3} outvotes it), and the two schemes are rejected together
        tree([d], out, 'best', jack=200, seed=1)
        jk = open(out + '.jackknife.tsv').read()
        tree([d], out, 'best', jack=200, seed=1)
        assert open(out + '.jackknife.tsv').read() == jk
        rows = jk.splitlines()
        assert rows[0] == 'split\treplicates\tpercent', rows[0]
        ab = [l for l in rows if l.startswith('A+B|')]
        assert ab and 50 < float(ab[0].split('\t')[2]) < 100, ab
        try:
            tree([d], out, 'best', boot=10, jack=10); assert False, 'bootstrap + jackknife must be rejected'
        except SystemExit: pass
        # haplotype paths (kind 'hap') join the pool: a HAP path with a closer share than its copy makes the
        # species distance ride the haplotype that matches best (the pipeline's phasing, in the tree)
        os.makedirs(os.path.join(d, 'F4'))
        open(os.path.join(d, 'famgraphs.paths.tsv'), 'a').write(
            'F4.0\tSRC\tF4\tcopy\tF4\nF4.0h\tSRC\tF4\thap\tF4\nF4.1\tA\tF4\tplace\tF4\nF4.2\tB\tF4\tplace\tF4\nF4.3\tC\tF4\tplace\tF4\n')
        g2g(os.path.join(d, 'F4'), {(0, 1): 0.98, (0, 2): 0.98, (0, 3): 0.97, (1, 2): 0.99, (1, 3): 0.98, (2, 3): 0.97})
        with open(os.path.join(d, 'F4', 'g2g.tsv'), 'a') as w:
            for t, s_ in (('F4.1', 0.999), ('F4.2', 0.999), ('F4.3', 0.998)):
                w.write(f'F4.0h\t{t}\t{s_}\t0\t0\t0\t0\t0\t0\n{t}\tF4.0h\t{s_}\t0\t0\t0\t0\t0\t0\n')
        fd = family_distances('F4', d, 'F4', read_paths([d]), 'best')
        assert fd[('A', 'SRC')] == 1 - 0.999 and fd[('C', 'SRC')] == 1 - 0.998, fd
    print('graph_tree selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest(); sys.exit()
    # the comparing half in Rust when its binary is at hand (src/graph_tree.rs, the same tables byte for
    # byte, bootstrap included - the MT stream is reproduced); RUSTLE_GRAPH_TREE_PYTHON=1 = this script
    exe = None if os.environ.get('RUSTLE_GRAPH_TREE_PYTHON') == '1' else \
        os.environ.get('RUSTLE_GRAPH_TREE_BIN') or shutil.which('graph_tree')
    if exe: sys.exit(subprocess.run([exe, *a]).returncode)
    out, method, boot, jack, keep, seed = None, 'best', 0, 0, 0.5, 1
    if '--out' in a: i = a.index('--out'); out = a[i + 1]; del a[i:i + 2]
    if '--method' in a: i = a.index('--method'); method = a[i + 1]; del a[i:i + 2]
    if '--bootstrap' in a: i = a.index('--bootstrap'); boot = int(a[i + 1]); del a[i:i + 2]
    if '--jackknife' in a: i = a.index('--jackknife'); jack = int(a[i + 1]); del a[i:i + 2]
    if '--keep' in a: i = a.index('--keep'); keep = float(a[i + 1]); del a[i:i + 2]
    if '--seed' in a: i = a.index('--seed'); seed = int(a[i + 1]); del a[i:i + 2]
    if not a or not out or method not in ('best', 'median', 'mean') or boot < 0 or jack < 0 \
            or not 0 < keep < 1: sys.exit(__doc__)
    tree(a, out, method, boot, jack, keep, seed)
