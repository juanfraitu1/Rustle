#!/usr/bin/env python3
"""Expression of gene families: every read counted ONCE, at the finest level at which its place is known.

    family_expression.py PREFIX [--clusters CLUSTER_LOCI.tsv] [--out OUT.tsv]
    family_expression.py --selftest

Reads the products of stage `copies` (PREFIX.copies.{copies.tsv,ties.tsv.gz,ties.tsv.gz.placed.tsv,read_class.tsv.gz});
no pass over the BAM. Two levels, column `level`:
  family  all reads of the family
  group   loci of the family that are near-identical (one cluster of `bam_tables cluster-verdict`, RUSTLE_COPIES_CLUSTERS=1,
          PREFIX.copies.cluster_loci.tsv: spliced sequence >= 0.99 identical); a locus in no cluster is its own group
The rule is the one of the merged counts (user 2026-12-06): a read belongs to its primary's locus and to every locus where it
aligns identically (class `shared`); a contested read stays with its primary. When those places lie in one group the read
counts for the group; when they span groups of one family it counts for the family alone (`unresolved`); when they reach
outside the family it counts nowhere and is tallied in `between_families`.
A locus without a family row that sits in a cluster with loci of exactly ONE family is counted as a member here (`loci_added`;
the family table itself is not changed): most reads tied "between families" were ties with such a missing copy (row 2587).
  reads        the count
  reads_clear  the part whose near-tied places (within 10 `ms`) ALL lie in the row's own loci: the 10-point lead of Guitart 2024
               between groups, adapted to one reference. A lower bound, not the estimate
  reads_max    reads + unresolved reads that touch the row (group) / + between_families (family). An upper bound
  cpm          reads per million reads counted at any locus of the run
  share        group: reads / all resolved reads of the family
A group of N loci says "one of N": quote `loci_n` with it. Reads here include unspliced reads and reads no transcript carries,
so the total is not the `reads` of PREFIX.copies.families.tsv (reads in assembled transcripts)."""
import sys, os, csv, re, gzip, argparse, collections

def family_of(copies):
    """locus -> family: by id, else by the start the id carries inside ONE family's member spans (as family_read_classes.py)"""
    fam = {r['gene_id']: r['family_id'] for r in copies}; spans = collections.defaultdict(list)
    for r in copies: spans[r['chrom']].append((int(r['start']), int(r['end']), r['family_id']))
    def f(l):
        if l not in fam:
            m = re.match(r'(?:MC_)?DN_(.+)_(\d+)_\d+(?:\..+)?$', l)
            s = {x for a, b, x in spans[m.group(1)] if a <= int(m.group(2)) <= b} if m else set()
            fam[l] = s.pop() if len(s) == 1 else None
        return fam[l]
    return f

def adopt(family, clus):
    """a no-family locus joins the family of its cluster when the cluster holds loci of exactly one family -> (family, added loci)"""
    fams = collections.defaultdict(set)
    for l, c in clus.items(): fams[c].add(family(l))
    new = {l: next(iter(fams[c] - {None})) for l, c in clus.items() if family(l) is None and len(fams[c] - {None}) == 1}
    return (lambda l: new.get(l) or family(l)), new

def count(alone, reads, family, group):
    """alone {locus: reads with one place}; reads [(home loci, other near-tied loci or None = not known)] -> rows, totals"""
    F = collections.defaultdict(collections.Counter); G = collections.defaultdict(collections.Counter); L = collections.defaultdict(set)
    total = 0
    def add(home, other, n):
        fs = {family(l) for l in home}
        for l in home:
            if family(l): L[group(l)].add(l)
        if len(fs) > 1:
            for f in fs - {None}: F[f]['between'] += n
            return
        f = fs.pop()
        if f is None: return
        gs = {group(l) for l in home}; F[f]['reads'] += n
        if other is not None and all(family(l) == f for l in other): F[f]['clear'] += n
        if len(gs) == 1:
            g = gs.pop(); G[g]['reads'] += n
            if other is not None and all(group(l) == g for l in other): G[g]['clear'] += n
        else:
            F[f]['unresolved'] += n
            for g in gs: G[g]['unresolved'] += n
    for l, n in alone.items(): total += n; add({l}, set(), n)
    for home, other in reads: total += 1; add(home, other, 1)
    return F, G, L, total

def load(prefix, clusters):
    p = prefix + '.copies.'
    rd = lambda f: csv.DictReader(f, delimiter='\t')
    family = family_of(list(rd(open(p + 'copies.tsv'))))
    clus = {r['locus']: r['cluster'] for r in rd(open(clusters))}
    family, added = adopt(family, clus)
    # a cluster can hold loci of two families: a group never crosses a family
    group = lambda l: (family(l), clus.get(l, l))
    alone = {r['locus']: int(r['reads_placed_alone']) for r in rd(open(p + 'ties.tsv.gz.placed.tsv')) if r['locus'] != 'outside'}
    split = lambda s: set() if s in ('.', '') else set(s.split(','))
    reads, seen = [], set()
    for r in rd(gzip.open(p + 'read_class.tsv.gz', 'rt')):
        seen.add(r['read']); reads.append(({r['primary_locus']} | split(r['identical_loci']), split(r['different_loci'])))
    # reads of the tie table without a class (a place on no locus): at the primary's locus, never `clear`
    with gzip.open(p + 'ties.tsv.gz', 'rt') as f:
        for l in f:
            if l[0] == '#' or l.startswith('read\t'): continue
            q, loc, _, _, prim = l.rstrip('\n').split('\t')
            if prim == '1' and q not in seen and loc != 'outside': seen.add(q); reads.append(({loc}, None))
    return alone, reads, family, group, added

HEAD = 'family_id level group loci_n loci_added reads reads_clear reads_max unresolved between_families cpm share loci'.split()
def rows(F, G, L, total, added=()):
    byf = collections.defaultdict(list)
    for g in set(G) | set(L): byf[g[0]].append(g)
    cpm = lambda n: f'{1e6 * n / total:.2f}' if total else '0.00'
    for f, c in sorted(F.items(), key=lambda x: (-x[1]['reads'], x[0])):
        gs = sorted(byf[f], key=lambda g: (-G[g]['reads'], g[1])); done = sum(G[g]['reads'] for g in gs)
        yield [f, 'family', '.', sum(len(L[g]) for g in gs), sum(l in added for g in gs for l in L[g]), c['reads'], c['clear'], c['reads'] + c['between'], c['unresolved'], c['between'], cpm(c['reads']), '.', '.']
        for i, g in enumerate(gs, 1):
            k = G[g]
            yield [f, 'group', f'{f}.G{i}', len(L[g]), sum(l in added for l in L[g]), k['reads'], k['clear'], k['reads'] + k['unresolved'], k['unresolved'], '.', cpm(k['reads']),
                   f"{k['reads'] / done:.4f}" if done else '.', ','.join(sorted(L[g]))]

def selftest():
    fam = {'a': 'F', 'b': 'F', 'c': 'F', 'x': 'H'}.get; grp = lambda l: (fam(l), {'a': 'C', 'b': 'C'}.get(l, l))
    reads = [({'a', 'b'}, set()),    # identical at two loci of one group: the group's, clear
             ({'a'}, {'c'}),         # contested across groups: the primary's group, not clear; clear for the family
             ({'b', 'c'}, set()),    # identical across groups: the family's alone
             ({'c', 'x'}, set()),    # identical across families: nobody's
             ({'c'}, None),          # not classed: counted, not clear
             ({'z'}, set())]         # no family: the total only
    F, G, L, t = count({'a': 5, 'c': 2, 'z': 1}, reads, fam, grp)
    assert t == 14
    assert dict(F['F']) == {'reads': 11, 'clear': 10, 'unresolved': 1, 'between': 1}, F['F']
    assert F['H']['reads'] == 0 and F['H']['between'] == 1
    assert (G['F', 'C']['reads'], G['F', 'C']['clear'], G['F', 'C']['unresolved']) == (7, 6, 1)
    assert (G['F', 'c']['reads'], G['F', 'c']['clear']) == (3, 2)
    R = list(rows(F, G, L, t)); assert [r[5] for r in R] == [11, 7, 3, 0, 0] and all(len(r) == len(HEAD) for r in R), R
    f, new = adopt({'a': 'F', 'x': 'H', 'y': 'F'}.get, {'a': 'C1', 'n': 'C1', 'x': 'C2', 'y': 'C2', 'm': 'C2', 'k': 'C3'})
    assert new == {'n': 'F'} and f('n') == 'F' and f('m') is None and f('k') is None and f('x') == 'H'   # two families in C2: nobody joins
    f = family_of([dict(gene_id='DN_chr1_100_3', family_id='F', chrom='chr1', start='90', end='500')])
    assert f('MC_DN_chr1_200_2') == 'F' and f('DN_chr1_300_2.fus1') == 'F' and f('DN_chr1_900_2') is None
    print('family_expression: selftest ok')

def main():
    if sys.argv[1:] == ['--selftest']: return selftest()
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('prefix'); a.add_argument('--clusters'); a.add_argument('--out'); a = a.parse_args()
    cl = a.clusters or a.prefix + '.copies.cluster_loci.tsv'; out = a.out or a.prefix + '.copies.family_expression.tsv'
    p = a.prefix + '.copies.'
    for f in (p + 'copies.tsv', p + 'ties.tsv.gz', p + 'ties.tsv.gz.placed.tsv', p + 'read_class.tsv.gz', cl):
        if not os.path.exists(f): sys.exit(f'family_expression: missing {f}' + (' (run stage copies with RUSTLE_COPIES_CLUSTERS=1)' if f == cl else ''))
    *data, added = load(a.prefix, cl); F, G, L, total = count(*data); tmp = f'{out}.tmp.{os.getpid()}'
    with open(tmp, 'w') as w:
        w.write('\t'.join(HEAD) + '\n')
        for r in rows(F, G, L, total, added): w.write('\t'.join(map(str, r)) + '\n')
    os.replace(tmp, out)
    n = sum(c['reads'] for c in F.values()); u = sum(c['unresolved'] for c in F.values())
    print(f"family_expression: {len(F)} families, {n} of {total} reads; {n - u} resolved to a group ({(n - u) / n if n else 0:.3f}), {u} to the family only, "
          f"{sum(c['between'] for c in F.values())} tallies between families -> {out}")

if __name__ == '__main__': main()
