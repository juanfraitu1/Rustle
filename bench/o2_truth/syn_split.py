#!/usr/bin/env python3
"""Split the families of a copies table by the synonymous difference of their members (register 2136).

    syn_split.py FAM.copies.tsv SYN.tsv CUT MODE OUT.copies.tsv      MODE = soft | drop
    syn_split.py join FAM.copies.tsv LOCI.tsv SYN.tsv CUT OUT.copies.tsv   (LOCI.tsv = exon_families.py prep's)
    syn_split.py --selftest

join: the other direction. Every exon-linked pair with SYN <= CUT becomes a link: it joins a locus outside the families to a
family, two outside loci into a new family, or (JOIN_MERGE=1 only) two families into one. Output has the columns pairscore.py reads.

SYN.tsv = synonymous_pairs.py's table (exon-linked locus pairs; column SYN, NA = no frame). A pair of members is OLD when
its SYN is known and above CUT.
  soft: the family is cut into the connected components of its pairs that are not OLD (unknown pairs hold it together);
  drop: a member leaves when it has at least one known SYN to another member and none at or under CUT.
Components / members left alone are dropped from the table (a family needs two loci). Other columns are kept as they are.
shortcut: pairs without an exon link or a frame are never OLD, so a family of unspliced or non-coding loci is untouched."""
import sys, collections, itertools

def split(members, syn, cut, mode):                              # members: locus ids of one family -> list of groups
    old = lambda a, b: syn.get((min(a, b), max(a, b)), 0) > cut
    if mode == 'drop':
        known = lambda a: [syn[(min(a, b), max(a, b))] for b in members if b != a and (min(a, b), max(a, b)) in syn]
        return [[a for a in members if not known(a) or min(known(a)) <= cut]]
    par = {m: m for m in members}
    def find(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in itertools.combinations(members, 2):
        if not old(a, b): par[find(a)] = find(b)
    g = collections.defaultdict(list)
    for m in members: g[find(m)].append(m)
    return list(g.values())

def join(copies, loci, syntab, cut, out):
    import os
    cut = float(cut); merge = os.environ.get('JOIN_MERGE') == '1'
    rows = [l.rstrip('\n').split('\t') for l in open(syntab)]; c = rows[0].index('SYN')
    links = [(r[0], r[1]) for r in rows[1:] if r[c] != 'NA' and float(r[c]) <= cut]
    L = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open(loci)}
    C = [l.rstrip('\n').split('\t') for l in open(copies)]; h = C[0]; gi = h.index('gene_id'); col = [h.index(x) for x in ('chrom', 'strand', 'n_reads', 'exons')]
    import re
    for r in C[1:]: L[r[gi]] = [r[gi]] + [r[i] for i in col]     # the stage's own rows as they are (it splits some loci into .pN parts)
    part = collections.defaultdict(set); fam = {}
    for r in C[1:]: part[re.sub(r'\.p\d+$', '', r[gi])].add(r[gi]); fam[r[gi]] = r[0]
    amb = {b for b, v in part.items() if len({fam[x] for x in v}) > 1}          # parts in different families: its links are not used
    links = [(min(part.get(a, [a])), min(part.get(b, [b]))) for a, b in links if a not in amb and b not in amb]
    par = {}
    def find(x):
        par.setdefault(x, x)
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for g, f in fam.items(): par[find(g)] = find('F:' + f)
    n = collections.Counter()
    for a, b in links:
        if a in fam and b in fam:
            if fam[a] != fam[b]: n['links between two families'] += 1
            if not merge: continue
        ra, rb = find(a), find(b)
        if not merge and ra != rb and any(find('F:' + f) == ra for f in set(fam.values())) and any(find('F:' + f) == rb for f in set(fam.values())): n['links refused (would chain two families)'] += 1; continue
        par[ra] = rb
    g = collections.defaultdict(list)
    for x in par:
        if not x.startswith('F:'): g[find(x)].append(x)
    with open(out, 'w') as w:
        w.write('family_id\tcopy_idx\ttid\tchrom\tstart\tend\tn_exon\tstrand\tn_reads\texons\n')
        for i, m in enumerate(v for v in g.values() if len(v) >= 2):
            n['families'] += 1; n['loci'] += len(m); n['loci added'] += sum(x not in fam for x in m)
            for k, x in enumerate(sorted(m)):
                _, ch, st, rd, ex = L[x]; e = ex.split(','); w.write(f'J{i}\t{k}\t{x}\t{ch}\t{e[0].split("-")[0]}\t{e[-1].split("-")[1]}\t{len(e)}\t{st}\t{rd}\t{ex}\n')
    print(dict(n))

def main(copies, syntab, cut, mode, out):
    cut = float(cut); syn = {}; rows = [l.rstrip('\n').split('\t') for l in open(syntab)]; c = rows[0].index('SYN')
    for r in rows[1:]:
        if r[c] != 'NA': k = (min(r[0], r[1]), max(r[0], r[1])); syn[k] = min(float(r[c]), syn.get(k, 9))
    L = [l.rstrip('\n').split('\t') for l in open(copies)]; h = L[0]; gi = h.index('gene_id') if 'gene_id' in h else h.index('tid')
    fam = collections.defaultdict(list)
    for r in L[1:]: fam[r[0]].append(r)
    n = collections.Counter()
    with open(out, 'w') as w:
        w.write('\t'.join(h) + '\n')
        for f, rs in fam.items():
            groups = [g for g in split(sorted({r[gi] for r in rs}), syn, cut, mode) if len(g) >= 2]
            n['families in'] += 1; n['families out'] += len(groups); n['loci in'] += len({r[gi] for r in rs}); n['loci out'] += sum(map(len, groups))
            for i, g in enumerate(groups):
                for r in rs:
                    if r[gi] in g: w.write('\t'.join([f if len(groups) == 1 else f'{f}.{i}'] + r[1:]) + '\n')
    print(dict(n))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        s = {('a', 'b'): 0.01, ('a', 'c'): 0.2, ('b', 'c'): 0.3}
        assert sorted(map(sorted, split(['a', 'b', 'c'], s, 0.1, 'soft'))) == [['a', 'b'], ['c']]
        assert sorted(map(sorted, split(['a', 'b', 'c', 'd'], s, 0.1, 'soft'))) == [['a', 'b', 'c', 'd']]   # d has no SYN: holds all
        assert split(['a', 'b', 'c', 'd'], s, 0.1, 'drop') == [['a', 'b', 'd']]
        print('selftest ok')
    elif sys.argv[1] == 'join': join(*sys.argv[2:])
    else: main(*sys.argv[1:])
