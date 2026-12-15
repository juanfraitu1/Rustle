#!/usr/bin/env python3
"""SD-linked locus pairs inside families under two SD BEDs (SDSCAN4, 2026-12-15): what `mcl_families --sd-damp-bed`
would keep undamped. Rule = src/family.rs SdPairs::holds / linked_node_pairs (every BED row, no identity floor): a locus
is held by an SD side when >= half its exon bases and >= half its exon hull lie inside it; two loci are linked when one
row holds one with one side and the other with the other side.

    damp_links.py FAM.loci.gff3 FAM.clusters.tsv A.bed B.bed   ->  pairs linked by A, by B, by both (within clusters)"""
import bisect, collections, itertools, re, sys

gff, clusters, beds = sys.argv[1], sys.argv[2], sys.argv[3:5]
genes, exons = {}, collections.defaultdict(list)
for l in open(gff):
    f = l.rstrip('\n').split('\t')
    if len(f) < 9: continue
    if f[2] == 'gene': genes[(f[0], int(f[3]))] = re.search(r'ID=([^;]+)', f[8]).group(1)
    elif f[2] == 'exon': exons[re.search(r'Parent=([^;]+)', f[8]).group(1)].append((f[0], int(f[3]) - 1, int(f[4])))
fam = collections.defaultdict(list)
for i, l in enumerate(open(clusters)):
    f = l.rstrip('\n').split('\t')
    if i == 0: continue
    g = genes.get((f[5], int(f[6]))) or genes.get((f[5], int(f[6]) + 1))
    if g: fam[f[0]].append(g)
node = {g: (exons[g][0][0], sorted((s, e) for _, s, e in exons[g])) for v in fam.values() for g in v if exons[g]}

def holds(bl, s, e):
    tot = sum(y - x for x, y in bl); ins = sum(max(0, min(y, e) - max(x, s)) for x, y in bl)
    lo, hi = bl[0][0], max(y for _, y in bl)
    return tot > 0 and 2 * ins >= tot and 2 * max(0, min(hi, e) - max(lo, s)) >= hi - lo

def linked(bed):
    rows = collections.defaultdict(list)
    for l in open(bed):
        f = l.split('\t')
        if len(f) > 5 and f[1].isdigit():
            a, b = (f[0], int(f[1]), int(f[2])), (f[3], int(f[4]), int(f[5]))
            rows[a[0]].append((a[1], a[2], b)); rows[b[0]].append((b[1], b[2], a))
    for v in rows.values(): v.sort()
    mx = {c: max(e - s for s, e, _ in v) for c, v in rows.items()}
    inside = collections.defaultdict(set)   # (chrom, s, e) of an SD side -> loci it holds
    for g, (c, bl) in node.items():
        v = rows.get(c, []); lo, hi = bl[0][0], max(y for _, y in bl)
        for s, e, _ in v[bisect.bisect_left(v, (lo - mx.get(c, 0),)):]:
            if s >= hi: break
            if e > lo and holds(bl, s, e): inside[(c, s, e)].add(g)
    out = set()
    for c, v in rows.items():
        for s, e, o in v:
            for x in inside.get((c, s, e), ()):
                for y in inside.get(o, ()):
                    if x != y: out.add((min(x, y), max(x, y)))
    return out

within = {(min(x, y), max(x, y)) for v in fam.values() for x, y in itertools.combinations(v, 2) if x in node and y in node}
la, lb = linked(beds[0]) & within, linked(beds[1]) & within
print(f'families {len(fam)}, loci {len(node)}, within-family pairs {len(within)}')
print(f'linked by {beds[0]}: {len(la)}; by {beds[1]}: {len(lb)}; both {len(la & lb)}; A only {len(la - lb)}; B only {len(lb - la)}')
