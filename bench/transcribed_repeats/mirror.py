#!/usr/bin/env python3
"""Isoforms present at one of two tied places only: are they carried by reads that tie with the other place?
usage: mirror.py PREFIX GTF   (an isoform = multi-exon transcript with >= 3 exons, keyed by internal exon lengths)"""
import sys, gzip, collections, analyse

pre, gtf = sys.argv[1:3]
_, by_contig = analyse.load_gtf(gtf)
by = collections.defaultdict(list)
for l in gzip.open(pre + ".ties.tsv.gz", "rt"):
    f = l.rstrip("\n").split("\t")
    if f[0] != "read":
        by[f[0]].append((f[1], int(f[2]), int(f[3]), int(f[4]), int(f[5]), int(f[6]), int(f[7])))
# per pair of places: the tied records at each side, [(start, end, introns, exact)]
cl = collections.defaultdict(lambda: ([], [], set()))
for read, recs in by.items():
    recs.sort(key=lambda r: (-r[5], r[4]))
    a = recs[0]
    for b in recs[1:]:
        if b[0] == a[0] and not (b[1] < a[2] and a[1] < b[2]):
            x, y = sorted((a, b), key=lambda r: r[1])
            c = cl[(a[0], "inverted" if a[3] != b[3] else "direct", x[1] // analyse.BIN, y[1] // analyse.BIN)]
            c[0].append((x[1], x[2], x[6], a[5] == b[5])); c[1].append((y[1], y[2], y[6], a[5] == b[5])); c[2].add(read)
out = collections.Counter()
for (c, orient, _, _), (ra, rb, reads) in cl.items():
    if len(reads) < analyse.MINREADS:
        continue
    win = [(min(r[0] for r in rs), max(r[1] for r in rs)) for rs in (ra, rb)]
    tx = [[t for t in by_contig.get(c, ()) if t[0] < w[1] and t[1] > w[0] and t[2]] for w in win]
    sig = [{t[2] for t in tx[0]}, {(t[2][::-1] if orient == "inverted" else t[2]) for t in tx[1]}]
    for side in (0, 1):
        for s, e, sg, ex in tx[side]:
            key = sg[::-1] if side == 1 and orient == "inverted" else sg
            if key in sig[1 - side]:
                out[(orient, "isoform at both places")] += 1
                continue
            full = [r for r in (ra, rb)[side] if r[2] == len(ex) - 1 and min(r[1], e) - max(r[0], s) >= 0.8 * (e - s)]
            k = "one place only: >= 2 tied full-length reads" if len(full) >= 2 else "one place only: 1 tied full-length read" if full else "one place only: no tied full-length read"
            out[(orient, k)] += 1
            if len(full) >= 2:
                out[(orient, "   of those, all such reads exact ties")] += all(r[3] for r in full)
for k, n in sorted(out.items()):
    print(k[0], k[1], n, sep="\t")
