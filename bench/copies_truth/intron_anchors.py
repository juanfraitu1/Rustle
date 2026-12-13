#!/usr/bin/env python3
"""PREREG r2052 (docs/PREREG_intron_anchors_2026-12-01.md), step 0: do HG002's undecidable near-tied reads have, at EVERY
copy they tie between, confidently placed reads that carry the intron sequence the tied read lacks (where row 2049 found
the copies differ)? Such anchors could set per-copy abundance for an EM that shares the undecidable reads out.

  intron_anchors.py CLASSES.tsv TRUTH.tsv SEL.bam LIBRARY.bam OUT.tsv
CLASSES / TRUTH / SEL = row 1829's near-tie table, its truth table (CHM13 loci with AS) and records; LIBRARY = the whole
HG002 library on CHM13 (indexed). Tied places of a read = its truth loci with AS >= best - 10 that have a record of the read
in SEL. Anchor at a place = a library primary with MAPQ >= 20 (a clear ms lead) on the same strand overlapping the read's
blocks there; INTRON anchor = one with >= 50 aligned bases inside the read's own introns (its N gaps) at that place."""
import sys, csv, collections

def gaps(blocks):
    return [(a[1], b[0]) for a, b in zip(blocks, blocks[1:]) if b[0] > a[1]]

def inside(blocks, gs):
    return sum(max(0, min(e, g1) - max(s, g0)) for s, e in blocks for g0, g1 in gs)

LIB = None; CACHE = {}

def anchors(place):
    # stops at 2 anchors and 2 intron anchors: enough for S1 (rerun after the 1 h 30 wall, counts capped at 2)
    import pysam
    global LIB
    if LIB is None: LIB = pysam.AlignmentFile(LIBPATH)
    if place in CACHE: return CACHE[place]
    c, st, blocks = place; gs = gaps(blocks); n = ni = 0
    for r in LIB.fetch(c, blocks[0][0], blocks[-1][1]):
        if r.is_secondary or r.is_supplementary or r.mapping_quality < 20 or ('-' if r.is_reverse else '+') != st: continue
        b = r.get_blocks()
        if inside(b, blocks) == 0: continue
        n += 1; ni += inside(b, gs) >= 50
        if n >= 2 and ni >= 2: break
    CACHE[place] = (n, ni); return n, ni

def judge(pl): return [anchors(x) for x in pl]

def main(cls_tsv, truth, sel, lib, out):
    import pysam, multiprocessing
    global LIBPATH; LIBPATH = lib
    U = {r['read'] for r in csv.DictReader(open(cls_tsv), delimiter='\t') if r['class'] == '2 undecidable'}
    L = {}
    for r in csv.DictReader(open(truth), delimiter='\t'):
        if r['read'] not in U: continue
        loci = []
        for x in filter(None, r['loci'].split(';')):
            _, c, se, st, a = x.split(':'); s, e = se.split('-'); loci.append((c, int(s), int(e), st, int(a[2:])))
        L[r['read']] = loci
    R = collections.defaultdict(list)
    for r in pysam.AlignmentFile(sel, check_sq=False).fetch(until_eof=True):
        if r.query_name in L and not r.is_unmapped and not r.is_supplementary:
            R[r.query_name].append((r.reference_name, '-' if r.is_reverse else '+', r.get_blocks()))
    K = collections.Counter(); jobs = []
    for q, loci in L.items():
        best = max(l[4] for l in loci); pl = []
        for c, s, e, st, a in loci:
            if a < best - 10: continue
            rec = next((x for x in R[q] if x[0] == c and x[1] == st and x[2][0][0] < e and s < x[2][-1][1]), None)
            if rec: pl.append((rec[0], rec[1], tuple(rec[2])))
        if len(pl) < 2: K['fewer than 2 places with a record'] += 1
        else: jobs.append((q, pl))
    with open(out, 'w') as w, multiprocessing.Pool(8) as pool:
        w.write('read\tplaces\tmin_anchors\tmin_intron_anchors\tintrons_in_read\n')
        for k, ((q, pl), res) in enumerate(zip(jobs, pool.imap(judge, [p for _, p in jobs], chunksize=4))):
            if k % 500 == 0: print(f'{k} of {len(jobs)}', file=sys.stderr, flush=True)
            ma = min(x[0] for x in res); mi = min(x[1] for x in res)
            spliced = all(gaps(bl) for _, _, bl in pl)
            w.write(f'{q}\t{len(pl)}\t{ma}\t{mi}\t{int(spliced)}\n')
            K['judged'] += 1; K['read spliced at every place'] += spliced
            K['>= 2 anchors at every place'] += ma >= 2; K['>= 2 intron anchors at every place'] += mi >= 2
            K['>= 1 intron anchor at every place'] += mi >= 1; K['no intron anchor at some place'] += mi == 0
    n = K['judged']
    for k, v in K.items(): print(f'{k}\t{v}\t{v / max(1, n):.3f}' if k != 'judged' else f'{k}\t{v}')
    s = K['>= 2 intron anchors at every place'] / max(1, n)
    print(f'S1 >= 2 intron anchors at every tied place {s:.3f} -> {"HOLDS (go to the EM test)" if s >= 0.30 else "FAILS (stop)"}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert gaps([(0, 10), (20, 30)]) == [(10, 20)] and inside([(5, 25)], [(10, 20)]) == 10
        print('selftest ok')
    else: main(*sys.argv[1:6])
