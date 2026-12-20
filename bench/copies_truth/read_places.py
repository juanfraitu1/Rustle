#!/usr/bin/env python3
"""Copies of a gene counted from the secondary alignments of its own reads (register 2562).

    read_places.py names EXP.tsv BAM OUT [--min 20]     -> OUT.reads.tsv, OUT.names, OUT.copies.tsv
    samtools view -b -N OUT.names BAM > OUT.sub.bam     (every record of those reads)
    read_places.py call EXP.tsv OUT [--split] [--exons] -> OUT.places.tsv, OUT.genes.tsv, report on stdout
        --split: a place is divided into copies (row 2562b): records, longest first, join the group that holds at least half
                 of their aligned bases and no record of the same read, else start a group (a read has one record per copy)
        --exons: truth = copies that carry at least one exon of the gene
        --loci:  truth rows that overlap are one locus (row 2562c); adds the count error and the width of the reached loci
    read_places.py --selftest

EXP.tsv = table of tools/expansions.py (the gene = `self` row, its genomic copies = the other rows; the truth here).
Reads of a gene = primaries with at least half of their aligned bases inside the gene (at most 2,000, lowest md5 of the name).
Place = cluster (span overlap) of those reads' records outside the gene. Core of a place = the longest run of aligned bases
covered by at least 0.8 of the place's deepest point. Jaccard of a place = reads with a block on the core / reads of the gene
(the reads at a place are a subset of the gene's reads). A place is called a copy at Jaccard >= 0.10, >= 3 reads, core >= 100 bp."""
import sys, os, collections, hashlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from secondary_places import clusters, merged, walk
CAP = 2000; MIN_READS = 3; MIN_CORE = 100; CURVE = (0.02, 0.05, 0.10, 0.25, 0.50)

def table(path):
    rows = [l.rstrip('\n').split('\t') for l in open(path)][1:]
    return [dict(gene=f[0], contig=f[2], start=int(f[3]), end=int(f[4]), cls=f[6]) for f in rows]

def core(per_read):
    """per_read: one merged block list per read. -> (start, end, reads with a block on it)."""
    ev = sorted([(x, 1) for b in per_read for x, _ in b] + [(y, -1) for b in per_read for _, y in b])
    top = d = 0
    for _, s in ev: d += s; top = max(top, d)
    best = (0, 0); d = 0; a = None
    for x, s in ev:
        was = d; d += s
        if was < 0.8 * top <= d: a = x
        elif d < 0.8 * top <= was and x - a > best[1] - best[0]: best = (a, x)
    return best[0], best[1], sum(any(x < best[1] and y > best[0] for x, y in b) for b in per_read)

def split(rs):
    groups = []  # [merged blocks, reads, record indices]
    for i in sorted(range(len(rs)), key=lambda i: -sum(y - x for x, y in rs[i][4])):
        bl = rs[i][4]; n = sum(y - x for x, y in bl); best = None
        for g in groups:
            if rs[i][3] in g[1]: continue
            o = sum(max(0, min(y, b) - max(x, a)) for x, y in bl for a, b in g[0])
            if 2 * o >= n and (best is None or o > best[0]): best = (o, g)
        if best: g = best[1]; g[0] = merged([tuple(x) for x in g[0]] + list(bl)); g[1].add(rs[i][3]); g[2].append(i)
        else: groups.append([merged(bl), {rs[i][3]}, [i]])
    return [g[2] for g in groups]

def places(recs, n_reads, cut=False):
    """recs: (contig, start, end, read, blocks) outside the gene -> list of dict per place."""
    out = []; by = collections.defaultdict(list)
    for r in recs: by[r[0]].append(r)
    for c, rs in by.items():
        rs.sort(key=lambda r: r[1])
        cls = clusters([(r[1], r[2]) for r in rs])
        if cut: cls = [[cl[k] for k in g] for cl in cls for g in split([rs[i] for i in cl])]
        for cl in cls:
            pr = collections.defaultdict(list)
            for i in cl: pr[rs[i][3]] += rs[i][4]
            per = [merged(b) for b in pr.values()]
            a, b, k = core(per)
            out.append(dict(contig=c, start=min(rs[i][1] for i in cl), end=max(rs[i][2] for i in cl), reads=len(per), core=(a, b),
                            jaccard=k / n_reads, blocks=merged([x for p in per for x in p])))
    return out

def called(p, j): return p['jaccard'] >= j and p['reads'] >= MIN_READS and p['core'][1] - p['core'][0] >= MIN_CORE

def reaches(p, t):
    return p['contig'] == t['contig'] and sum(max(0, min(y, t['end']) - max(x, t['start'])) for x, y in p['blocks']) >= 50

def loci(v):
    out = []
    for t in sorted(v, key=lambda t: (t['contig'], t['start'])):
        if out and out[-1]['contig'] == t['contig'] and t['start'] < out[-1]['end']:
            out[-1]['end'] = max(out[-1]['end'], t['end']); out[-1]['prim'] = max(out[-1]['prim'], t['prim'])
        else: out.append(dict(t))
    return out

def how_far(genes, j):
    """count error per gene with loci, and how much of each reached locus the called places span."""
    err = []; on = []; width = []; left = []; right = []
    for truth, pl in genes.values():
        if not truth: continue
        call = [p for p in pl if called(p, j)]
        err.append(len(call) - len(truth)); on.append(sum(any(reaches(p, t) for t in truth) for p in call) - len(truth))
        for t in truth:
            ps = [p for p in call if reaches(p, t)]
            if not ps: continue
            cov = sum(y - x for x, y in merged([(max(p['start'], t['start']), min(p['end'], t['end'])) for p in ps]))
            width.append(cov / (t['end'] - t['start'])); left.append(min(p['start'] for p in ps) - t['start']); right.append(max(p['end'] for p in ps) - t['end'])
    return err, on, width, left, right

def names(argv):
    import pysam
    exp, bam, out = argv[:3]; mn = int(argv[4]) if len(argv) > 4 else 20
    B = pysam.AlignmentFile(bam); reads = collections.defaultdict(set); cop = []; kept = 0
    for t in table(exp):
        got = []
        for r in B.fetch(t['contig'], t['start'], t['end']):
            if r.flag & 0x900 or r.is_unmapped: continue
            if 2 * r.get_overlap(t['start'], t['end']) >= sum(y - x for x, y in r.get_blocks()): got.append(r.query_name)
        if t['cls'] == 'self':
            if len(got) < mn: continue
            kept += 1
            for q in sorted(got, key=lambda q: hashlib.md5(q.encode()).hexdigest())[:CAP]: reads[q].add(t['gene'])
        cop.append((t, len(got)))
    with open(out + '.reads.tsv', 'w') as f:
        for q, gs in reads.items():
            for g in gs: f.write(f'{q}\t{g}\n')
    open(out + '.names', 'w').write(''.join(q + '\n' for q in reads))
    with open(out + '.copies.tsv', 'w') as f:
        for t, n in cop: f.write(f"{t['gene']}\t{t['contig']}\t{t['start']}\t{t['end']}\t{t['cls']}\t{n}\n")
    print(f'genes with >= {mn} reads: {kept}; reads: {len(reads)}')

def score(genes, j):
    """genes: gene -> (truth copies with 'prim', places). -> pooled numbers at Jaccard j."""
    s = collections.Counter()
    for g, (truth, pl) in genes.items():
        call = [p for p in pl if called(p, j)]
        hit = [any(reaches(p, t) for p in call) for t in truth]
        s['truth'] += len(truth); s['reached'] += sum(hit)
        s['silent'] += sum(t['prim'] < 3 for t in truth); s['silent_reached'] += sum(h for h, t in zip(hit, truth) if t['prim'] < 3)
        s['called'] += len(call); s['true'] += sum(any(reaches(p, t) for t in truth) for p in call)
        if truth: s['fam'] += 1; s['count_ok'] += abs(len(call) - len(truth)) <= max(1, 0.2 * len(truth))
        else: s['single'] += 1; s['single_clean'] += not call
    return s

def call(argv):
    import pysam
    exp, out = argv[:2]; J = 0.10; cut = '--split' in argv
    ex = {(f[0], f[2], f[3], f[4]) for f in (l.split('\t') for l in open(exp)) if f[0] != 'gene' and int(f[9].split('/')[0]) >= 1}
    own = {}; truth = collections.defaultdict(list)
    for l in open(out + '.copies.tsv'):
        g, c, a, b, cls, n = l.split('\t'); t = dict(contig=c, start=int(a), end=int(b), cls=cls, prim=int(n))
        if cls == 'self': own[g] = t
        elif '--exons' not in argv or (g, c, a, b) in ex: truth[g].append(t)
    rg = collections.defaultdict(set)
    for l in open(out + '.reads.tsv'): q, g = l.split(); rg[q].add(g)
    n_reads = collections.Counter(g for gs in rg.values() for g in gs)
    recs = collections.defaultdict(list)
    for r in pysam.AlignmentFile(out + '.sub.bam'):
        if r.is_unmapped: continue
        bl, _, _ = walk(r.reference_start, r.cigartuples)
        for g in rg.get(r.query_name, ()):
            o = own[g]
            if r.reference_name == o['contig'] and r.reference_start < o['end'] and r.reference_end > o['start']: continue
            recs[g].append((r.reference_name, r.reference_start, r.reference_end, r.query_name, bl))
    if '--loci' in argv: truth = collections.defaultdict(list, {g: loci(v) for g, v in truth.items()})
    genes = {g: (truth[g] if g in truth else [], places(recs[g], n_reads[g], cut)) for g in n_reads}
    with open(out + '.places.tsv', 'w') as f, open(out + '.genes.tsv', 'w') as h:
        f.write('gene\tcontig\tstart\tend\treads\tjaccard\tcore_start\tcore_end\tcalled\ttruth_copy\n')
        h.write('gene\treads\ttruth\ttruth_silent\tcalled\treached\tsilent_reached\ttrue_places\n')
        for g, (tr, pl) in sorted(genes.items()):
            cl = [p for p in pl if called(p, J)]
            hit = [any(reaches(p, t) for p in cl) for t in tr]
            for p in pl:
                f.write(f"{g}\t{p['contig']}\t{p['start']}\t{p['end']}\t{p['reads']}\t{p['jaccard']:.3f}\t{p['core'][0]}\t{p['core'][1]}\t"
                        f"{int(called(p, J))}\t{int(any(reaches(p, t) for t in tr))}\n")
            h.write(f"{g}\t{n_reads[g]}\t{len(tr)}\t{sum(t['prim'] < 3 for t in tr)}\t{len(cl)}\t{sum(hit)}\t"
                    f"{sum(x for x, t in zip(hit, tr) if t['prim'] < 3)}\t{sum(any(reaches(p, t) for t in tr) for p in cl)}\n")
    d = lambda a, b: f'{a} of {b} = {a / b:.3f}' if b else f'{a} of 0'
    for j in CURVE:
        s = score(genes, j)
        print(f"Jaccard {j:.2f}{' (registered)' if j == J else ''}: genes {len(genes)}; R1 copies reached {d(s['reached'], s['truth'])}; "
              f"R2 copies with < 3 primaries reached {d(s['silent_reached'], s['silent'])}; R3 called places on a copy {d(s['true'], s['called'])}; "
              f"R4 count right {d(s['count_ok'], s['fam'])}; R5 genes without copies, no place called {d(s['single_clean'], s['single'])}")
    if '--loci' in argv:
        err, on, width, left, right = how_far(genes, J)
        q = lambda v, f: sorted(v)[int(f * (len(v) - 1))] if v else 0
        for name, e in (('all called places', err), ('called places on a copy', on)):
            print(f"count error ({name} - loci), {len(e)} genes: equal {d(sum(x == 0 for x in e), len(e))}; within 1 {d(sum(abs(x) <= 1 for x in e), len(e))}; "
                  f"too few {sum(x < 0 for x in e)}, too many {sum(x > 0 for x in e)}; quartiles {q(e, .25)} / {q(e, .5)} / {q(e, .75)}; mean absolute {sum(map(abs, e)) / max(1, len(e)):.2f}")
        print(f"width, {len(width)} reached loci: share of the locus spanned, quartiles {q(width, .25):.2f} / {q(width, .5):.2f} / {q(width, .75):.2f}; "
              f"W1 loci spanned >= 0.80 {d(sum(w >= 0.8 for w in width), len(width))}; start offset quartiles {q(left, .25)} / {q(left, .5)} / {q(left, .75)} bp; "
              f"end offset {q(right, .25)} / {q(right, .5)} / {q(right, .75)} bp")

def selftest():
    a, b, k = core([[(0, 100), (200, 400)], [(210, 390)], [(220, 380), (900, 950)]])
    assert (a, b, k) == (220, 380, 3), (a, b, k)
    recs = [('c', 1000 + i, 1300 + i, f'r{i}', [(1000 + i, 1300 + i)]) for i in range(5)] + [('c', 9000, 9200, 'r0', [(9000, 9200)])]
    pl = places(recs, 10)
    assert [called(p, 0.10) for p in pl] == [True, False] and abs(pl[0]['jaccard'] - 0.5) < 1e-9
    t = [dict(contig='c', start=900, end=1400, prim=0), dict(contig='c', start=5000, end=6000, prim=9)]
    s = score({'g': (t, pl), 'h': ([], [])}, 0.10)
    assert (s['reached'], s['silent_reached'], s['true'], s['called'], s['count_ok'], s['single_clean']) == (1, 1, 1, 1, 1, 1), s
    two = [('c', 0, 5000, f'r{i}', [(0, 300), (4000, 4300)]) for i in range(4)] + [('c', 6000, 11000, f'r{i}', [(6000, 6300), (10000, 10300)]) for i in range(4)]
    two.append(('c', 4000, 6300, 'r9', [(4000, 4300), (6000, 6300)]))  # one record bridging two tandem copies
    assert len(places(two, 10)) == 1 and sorted(p['reads'] for p in places(two, 10, True)) == [4, 5]
    L = loci([dict(contig='c', start=0, end=5000, prim=1), dict(contig='c', start=3000, end=5000, prim=7), dict(contig='c', start=6000, end=11000, prim=0)])
    assert [(t['start'], t['end'], t['prim']) for t in L] == [(0, 5000, 7), (6000, 11000, 0)]
    e, on, wd, lf, rt = how_far({'g': (L, places(two, 10, True))}, 0.10)
    assert e == [0] and on == [0] and len(wd) == 2 and min(wd) >= 0.99 and lf[0] == 0, (e, on, wd, lf, rt)
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[:1] == ['--selftest']: selftest()
    elif a[:1] == ['names']: names(a[1:])
    elif a[:1] == ['call']: call(a[1:])
    else: sys.exit(__doc__)
