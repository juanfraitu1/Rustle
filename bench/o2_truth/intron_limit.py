#!/usr/bin/env python3
"""What does a higher minimap2 intron limit (-G) change? Compares the primaries of two alignments of the same reads.

    intron_limit.py OLD.bam NEW.bam ANNOTATION.gtf [THREADS] [LIMIT] [RELATIONS.tsv]

LIMIT (200000) = the old run's -G. Prints: reads whose primary moved, aligned bases, the reads and distinct introns
longer than LIMIT that the new run gained, how many of those introns the annotation holds (the rest are the risk: joins
across neighbours), the genes they belong to, and how many annotated introns exceed LIMIT at all. The gained introns the annotation lacks are split by the genes
at their two ends: inside one gene, joining two genes (related ones per RELATIONS.tsv columns 1 and 3), other."""
import sys, re, collections, multiprocessing

def big(r, limit):
    """(aligned reference bases, introns longer than limit) of a record"""
    out = []; pos = r.reference_start; al = 0
    for op, n in r.cigartuples:
        if op == 3 and n > limit: out.append((pos, pos + n))
        if op in (0, 7, 8): al += n
        if op in (0, 2, 3, 7, 8): pos += n
    return al, tuple(out)

def scan(a):
    import pysam
    bam, contig, limit = a; d = {}
    for r in pysam.AlignmentFile(bam).fetch(contig):
        if not (r.is_secondary or r.is_supplementary or r.is_unmapped): d[r.query_name] = (contig, r.reference_start, r.reference_end) + big(r, limit)
    return d

def annotation(gtf):
    """{(contig, intron): genes}, {contig: [(start, end, gene)]}"""
    ex = collections.defaultdict(list); meta = {}; span = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); ex[t].append((int(f[3]) - 1, int(f[4]))); meta[t] = (f[0], re.search(r'gene_id "([^"]+)"', f[8]).group(1)); k = meta[t]; span[k] = (min(span.get(k, (1 << 60, 0))[0], int(f[3]) - 1), max(span.get(k, (0, 0))[1], int(f[4])))
    out = collections.defaultdict(set)
    for t, e in ex.items():
        e.sort()
        for i in range(len(e) - 1): out[meta[t][0], (e[i][1], e[i + 1][0])].add(meta[t][1])
    sp = collections.defaultdict(list); [sp[c].append((a, b, g)) for (c, g), (a, b) in span.items()]
    return out, sp

def ends(c, a, b, sp, rel):
    """class of an intron by the genes holding the base before it and the base after it"""
    l = {g for s, e, g in sp.get(c, ()) if s < a <= e}; r = {g for s, e, g in sp.get(c, ()) if s <= b < e}
    if l & r: return 'inside one gene'
    if l and r: return 'joins two related genes' if any((x, y) in rel for x in l for y in r) else 'joins two genes'
    return 'one end or both outside genes'

def main(old, new, gtf, thr=32, limit=200000, relations=None):
    import pysam
    limit = int(limit); A, SP = annotation(gtf); rel = {p for l in (open(relations) if relations else ()) for f in [l.split('\t')] for p in ((f[0], f[2]), (f[2], f[0]))}; pool = multiprocessing.get_context('fork').Pool(int(thr))
    load = lambda b: {k: v for d in pool.map(scan, [(b, c, limit) for c in pysam.AlignmentFile(b).references], chunksize=1) for k, v in d.items()}
    O, N = load(old), load(new); both = [k for k in N if k in O]
    moved = sum(O[k][0] != N[k][0] or O[k][2] <= N[k][1] or N[k][2] <= O[k][1] for k in both)
    print(f'primaries old {len(O)}, new {len(N)}, in both {len(both)}; primary moved to a place not overlapping the old one {moved}')
    print(f'aligned bases old {sum(O[k][3] for k in both)}, new {sum(N[k][3] for k in both)}')
    gain = collections.Counter(); reads = 0; delta = []
    for k in both:
        g = [(N[k][0], i) for i in N[k][4] if O[k][0] != N[k][0] or i not in O[k][4]]
        if g: reads += 1; delta.append(N[k][3] - O[k][3]); gain.update(g)
    ann = {i for i in gain if i in A}; un = set(gain) - ann; delta.sort()
    print(f'reads that gained an intron > {limit}: {reads}; aligned bases gained per such read: median {delta[len(delta) // 2] if delta else 0}, reads gaining >= 30: {sum(x >= 30 for x in delta)}')
    print(f'distinct gained introns {len(gain)}: annotated {len(ann)} carrying {sum(gain[i] for i in ann)} reads in {len(set().union(*[A[i] for i in ann]) if ann else ())} genes; '
          f'not annotated {len(un)} carrying {sum(gain[i] for i in un)} reads, of them with >= 2 reads {sum(gain[i] >= 2 for i in un)}')
    kc = collections.Counter(); kr = collections.Counter()
    for c, (a, b) in un: k = ends(c, a, b, SP, rel); kc[k] += 1; kr[k] += gain[c, (a, b)]
    print('not annotated, by ends: ' + '; '.join(f'{k} {kc[k]} introns {kr[k]} reads' for k in sorted(kc)))
    L = [b - a for (_, (a, b)) in A]; print(f'annotated introns {len(L)}; > {limit}: {sum(x > limit for x in L)}; > {2 * limit}: {sum(x > 2 * limit for x in L)}')
    print('most-read gained introns: ' + '; '.join(f"{c}:{a}-{b} {n} reads {'annotated ' + ','.join(sorted(A[c, (a, b)])[:2]) if (c, (a, b)) in A else 'NOT annotated'}" for (c, (a, b)), n in gain.most_common(8)))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        R = collections.namedtuple('R', 'reference_start cigartuples'); assert big(R(100, [(4, 5), (7, 10), (3, 50), (8, 1), (3, 300), (0, 9)]), 200) == (20, ((161, 461),)); assert ends('c', 100, 500, {'c': [(0, 100, 'A'), (500, 600, 'B'), (0, 900, 'C')]}, set()) == 'inside one gene' and ends('c', 100, 500, {'c': [(0, 100, 'A'), (500, 600, 'B')]}, {('A', 'B')}) == 'joins two related genes' and ends('c', 100, 700, {'c': [(0, 100, 'A')]}, set()) == 'one end or both outside genes'
        print('ok'); sys.exit()
    main(*sys.argv[1:7])
