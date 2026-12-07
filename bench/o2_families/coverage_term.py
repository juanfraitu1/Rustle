#!/usr/bin/env python3
"""Coverage along a locus as evidence in the EM of the `o2` labels (row 2205, opt-in; em_filter.py --coverage A).

    coverage_term.py ASSEMBLY.gtf BAM AS_TABLE OUT.cov.tsv [--threads N] [--seg 100] [--growth 2]
    coverage_term.py --selftest

The coverage term of oarfish (Zare Jousheghani et al. 2025, Methods "coverage distribution model"), on loci instead of
annotated transcripts. A locus's exons, merged, are laid end to end and cut into segments of --seg bases. Every alignment
the tie table would count (tools/tie_table.py: primaries, and secondaries within 10 `ms` of the read's best) adds to each
segment the fraction of the segment it covers; 1% of the locus's alignments is added to every segment. With E = the mean
count over the locus's segments, a segment gets p = 1 / (1 + exp(-A x (E - c) / E)): 0.5 at the mean, lower where the
locus is covered more than its mean, higher where less. An alignment's probability is the mean of p over the segments it
covers, weighted by the covered fraction. A locus whose reads pile on one part of it gives those alignments a low p; a
locus covered evenly gives 0.5. As in oarfish the profile is static (made once, from every candidate alignment).
Limit: the loci of a de novo assembly are built from the reads, so a locus assembled from one pile of reads is evenly
covered by construction; the term can only act where the model reaches beyond the pile.
Standalone it writes OUT.cov.tsv: locus, segments, alignments, covered (share of segments any alignment touches), cv
(standard deviation / mean of the segment counts)."""
import sys, os, math, argparse, collections, multiprocessing
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))
import eq_classes as E
import tie_table as TT

SEG = 100

def seg_fracs(blocks, exons, seg=SEG):
    """blocks, exons: sorted 1-based closed intervals -> {segment index: fraction of that segment covered};
    exons laid end to end are the locus's coordinate, the last segment may be shorter"""
    total = sum(b - a + 1 for a, b in exons); out = collections.Counter(); off = 0
    for a, b in exons:
        for x, y in blocks:
            lo, hi = max(a, x), min(b, y)
            if lo > hi: continue
            s, e = off + lo - a, off + hi - a          # 0-based closed, locus coordinate
            for i in range(s // seg, e // seg + 1):
                n = min(e, (i + 1) * seg - 1, total - 1) - max(s, i * seg) + 1
                out[i] += n / (min((i + 1) * seg, total) - i * seg)
        off += b - a + 1
    return dict(out)

def seg_probs(counts, k, n, growth=2.0):
    """counts {segment: c} of a locus with k segments and n alignments -> [p per segment] (oarfish's logistic)"""
    c = [counts.get(i, 0.0) + 0.01 * n for i in range(k)]; m = sum(c) / k
    return [1.0 / (1.0 + math.exp(-growth * (m - x) / m)) if m > 0 else 0.5 for x in c]

def read_prob(fr, p):
    """fr {segment: fraction} of one alignment, p = the locus's segment probabilities -> the alignment's probability"""
    z = sum(fr.values())
    return sum(w * p[i] for i, w in fr.items()) / z if z > 0 else 0.5

def scan(job):
    """the records tie_table.scan counts -> segment counts {(locus, i): c}, alignments {locus: n}, [(read, locus, fracs)] of tied reads"""
    import pysam
    contig, lo, hi = job
    cnt, nal, tied = collections.Counter(), collections.Counter(), []
    idx = {s: ([x for x, _, _ in E.G_GEX[(contig, s)]], max(b - x for x, b, _ in E.G_GEX[(contig, s)])) for s in "+-" if (contig, s) in E.G_GEX}
    for r in pysam.AlignmentFile(E.G_BAM).fetch(contig, lo, hi):
        if r.is_unmapped or r.is_supplementary or r.reference_start < lo: continue
        best = E.G_TIES.get(r.query_name)
        if best is None:
            if r.is_secondary: continue
        elif r.is_secondary and r.get_tag(E.G_TAG) < E.G_FLOOR(best): continue
        s = E.tx_strand(r)
        if s not in idx: continue
        bl = [(x + 1, b) for x, b in r.get_blocks()]
        ov = E.overlap_genes(bl, E.G_GEX[(contig, s)], *idx[s])
        if not ov: continue
        g = E.pick_locus(r, ov); fr = seg_fracs(bl, G_EX[g], G_SEG)
        nal[g] += 1
        for i, w in fr.items(): cnt[(g, i)] += w
        if best is not None: tied.append((r.query_name, g, fr))
    return cnt, nal, tied

def compute(gtf, bam, tab, threads=8, seg=SEG, growth=2.0):
    """-> prob {(read, locus): p} for the tied reads (the best p when a read has two records at a locus), table rows per locus"""
    global G_EX, G_SEG
    TT.check_table(tab, bam)
    meta, E.G_GEX = E.load_loci(gtf)
    E.G_FLOOR = E.floor_fn(10); E.G_BAM, E.G_TAG, E.G_TIES = bam, 'ms', E.load_ties(tab, E.G_FLOOR, 'ms')
    ex = collections.defaultdict(set)
    for v in E.G_GEX.values():
        for a, b, g in v: ex[g].add((a, b))
    G_EX = {g: E.merge_exons(e) for g, e in ex.items()}; G_SEG = seg
    with multiprocessing.get_context('fork').Pool(threads) as pool:
        res = pool.map(scan, TT.windows(bam), chunksize=1)
    cnt, nal, per = collections.Counter(), collections.Counter(), collections.defaultdict(dict)
    for c, n, _ in res: cnt.update(c); nal.update(n)
    for (g, i), c in cnt.items(): per[g][i] = c
    P, rows = {}, []
    for g in sorted(G_EX):
        k = -(-sum(b - a + 1 for a, b in G_EX[g]) // seg)
        P[g] = seg_probs(per[g], k, nal[g], growth)
        c = [per[g].get(i, 0.0) for i in range(k)]; m = sum(c) / k
        cv = (sum((x - m) ** 2 for x in c) / k) ** 0.5 / m if m > 0 else 0.0
        rows.append((g, k, nal[g], sum(x > 0 for x in c) / k, cv))
    prob = {}
    for _, _, tied in res:
        for q, g, fr in tied:
            p = read_prob(fr, P[g]); prob[(q, g)] = max(p, prob.get((q, g), 0.0))
    return prob, rows

def selftest():
    ex = [(101, 600), (1001, 2500)]                      # 2,000 bases = 20 segments
    f = seg_fracs([(101, 600)], ex); assert sorted(f) == [0, 1, 2, 3, 4] and all(abs(v - 1) < 1e-9 for v in f.values()), f
    f = seg_fracs([(551, 600), (1001, 1050)], ex); assert f == {4: 0.5, 5: 0.5}, f       # a spliced read crosses the junction
    f = seg_fracs([(2451, 2600)], ex); assert f == {19: 0.5}, f                          # bases outside the exons do not count
    assert seg_fracs([(1, 30)], [(1, 130)]) == {0: 0.3} and seg_fracs([(101, 130)], [(1, 130)]) == {1: 1.0}      # short last segment
    even = seg_probs({i: 10.0 for i in range(20)}, 20, 10); assert all(abs(p - 0.5) < 1e-9 for p in even)
    part = seg_probs({i: 10.0 for i in range(5)}, 20, 10)   # ten reads pile on a quarter of the locus
    assert part[0] < 0.01 and part[10] > 0.85, part
    assert read_prob({0: 1, 1: 1}, part) < 0.01 and abs(read_prob({3: 0.5}, even) - 0.5) < 1e-9
    assert seg_probs({}, 3, 0) == [0.5, 0.5, 0.5] and read_prob({}, even) == 0.5
    print('coverage_term selftest ok')

def main():
    if sys.argv[1:] == ['--selftest']: return selftest()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('gtf'); ap.add_argument('bam'); ap.add_argument('tab'); ap.add_argument('out')
    ap.add_argument('--threads', type=int, default=8); ap.add_argument('--seg', type=int, default=SEG); ap.add_argument('--growth', type=float, default=2.0)
    a = ap.parse_args()
    _, rows = compute(a.gtf, a.bam, a.tab, a.threads, a.seg, a.growth)
    with open(a.out + '.tmp', 'w') as w:
        w.write('locus\tsegments\talignments\tcovered\tcv\n')
        for g, k, n, cov, cv in rows: w.write(f'{g}\t{k}\t{n}\t{cov:.3f}\t{cv:.3f}\n')
    os.replace(a.out + '.tmp', a.out)
    print(f'coverage_term: {len(rows)} loci -> {a.out}')

if __name__ == '__main__':
    main()
