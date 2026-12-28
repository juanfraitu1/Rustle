"""tied(BAM, [(contig, strand, exons)]) : for each locus whether every read on its exons and strand, primary or secondary, fits another place equally well or better (the label all_reads_tied of
`rustle family-members`, register row 2664). A read's best places are all its alignments with its highest ms; which one is the primary is not looked at. False without a read."""
from collections import defaultdict
from multiprocessing import Pool
import pysam
def blocks(x):
    p = s = x.reference_start; e = []
    for o, k in x.cigartuples:
        if o == 3: e.append((s, p)); s = p + k
        if o in (0, 2, 3, 7, 8): p += k
    return e + [(s, p)]
strand = lambda x: '-' if x.is_reverse ^ (x.has_tag('ts') and x.get_tag('ts') == '-') else '+'
def reads(B, c, st, e): return {x.query_name for x in B.fetch(c, e[0][0], e[-1][1]) if not x.is_supplementary and strand(x) == st and any(s < q and p < u for s, u in blocks(x) for p, q in e)}
def scan(a):   # every alignment of the wanted reads that starts in the window
    return [(x.query_name, x.get_tag('ms'), a[1], x.reference_start, x.reference_end) for x in pysam.AlignmentFile(a[0]).fetch(*a[1:]) if x.reference_start >= a[2] and not x.is_supplementary and x.query_name in WANT]
def tied(bam, loci, threads=72, step=5_000_000):
    global WANT
    B = pysam.AlignmentFile(bam); R = [reads(B, *m) for m in loci]; WANT = set().union(*R); at = defaultdict(list)
    J = [(bam, s.contig, i, min(i + step, B.get_reference_length(s.contig))) for s in B.get_index_statistics() if s.mapped for i in range(0, B.get_reference_length(s.contig), step)]
    with Pool(threads) as p:   # forked here: the workers see WANT
        for v in p.imap_unordered(scan, J):
            for n, *x in v: at[n].append(x)
    top = {n: max(x[0] for x in v) for n, v in at.items()}
    own = lambda n, c, e: all(x[1] == c and x[2] < e[-1][1] and x[3] > e[0][0] for x in at[n] if x[0] == top[n])
    return [int(bool(r) and not any(own(n, c, e) for n in r)) for r, (c, _, e) in zip(R, loci)]
