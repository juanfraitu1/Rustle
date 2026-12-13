#!/usr/bin/env python3
"""Score tools/partial_counts.py against a count truth (register 1997).

    partial_counts_score.py sim  COUNTS.tsv ASSEMBLY.gtf TRUTH.gtf BAM [THREADS]   simulated reads, name ends in _TRANSCRIPT
    partial_counts_score.py sirv COUNTS.tsv                                        equimolar spike-in, counts on the true isoforms

sim: true count of a truth transcript = primary reads named after it; an assembled transcript is matched to the truth by
exact intron chain. Prints the share of changed transcripts (>= 0.5 read) that move closer, and the summed |count - truth|.
sirv: median |log2((x + 1) / median)| over the isoforms, for `exact` and for `count` (0 = all equal, the truth)."""
import sys, os, math, statistics, collections, multiprocessing
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tools'))
import partial_counts as PC
_G = {}

def names(contig):
    import pysam
    c = collections.Counter()
    for r in pysam.AlignmentFile(_G['bam']).fetch(contig):
        if not (r.is_secondary or r.is_supplementary or r.is_unmapped): c[r.query_name.rsplit('_', 1)[-1]] += 1
    return c

def rows(p): return [l.rstrip('\n').split('\t') for l in open(p)][1:]

def sim(counts, gtf, truth, bam, thr=32):
    import pysam
    T = {(c, v[1]): t for c, d in PC.models(truth).items() for t, v in d.items()}; chain = {t: (c, v[1]) for c, d in PC.models(gtf).items() for t, v in d.items()}
    _G['bam'] = bam
    with multiprocessing.get_context('fork').Pool(int(thr)) as pool: true = sum(pool.map(names, list(pysam.AlignmentFile(bam).references), chunksize=1), collections.Counter())
    R = [(true[T[chain[t]]], float(e), float(n)) for t, _, e, _, n in rows(counts) if chain[t] in T and true.get(T[chain[t]])]
    ch = [x for x in R if abs(x[2] - x[1]) >= 0.5]; closer = sum(abs(x[2] - x[0]) < abs(x[1] - x[0]) for x in ch)
    e1 = sum(abs(x[1] - x[0]) for x in R); e2 = sum(abs(x[2] - x[0]) for x in R); rel = lambda i: statistics.median(abs(x[i] - x[0]) / x[0] for x in R)
    print(f'matched transcripts {len(R)}; changed by >= 0.5 read {len(ch)} ({len(ch) / len(R):.3f}); closer to the truth {closer} ({closer / max(1, len(ch)):.3f})')
    print(f'summed |count - truth|: exact {e1:.0f}, with partial {e2:.0f} ({e2 / max(1e-9, e1):.3f} x); median relative error {rel(1):.4f} -> {rel(2):.4f}; counted / true {sum(x[1] for x in R) / sum(x[0] for x in R):.4f} -> {sum(x[2] for x in R) / sum(x[0] for x in R):.4f}')
    print(f'COUNTS matched={len(R)} changed={len(ch)} closer={closer} err_exact={e1:.0f} err_partial={e2:.0f}')

def spread(v): m = statistics.median(v); return statistics.median(abs(math.log2((x + 1) / (m + 1))) for x in v)

def sirv(counts):
    R = rows(counts); e = [float(r[2]) for r in R]; n = [float(r[4]) for r in R]
    print(f'isoforms {len(R)}; reads exact {sum(e):.0f}, with partial {sum(n):.0f}; without a read {sum(x == 0 for x in e)} -> {sum(x < 0.5 for x in n)}')
    print(f'median |log2 of count over the median|: exact {spread(e):.3f}, with partial {spread(n):.3f}')
    print(f'COUNTS isoforms={len(R)} spread_exact={spread(e):.3f} spread_partial={spread(n):.3f}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: assert spread([3, 3, 3]) == 0 and abs(spread([1, 3, 7]) - 1) < 1e-9; print('ok'); sys.exit()
    (sim if sys.argv[1] == 'sim' else sirv)(*sys.argv[2:])
