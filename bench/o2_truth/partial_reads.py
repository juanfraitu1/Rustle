#!/usr/bin/env python3
"""How reads that cover only part of an intron chain enter a transcript's `reads` (and so its TPM). Measurement.

    partial_reads.py ASSEMBLY.gtf BAM OUT.tsv

Every spliced primary read is classed against the emitted chains of its contig: `exact` (its chain is an emitted chain),
`partial_one` (a contiguous piece of exactly one emitted chain), `partial_many` (of several), `none`.
OUT.tsv: per transcript its `reads` attribute, exact, partial_one, and partial_many split evenly. Stdout: the shares, and
how the `reads` attribute relates to the exact count."""
import sys, re, collections

def chains(gtf):
    """{transcript: (chrom, (introns...), reads)} for spliced transcripts"""
    ex = collections.defaultdict(list); meta = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9 or f[2] not in ('transcript', 'exon'): continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'exon': ex[t].append((int(f[3]) - 1, int(f[4])))
        else:
            m = re.search(r' reads "([^"]+)"', f[8]); meta[t] = (f[0], float(m.group(1)) if m else 0.0)
    out = {}
    for t, e in ex.items():
        e.sort(); c = tuple((e[i][1], e[i + 1][0]) for i in range(len(e) - 1))
        if c and t in meta: out[t] = (meta[t][0], c, meta[t][1])
    return out

def holders(chain, by_intron, tx):
    """transcripts whose chain holds `chain` as a contiguous piece -> (exact ones, longer ones)"""
    exact, longer = [], []
    for t, i in by_intron.get(chain[0], ()):
        c = tx[t]
        if c[i:i + len(chain)] == chain: (exact if len(c) == len(chain) else longer).append(t)
    return exact, longer

def read_chain(r):
    out = []; pos = r.reference_start
    for op, n in r.cigartuples:
        if op == 3: out.append((pos, pos + n))
        if op in (0, 2, 3, 7, 8): pos += n
    return tuple(out)

def main(gtf, bam, out):
    import pysam
    T = chains(gtf); by = collections.defaultdict(lambda: collections.defaultdict(list)); tx = collections.defaultdict(dict)
    for t, (ch, c, _) in T.items():
        tx[ch][t] = c
        for i, x in enumerate(c): by[ch][x].append((t, i))
    n = collections.Counter(); ex = collections.Counter(); p1 = collections.Counter(); pm = collections.Counter()
    for r in pysam.AlignmentFile(bam, threads=4):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        c = read_chain(r)
        if not c: n['unspliced'] += 1; continue
        e, lg = holders(c, by[r.reference_name], tx[r.reference_name])
        if e:
            n['exact'] += 1
            for t in e: ex[t] += 1 / len(e)
        elif len(lg) == 1: n['partial_one'] += 1; p1[lg[0]] += 1
        elif lg:
            n['partial_many'] += 1
            for t in lg: pm[t] += 1 / len(lg)
        else: n['none'] += 1
    with open(out, 'w') as o:
        o.write('transcript\treads_attr\texact\tpartial_one\tpartial_many_share\n')
        for t, (_, _, rd) in sorted(T.items()): o.write(f'{t}\t{rd:g}\t{ex[t]:.2f}\t{p1[t]}\t{pm[t]:.2f}\n')
    sp = sum(v for k, v in n.items() if k != 'unspliced')
    print(f"spliced primaries {sp} (unspliced {n['unspliced']})"); [print(f'  {k}\t{n[k]}\t{n[k] / sp:.3f}') for k in ('exact', 'partial_one', 'partial_many', 'none')]
    tot = sum(v[2] for v in T.values()); same = sum(abs(v[2] - ex[t]) < 0.5 for t, v in T.items()); above = sum(v[2] > ex[t] + 0.5 for t, v in T.items())
    print(f'spliced transcripts {len(T)}; sum of `reads` {tot:.0f}; sum of exact primaries {sum(ex.values()):.0f}')
    print(f'`reads` equals the exact primary count on {same} ({same / len(T):.3f}); above it on {above}; below on {len(T) - same - above}')
    gain = sorted((p1[t] + pm[t]) / max(1.0, v[2]) for t, v in T.items()); q = lambda f: gain[int(f * (len(gain) - 1))]
    print(f'partial reads per transcript as a multiple of `reads`: median {q(.5):.2f}, 75% {q(.75):.2f}, 90% {q(.9):.2f}, 99% {q(.99):.2f}; transcripts with partial >= reads: {sum(g >= 1 for g in gain)}')
    # would the ranking inside a gene move: transcripts whose share of partial_one differs most
    return 0

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        tx = {'A': ((1, 2), (3, 4), (5, 6)), 'B': ((3, 4), (5, 6)), 'C': ((1, 2), (5, 6))}; by = collections.defaultdict(list)
        for t, c in tx.items():
            for i, x in enumerate(c): by[x].append((t, i))
        assert holders(((3, 4), (5, 6)), by, tx) == (['B'], ['A']) and holders(((1, 2),), by, tx) == ([], ['A', 'C']) and holders(((1, 2), (5, 6)), by, tx) == (['C'], [])
        print('ok'); sys.exit()
    sys.exit(main(*sys.argv[1:4]))
