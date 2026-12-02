#!/usr/bin/env python3
"""A second read count per transcript that includes the reads covering only part of its intron chain (register 1997).

    partial_counts.py ASSEMBLY.gtf BAM OUT.tsv [--threads 8] [--slack 10] [--contig-prefix P]

`reads` in the GTF counts the reads whose intron chain IS the transcript's chain. A read whose chain is a contiguous
piece of the chain, and whose two ends lie inside the exons flanking that piece (within --slack), is PARTIAL: compatible
with every transcript holding it. Per contig an EM shares each partial read among its compatible transcripts in
proportion to their current counts (start = exact count + 0.01, 50 rounds).
OUT.tsv: transcript, reads (GTF attribute, `.` if none), exact (primary reads with the chain; an exact chain shared by
several transcripts is split evenly), partial (EM share), count = exact + partial. Primary reads only. Nothing else is written.
--selftest runs the pure parts."""
import sys, re, argparse, collections, multiprocessing
_G = {}

def models(gtf, prefix=''):
    """{contig: {transcript: (exons sorted, chain, reads attribute or None)}} for spliced transcripts"""
    ex = collections.defaultdict(list); meta = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9 or f[2] not in ('transcript', 'exon') or not f[0].startswith(prefix): continue
        m = re.search(r'transcript_id "([^"]+)"', f[8])
        if not m: continue
        if f[2] == 'exon': ex[m.group(1)].append((int(f[3]) - 1, int(f[4]))); meta.setdefault(m.group(1), (f[0], None))
        else:
            r = re.search(r' reads "([^"]+)"', f[8]); meta[m.group(1)] = (f[0], r.group(1) if r else None)
    out = collections.defaultdict(dict)
    for t, e in ex.items():
        e.sort(); c = tuple((e[i][1], e[i + 1][0]) for i in range(len(e) - 1))
        if c: out[meta[t][0]][t] = (e, c, meta[t][1])
    return out

def compatible(chain, start, end, tx, by_intron, slack=10):
    """-> (transcripts with exactly this chain, transcripts holding it as a contiguous piece with both read ends in the flanking exons)"""
    exact, part = [], []
    for t, i in by_intron.get(chain[0], ()):
        e, c, _ = tx[t]
        if c[i:i + len(chain)] != chain: continue
        if len(c) == len(chain): exact.append(t)
        elif start >= e[i][0] - slack and end <= e[i + len(chain)][1] + slack: part.append(t)
    return exact, part

def em(exact, groups, rounds=50):
    """exact {t: count}; groups {frozenset of transcripts: reads} -> {t: partial share}"""
    theta = {t: exact.get(t, 0.0) + 0.01 for g in groups for t in g}; part = {}
    for _ in range(rounds):
        part = dict.fromkeys(theta, 0.0)
        for g, n in groups.items():
            tot = sum(theta[t] for t in g)
            for t in g: part[t] += n * theta[t] / tot
        theta = {t: exact.get(t, 0.0) + 0.01 + part[t] for t in theta}
    return part

def read_chain(r):
    out = []; pos = r.reference_start
    for op, n in r.cigartuples:
        if op == 3: out.append((pos, pos + n))
        if op in (0, 2, 3, 7, 8): pos += n
    return tuple(out)

def scan(contig):
    import pysam
    tx = _G['tx'].get(contig, {}); by = collections.defaultdict(list)
    for t, (_, c, _) in tx.items():
        for i, x in enumerate(c): by[x].append((t, i))
    exact = collections.Counter(); groups = collections.Counter(); n = collections.Counter()
    for r in pysam.AlignmentFile(_G['bam']).fetch(contig):
        if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
        c = read_chain(r)
        if not c: n['unspliced'] += 1; continue
        e, p = compatible(c, r.reference_start, r.reference_end, tx, by, _G['slack']) if c[0] in by else ((), ())
        if e:
            n['exact'] += 1
            for t in e: exact[t] += 1 / len(e)
        elif p: n['partial'] += 1; groups[frozenset(p)] += 1
        else: n['none'] += 1
    return contig, exact, em(exact, groups), n

def main(a):
    import pysam
    _G.update(tx=models(a.gtf, a.contig_prefix), bam=a.bam, slack=a.slack)
    contigs = [c for c in pysam.AlignmentFile(a.bam).references if c in _G['tx']]
    with multiprocessing.get_context('fork').Pool(a.threads) as pool: res = pool.map(scan, contigs, chunksize=1)
    n = collections.Counter()
    with open(a.out + '.tmp', 'w') as o:
        o.write('transcript\treads\texact\tpartial\tcount\n')
        for contig, exact, part, k in res:
            n.update(k)
            for t, (_, _, rd) in sorted(_G['tx'][contig].items()): o.write(f"{t}\t{rd or '.'}\t{exact[t]:.2f}\t{part.get(t, 0):.2f}\t{exact[t] + part.get(t, 0):.2f}\n")
    import os; os.replace(a.out + '.tmp', a.out)
    sp = max(1, n['exact'] + n['partial'] + n['none'])
    print(f"[partial_counts] spliced primary reads {sp}: exact {n['exact']} ({n['exact'] / sp:.3f}), partial {n['partial']} ({n['partial'] / sp:.3f}), no transcript {n['none']} ({n['none'] / sp:.3f}); unspliced {n['unspliced']}", file=sys.stderr)

def selftest():
    tx = {'A': ([(0, 10), (20, 30), (40, 50), (60, 70)], ((10, 20), (30, 40), (50, 60)), None), 'B': ([(22, 30), (40, 50), (60, 70)], ((30, 40), (50, 60)), None)}
    by = collections.defaultdict(list)
    for t, (_, c, _) in tx.items():
        for i, x in enumerate(c): by[x].append((t, i))
    assert compatible(((30, 40), (50, 60)), 25, 65, tx, by) == (['B'], ['A'])
    assert compatible(((30, 40),), 25, 45, tx, by) == ([], ['A', 'B'])
    assert compatible(((30, 40),), 5, 45, tx, by) == ([], [])          # starts before the flanking exon: another first exon
    assert compatible(((10, 20), (50, 60)), 0, 70, tx, by) == ([], [])  # skips an intron: not a contiguous piece
    p = em({'A': 9, 'B': 1}, {frozenset('AB'): 10, frozenset('A'): 2}); assert abs(p['A'] + p['B'] - 12) < 1e-6 and p['A'] > 10.5
    p = em({}, {frozenset('AB'): 4}); assert abs(p['A'] - 2) < 1e-6
    print('ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    ap = argparse.ArgumentParser(); ap.add_argument('gtf'); ap.add_argument('bam'); ap.add_argument('out')
    ap.add_argument('--threads', type=int, default=8); ap.add_argument('--slack', type=int, default=10); ap.add_argument('--contig-prefix', default='')
    main(ap.parse_args())
