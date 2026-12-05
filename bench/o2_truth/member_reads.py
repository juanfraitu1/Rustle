#!/usr/bin/env python3
"""Does a family member share its READS with the family? Partner-gene filter on a families table (development 2026-12-05, no register row: fails, see docs/PREREG_member_share_2026-12-05.md).

    member_reads.py FAM.copies.tsv BAM CUT OUT.copies.tsv [THREADS]      (python with pysam; BAM indexed, secondaries kept)
    member_reads.py --selftest

For each member locus (locus_start - locus_end of the stage's table) the names of the reads with any alignment there
(primary, secondary, supplementary). read share of a member = its reads that are also at ANOTHER member of its family / its
reads. A member with read share under CUT leaves; a family left with one locus is dropped. OUT.reads.tsv has every member.
A long partner gene (PKD1 beside NPIP) shares reads only over the duplicated part; a copy shares most of them.
shortcut: a member with fewer than MIN_READS reads is not judged; reads are capped at CAP per locus (first by position)."""
import sys, collections
MIN_READS, CAP = 5, 20000

def shares(names):                                               # {member: set of read names} of one family -> {member: share}
    out = {}
    for m, s in names.items():
        if len(s) < MIN_READS: continue
        other = set().union(*(t for k, t in names.items() if k != m)) if len(names) > 1 else set()
        out[m] = len(s & other) / len(s)
    return out

def fetch(job):
    import pysam, itertools
    bam, loci = job; b = pysam.AlignmentFile(bam); r = {}
    for key, c, s, e in loci:
        try: r[key] = {hash(a.query_name) for a in itertools.islice(b.fetch(c, s, e), CAP)}
        except ValueError: r[key] = set()
    return r

def main(copies, bam, cut, out, threads=8):
    import multiprocessing
    cut = float(cut); threads = int(threads); C = [l.rstrip('\n').split('\t') for l in open(copies)]; h = C[0]; ix = {k: i for i, k in enumerate(h)}
    loci = sorted({(r[0] + '\t' + r[ix['gene_id']], r[ix['chrom']], int(r[ix['locus_start']]), int(r[ix['locus_end']])) for r in C[1:]}, key=lambda x: x[1:])
    with multiprocessing.Pool(threads) as p: parts = p.map(fetch, [(bam, loci[i::threads]) for i in range(threads)])
    names = collections.defaultdict(dict)
    for part in parts:
        for key, s in part.items(): f, g = key.split('\t'); names[f][g] = s
    share = {f: shares(m) for f, m in names.items()}
    gone = {(f, g) for f, m in share.items() for g, s in m.items() if s < cut}
    left = collections.Counter(r[0] for r in C[1:] if (r[0], r[ix['gene_id']]) not in gone)
    members = collections.defaultdict(set)
    for r in C[1:]:
        if (r[0], r[ix['gene_id']]) not in gone: members[r[0]].add(r[ix['gene_id']])
    with open(out, 'w') as w, open(out + '.reads.tsv', 'w') as t:
        w.write('\t'.join(h) + '\n'); t.write('family\tmember\treads\tread_share\n')
        for f, m in names.items():
            for g, s in m.items(): t.write(f'{f}\t{g}\t{len(s)}\t{share[f].get(g, "NA")}\n')
        for r in C[1:]:
            if (r[0], r[ix['gene_id']]) not in gone and len(members[r[0]]) >= 2: w.write('\t'.join(r) + '\n')
    print(f'members {sum(map(len, names.values()))}, judged {sum(map(len, share.values()))}, removed {len(gone)}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        a = set(range(10)); s = shares({'x': a, 'y': set(range(2, 12)), 'z': set(range(8, 108)), 'w': {1, 2}})
        assert s == {'x': 0.9, 'y': 1.0, 'z': 0.04}, s
        print('selftest ok')
    else: main(*sys.argv[1:])
