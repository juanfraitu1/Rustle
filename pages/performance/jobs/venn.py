#!/usr/bin/env python3
"""venn.py LOG_DIR > tables/venn.tsv: spliced transcripts and their loci by the set of tools that report them; about a minute on a full node, one process per dataset and view.
LOG_DIR = the per-transcript log of bench/improvement_log, made from the runs of this tab, with sets.tsv = the GTF files of these runs. Columns: unit (t transcripts, l loci),
dataset, view (p, m, g as on the page), tools (1 Rustle + 2 StringTie + 4 FLAIR + 8 IsoQuant), reported, of these correct = in the annotation (simulated reads: among the planted ones).
Transcripts: same contig, strand and introns = the same one. Loci: the spliced transcripts of all four tools whose exons overlap on one strand, directly or through others;
a tool reports a locus when it has a transcript there, and has it correct when one of these is correct.
The simulated human and ape sets leave out the mitochondrial contig, as the counts of the page do (comparison/jobs/quant/score.py)."""
import collections, csv, gzip, multiprocessing as mp, os, sys
T = ('Rustle', 'StringTie', 'FLAIR', 'IsoQuant'); V = dict(p='primary', m='secondary', g='annotation')
def exons(path, keep, MT):
    """[(contig, strand, exons 0-based half-open, sorted)] of the spliced transcripts"""
    D = {}
    for l in open(path):
        f = l.split('\t', 8)
        if len(f) < 9 or f[2] != 'exon' or f[0] in MT or (keep != '-' and not f[0].startswith(keep)): continue
        D.setdefault((f[0], f[6], f[8].split('transcript_id "', 1)[1].split('"', 1)[0]), []).append((int(f[3]) - 1, int(f[4])))
    for (c, s, _), x in D.items():
        x.sort()
        if any(b[0] > a[1] for a, b in zip(x, x[1:])): yield c, s, x
def loci(tx):
    """tx = [(contig, strand, exons)] -> the locus of each: single linkage of overlapping exons on one strand"""
    P = list(range(len(tx))); E = collections.defaultdict(list)
    def top(i):
        while P[i] != i: P[i] = P[P[i]]; i = P[i]
        return i
    for i, (c, s, x) in enumerate(tx): E[c, s] += [(a, b, i) for a, b in x]
    for L in E.values():
        L.sort(); end = -1
        for a, b, i in L:
            if a < end: P[top(i)] = top(last)
            if b > end: end, last = b, i
    return [top(i) for i in range(len(tx))]
def one(job):
    d, row, v = job; s = row[0]; gtf = dict(x.split('=', 1) for x in row[9].split(','))
    # StringTie has no switch for secondary alignments: its one run stands in both views, as on the page
    at = [f'{t}.{w}' for t in T for w in [V['p' if t == 'StringTie' and v == 'm' and 'StringTie.secondary' not in gtf else v]]]
    if not all(a in gtf for a in at): return s, v, None
    MT = {f[0] for f in (l.split('\t') for l in open(row[3] + '.fai')) if 14000 < int(f[1]) < 19000} if s.startswith('sim_') else ()
    n = collections.Counter(); true = set()
    with gzip.open(f'{d}/{s}.chains.tsv.gz', 'rt') as f:
        r = csv.reader(f, delimiter='\t'); h = next(r); c = [h.index(a) for a in at]; k = h.index('class')
        for x in r:
            if x[0] in MT: continue
            m = sum(1 << i for i, j in enumerate(c) if x[j] == '1')
            if m: n['t', m, 0] += 1; n['t', m, 1] += x[k] == 'true'
            if m and x[k] == 'true': true.add((x[0], x[1], x[2]))
    M = collections.Counter(); tx = {}   # one entry per tool and exon structure
    for i, a in enumerate(at):
        for c, st, x in exons(gtf[a], row[6], MT):
            ch = ','.join(f'{p[1]}-{q[0]}' for p, q in zip(x, x[1:]) if q[0] > p[1]); M[c, st, ch] |= 1 << i; tx[i, c, st, tuple(x)] = (c, st, ch) in true
    q = collections.Counter(M.values()); assert all(q[m] == n['t', m, 0] for m in range(1, 16)), (s, v, 'the GTF files are not those of the log')
    L = loci([k[1:] for k in tx]); rep, cor = collections.Counter(), collections.Counter()
    for l, (k, ok) in zip(L, tx.items()): rep[l] |= 1 << k[0]; cor[l] |= ok << k[0]
    for m in rep.values(): n['l', m, 0] += 1
    for m in cor.values(): n['l', m, 1] += 1
    return s, v, n
if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        a = loci([('c', '+', [(0, 10), (50, 60)]), ('c', '+', [(55, 70), (90, 99)]), ('c', '+', [(20, 30), (40, 45)]), ('c', '-', [(0, 10), (50, 60)]), ('c', '+', [(99, 120), (130, 140)])])
        assert a[0] == a[1] and len(set(a)) == 4; sys.exit(print('ok'))   # inside an intron, on the other strand, or only touching = another locus
    d = sys.argv[1]; J = [(d, r, v) for r in (l.rstrip('\n').split('\t') for l in open(f'{d}/sets.tsv')) if os.path.exists(f'{d}/{r[0]}.chains.tsv.gz') for v in V]
    print('# unit\tdataset\tview\ttools\treported\tcorrect')
    J.sort(key=lambda j: -sum(os.path.getsize(x.split('=', 1)[1]) for x in j[1][9].split(',')))
    with mp.Pool(min(len(J), len(os.sched_getaffinity(0)))) as P: R = sorted((x for x in P.imap_unordered(one, J, 1) if x[2]), key=lambda x: (x[0], 'pmg'.index(x[1])))
    for u in 'tl':
        for s, v, n in R:
            for m in range(1, 16): print(u, s, v, m, n[u, m, 0], n[u, m, 1], sep='\t')
