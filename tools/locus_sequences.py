#!/usr/bin/env python3
"""More expressed sequences than two alleles per locus: a sign of a copy the reference lacks (register 1983).

    locus_sequences.py ASSEMBLY.gtf BAM AS_TABLE GENOME.fa OUT.tsv [--min-seq-reads 3] [--alpha 0.01] [--names] [--threads 8]

recurrence_test.py (register 1926, IsoCon's test) reads only the tied reads of a group. Here EVERY read of a locus is
read: its primaries plus the secondaries exactly tied on ms with their read's best. Per locus and isoform (intron chain)
the same decision gives the distinct sequences; a sequence counts with >= --min-seq-reads reads. Loci joined by exactly
tied reads form a group (tie_table.groups; a locus with no tie is its own group). Sequences of different loci or
isoforms that share at least half of the smaller one's reads are one sequence (a tied read is read at each of its loci).
Cells (locus, isoform) joined that way form a class, with slots = 2 x the loci its cells are on (two alleles per
reference copy; the loci of the whole group would be too generous: groups chain through a few tied reads).
--count conflicts (register 1985, opt-in): per cell the count is the largest set of sequences that pairwise disagree at a
site both cover (a shorter isoform or shorter reads of an allele agree with it and add nothing).
flag = some class of the group has more sequences than slots; `sequences` and `slots` are those of the class with the
largest excess. OUT.tsv: group, loci, n_loci, slots, sequences, flag, primaries, per_locus (locus:isoform:sequences), and with
--names the names of the group's primary reads (planted sets: the scorer reads the truth from them).
--editing K (register 2011, opt-in): edited forms are folded before the count, their sites written to OUT.editing.tsv.
It cannot tell a third allele of a hidden copy from a copy with three real alleles, and says nothing about which copy.
One contig per process (--threads; the output does not depend on it): a sample with 23 M reads at its family loci took
5 h 15 on one thread (register 2020).
The driver runs `bam_tables locus-sequences` (src/locus_sequences.rs, same bytes; register 2570)."""
import sys, os, argparse, collections, multiprocessing
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'copies_families')); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eq_classes as E, tie_table as TT, recurrence_test as R

def count_classes(cands):
    """cands [(cell, set of reads)], cell = (locus, isoform) -> {cell: (distinct sequences in the cell's class, loci of the
    class)}; two candidates are one sequence when they share >= half of the smaller one's reads; cells holding one
    sequence are one class"""
    p = list(range(len(cands)))
    def find(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    by = collections.defaultdict(list)
    for i, (_, rs) in enumerate(cands):
        for q in rs: by[q].append(i)
    share = collections.Counter()
    for v in by.values():
        for i in v:
            for j in v:
                if i < j: share[(i, j)] += 1
    for (i, j), n in share.items():
        if 2 * n >= min(len(cands[i][1]), len(cands[j][1])): p[find(j)] = find(i)
    cp = {}
    def cfind(c):
        while cp.setdefault(c, c) != c: cp[c] = cp[cp[c]]; c = cp[c]
        return c
    comp = collections.defaultdict(list)
    for i in range(len(cands)): comp[find(i)].append(i)
    for v in comp.values():
        for i in v[1:]: cp[cfind(cands[i][0])] = cfind(cands[v[0]][0])
    n = collections.Counter(cfind(cands[v[0]][0]) for v in comp.values()); loci = collections.defaultdict(set)
    for c, _ in cands: loci[cfind(c)].add(c[0])
    return {c: (n[cfind(c)], len(loci[cfind(c)])) for c, _ in cands}

def max_conflict(pats):
    """pats [{site: allele}] -> size of the largest set of sequences that pairwise disagree at a site both cover (register
    1985). Two sequences that agree wherever both are covered can be one haplotype seen through two isoforms or two read
    lengths; only sequences that contradict each other must be different haplotypes."""
    n = len(pats); adj = [{j for j in range(n) if j != i and any(pats[j].get(x, v) != v for x, v in pats[i].items())} for i in range(n)]
    best = 0
    def grow(size, cand):
        nonlocal best
        best = max(best, size)
        if size + len(cand) <= best: return
        for v in sorted(cand): grow(size + 1, {u for u in cand if u > v and u in adj[v]})
    grow(0, set(range(n))); return best

_G = {}
DEFER_ISO = 200          # ... and only its isoforms with this many reads (19,887 tasks, most of a few reads, cost more to hand out than to decide)
DEFER = 5000          # reads at a locus from which its isoforms become tasks of their own (one locus with 310,000 reads and 4,158 isoforms held a whole contig for 32 of 35 minutes)
def _isoform(job):
    """the sequences of one isoform of one locus: job = (locus, isoform number, contig, {read: (variants, blocks)}, homopolymer
    lengths) -> [(isoform, reads, pattern, dump line)], editing lines"""
    import pysam
    g, ci, c, sub, mult = job; a, meta = _G['a'], _G['meta']; seqs = []; edited = []
    cs, _, _ = R.decide(sub, mult, a.alpha, 5, 1000)
    if a.editing and cs:
        F = _G.get('F') or _G.setdefault('F', pysam.FastaFile(a.fasta))
        cs, ed = R.fold_edited(cs, R.ag_keys(cs, lambda p: F.fetch(c, p, p + 1).upper(), meta[g][3] == '-', a.editing_change), a.editing)
        edited += [f'{g}\t{ci}\t{c}\t{x[0] + 1}\t{meta[g][3]}\t{n}\t{m}\n' for x, n, m in ed]
    for x in cs or ():
        if len(x['reads']) >= a.min_seq_reads:
            seqs.append((ci, set(x['reads']), x['pat'], f"{g}\t{ci}\t{len(sub)}\t{len(x['reads'])}\t{','.join(f'{y[0] + 1}{y[1]}{y[2]}' for y in sorted(x['pat']) if x['pat'][y]) or 'reference'}\t{','.join(f'{y[0] + 1}{y[1]}{y[2]}' for y in sorted(x['pat']))or '.'}\t{'NA' if x['p'] is None else format(x['p'], '.3g')}\t{','.join(sorted(x['reads']))}\n"))
    return seqs, edited

def exon_windows(ex, gap=10000):
    """exons [(start1, end)] -> windows [(lo, start0, end)] that cover them, joined when closer than gap. A record that
    starts before lo also lies in the window before and was read there: the caller skips it, so each record comes once."""
    W = []
    for x, e in sorted(ex):
        if W and x - 1 <= W[-1][1] + gap: W[-1][1] = max(W[-1][1], e)
        else: W.append([x - 1, e])
    return [(W[i - 1][1] if i else 0, a0, b0) for i, (a0, b0) in enumerate(W)]
assert exon_windows([(101, 200), (150, 300), (20001, 20100)], gap=100) == [(0, 100, 300), (300, 20000, 20100)]

def _contig(c):
    """one contig: every read of its loci (primaries + secondaries exactly tied on ms), then the sequences of each locus and
    isoform -> loci seen, {locus: names of its primaries}, {locus: ([(isoform, reads, pattern, dump line)], editing lines)}.
    A locus lies on one contig, so the contigs are independent; E.G_GEX / E.G_TIES come from the parent (fork)."""
    import pysam, time
    a, meta = _G['a'], _G['meta']; t0 = time.time()
    reads = collections.defaultdict(dict); ln = {}; prim = collections.defaultdict(list); B = pysam.AlignmentFile(a.bam); idx = {}
    for r in (r for lo, a0, b0 in exon_windows([(x, e) for (c2, _), v in E.G_GEX.items() if c2 == c for x, e, _ in v]) for r in B.fetch(c, a0, b0) if r.reference_start >= lo):          # only where the loci have exons, not the whole contig (2026-12-05; same reads)
        if r.is_unmapped or r.is_supplementary: continue
        q = r.query_name
        if r.is_secondary and (E.G_TIES.get(q) is None or r.get_tag('ms') != E.G_TIES[q]): continue
        s = E.tx_strand(r)
        if (c, s) not in E.G_GEX: continue
        if (c, s) not in idx: idx[(c, s)] = ([x for x, _, _ in E.G_GEX[(c, s)]], max(e - x for x, e, _ in E.G_GEX[(c, s)]))
        ov = E.overlap_genes([(x + 1, e) for x, e in r.get_blocks()], E.G_GEX[(c, s)], *idx[(c, s)])
        if not ov: continue
        g = E.pick_locus(r, ov)          # the tie table's rule (junctions first, then bases; RUSTLE_LOCUS_BY_JUNCTIONS=0 = bases alone, the rule of rows 1983-2083)
        if not r.is_secondary: prim[g].append(q)
        if q not in reads[g] or r.query_alignment_length > ln[(g, q)]: reads[g][q] = (*R.variants(r), R.introns(r)); ln[(g, q)] = r.query_alignment_length
    F = pysam.FastaFile(a.fasta); res = {}; later = []; t1 = time.time()
    for g in sorted(reads):
        rd = reads[g]; mult = {}; seqs = []; edited = []; tg = time.time()
        if len(rd) < a.min_seq_reads: continue
        for x in {x for v in rd.values() for x in v[0] if x[1] in 'ID'}: mult[x] = R.homopolymer(F, c, x[0])
        iso, _ = R.by_isoform({q: v[2] for q, v in rd.items()}); ti = time.time() - tg
        for ci, ch in enumerate(sorted(iso), 1):
            sub = {q: rd[q][:2] for q in iso[ch]}
            if len(rd) >= DEFER and len(sub) >= DEFER_ISO: later.append((g, ci, c, sub, {x: mult[x] for v in sub.values() for x in v[0] if x in mult}))          # a large isoform of a deep locus: decided in the second pool, with the homopolymer lengths of its own sites only
            else: sq, ed = _isoform((g, ci, c, sub, mult)); seqs += sq; edited += [(ci, l) for l in ed]
        res[g] = (seqs, edited)
        if time.time() - tg > 60: print(f'[locus_sequences] slow locus {g} on {c}: {len(rd)} reads, {len(iso)} isoforms, {time.time() - tg:.0f} s, of which grouping by isoform {ti:.0f} s (reading the contig took {t1 - t0:.0f} s)', file=sys.stderr, flush=True)
    return set(reads), dict(prim), res, time.time() - t0, later

def main():
    if sys.argv[1:] == ['--selftest']:
        h1, h2 = {1: True, 2: False}, {1: False, 2: True}
        assert max_conflict([h1, h2, {2: False, 3: True}, {2: True, 3: False}]) == 2          # each allele seen through two isoforms
        assert max_conflict([h1, h2, {1: True, 2: True}]) == 3 and max_conflict([h1, h2, {3: True}]) == 2 and max_conflict([]) == 0
        a, b, h = {'a1', 'a2', 'a3'}, {'b1', 'b2', 'b3'}, {'h1', 'h2', 'h3', 'h4'}
        c = count_classes([(('A', 1), a), (('A', 1), a | {'x'} - {'a1'}), (('A', 1), h), (('B', 1), h - {'h4'}), (('B', 1), b), (('C', 2), {'c1', 'c2', 'c3'})])
        assert c[('A', 1)] == (3, 2) and c[('B', 1)] == (3, 2) and c[('C', 2)] == (1, 1), c          # A and B share the hidden sequence: one class of 3 (a, h, b)
        print('locus_sequences selftest ok'); return
    ap = argparse.ArgumentParser(); [ap.add_argument(x) for x in ('gtf', 'bam', 'tab', 'fasta', 'out')]
    ap.add_argument('--min-seq-reads', type=int, default=3); ap.add_argument('--alpha', type=float, default=0.01); ap.add_argument('--names', action='store_true'); ap.add_argument('--count', choices=('sequences', 'conflicts'), default='sequences', help='conflicts (register 1985): per cell, the largest set of sequences that pairwise disagree, instead of the number of sequences'); ap.add_argument('--dump', metavar='FILE', help='every counted sequence: locus, isoform, reads, alleles, read names (register 1985; changes no decision)'); ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--editing', type=int, default=0, metavar='K', help='RNA editing (register 2011, opt-in): fold a sequence into the one it differs from only at >= K A>G sites on the transcript strand (2 is the tested value); the sites go to OUT.editing.tsv')
    ap.add_argument('--editing-change', default='AG', help='control only: fold on another change (GA, CT, TC) to count how often alleles alone make such pairs')
    a = ap.parse_args()
    import pysam
    import time; t0 = time.time(); say = lambda m: print(f'[locus_sequences] {m} at {time.time() - t0:.0f} s', file=sys.stderr, flush=True)
    meta, sets, gl, _ = TT.tie_groups(a.gtf, a.bam, a.tab, a.threads)
    say('tie groups')
    grp = {g: k for k, v in gl.items() for g in v}
    _G.update(a=a, meta=meta)
    B = pysam.AlignmentFile(a.bam); todo = sorted({c for c, _ in E.G_GEX if c in B.references}, key=lambda c: -B.get_reference_length(c)); B.close()
    par = a.threads > 1 and len(todo) > 1; ctx = multiprocessing.get_context('fork')
    if par:          # one contig per task, largest first; a worker is replaced after each contig so that its memory is returned
        with ctx.Pool(min(a.threads, len(todo)), maxtasksperchild=1) as pool: parts = pool.map(_contig, todo, chunksize=1)
    else: parts = [_contig(c) for c in todo]
    reads = set(); prim = collections.defaultdict(list); res = {}; later = []
    for seen, pr, rs, sec, lt in parts: reads |= seen; prim.update(pr); res.update(rs); later += lt
    say('contigs (slowest: ' + ', '.join(f'{c} {x[3]:.0f} s' for x, c in sorted(zip(parts, todo), key=lambda t: -t[0][3])[:3]) + ')')
    later.sort(key=lambda j: (-len(j[3]), j[0], j[1]))          # the isoforms of deep loci, largest first
    if par and later:
        with ctx.Pool(min(a.threads, len(later))) as pool: done = pool.map(_isoform, later, chunksize=1)
    else: done = [_isoform(j) for j in later]
    for (g, ci, *_), (sq, ed) in zip(later, done): res[g][0].extend(sq); res[g][1].extend((ci, l) for l in ed)
    for g in {j[0] for j in later}: res[g][0].sort(key=lambda t: t[0]); res[g][1].sort(key=lambda t: t[0])          # back in isoform order (stable: the sequences of one isoform keep theirs)
    say(f'{len(later)} large isoforms of deep loci')
    cands = []; cells = collections.defaultdict(list); dump = []; pats = collections.defaultdict(list); edited = []
    for g in sorted(res):          # the order of the serial pass: loci by name, isoforms, sequences as decided
        for ci, rset, pat, line in res[g][0]: cands.append(((g, ci), rset)); cells[g].append(ci); pats[(g, ci)].append(pat); dump.append(line)
        edited += [l for _, l in res[g][1]]
    if a.dump:
        with open(a.dump, 'w') as w: w.write('locus\tisoform\tisoform_reads\treads\talleles\tsites_covered\tp\tread_names\n'); w.writelines(dump)
    if a.editing:
        with open(a.out + '.editing.tsv', 'w') as w: w.write('locus\tisoform\tchrom\tsite\tstrand\treads_with_G\treads_of_the_other_form\n'); w.writelines(edited)
    n = count_classes(cands); out = collections.defaultdict(list)
    say('classes')
    for g in sorted(set(reads) | set(prim)): out[grp.get(g, g)].append(g)
    flagged = 0
    with open(a.out + '.tmp', 'w') as w:
        w.write('group\tloci\tn_loci\tslots\tsequences\tflag\tprimaries\tper_locus' + ('\tprimary_names' if a.names else '') + '\n')
        for k in sorted(out):
            ls = out[k]; nl = len(gl.get(k, ls)); per = [(g, ci, *n[(g, ci)]) for g in ls for ci in sorted(set(cells[g]))]
            if a.count == 'conflicts': per = [(g, ci, max_conflict(pats[(g, ci)]), m) for g, ci, _, m in per]
            s, sl = max(((x[2], 2 * x[3]) for x in per), key=lambda v: (v[0] - v[1], v[0]), default=(0, 2)); f = int(s > sl); flagged += f
            w.write(f"{k}\t{','.join(ls)}\t{nl}\t{sl}\t{s}\t{f}\t{sum(len(prim[g]) for g in ls)}\t{','.join(f'{g}:{ci}:{m}' for g, ci, m, _ in per) or '.'}" + ('\t' + ','.join(q for g in ls for q in prim[g]) if a.names else '') + '\n')
    os.replace(a.out + '.tmp', a.out)
    say('written')
    print(f'locus_sequences: {len(out)} groups, {flagged} with more sequences than two per locus -> {a.out}')

if __name__ == '__main__': main()
