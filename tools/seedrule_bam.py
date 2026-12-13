#!/usr/bin/env python3
"""A BAM for the question "one rule for seeding loci, another for assembling transcripts" (register 2143).

    seedrule_bam.py IN.bam AS_TABLE OUT.bam --mode strict|two [--mapq 40] [--gap 0] [--ratio 0.99] [--threads N]

SEEDS (both modes): a primary or supplementary record with mapping quality > --mapq, and every record (primary or
secondary) of a read with an exact tie on `ms` (as_table: second ms = best ms) whose own `ms` is that best.
--gap G (row 2241, user 2026-12-09): a tie is a second place within G of the best `ms`, and every record within G of the
best is a seed (G = 3: about one differing site; such reads are still contested between their places).
  strict  only the seeds are written: one rule for seeding and for assembling.
  two     the seeds, plus SUPPORT: any other primary / supplementary record, and any other secondary with
          AS >= --ratio x the read's best AS, when at least 50 of its bases lie where a seed is placed and each of
          its introns is an intron of a seed there (the test of pool_bam's `own` rule, with seeds as the anchor).
--repick (register row 2329, opt-in, strict mode): a read tied between places is re-placed when the copy labels' own evidence
  says so, and only then. CLEAR read = a primary with no other alignment within 10 ms (score table). A tied read whose
  primary has the read's best ms moves when NO clear read shares an aligned base with its primary and clear reads do with
  another of its tied alignments: to the one with the largest (clear reads + 0.5) x exp(-ms below the best). That alignment
  is written as the read's primary and the read's other alignments are left out; every other read is as without the flag.
  The moves are listed in OUT.bam.repick.tsv (read, contig, start, end, clear reads there). One more pass over the BAM.
Assemble the result with `--seed-pool all`. Unlike pool_bam.py this DROPS primary records, so it is a separate tool."""
import sys, os, argparse, collections, multiprocessing
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'copies_families'))
from pool_bam import junctions
G = {}

def load(tab, bam):
    """read -> (best AS, best ms or None when the read has no exact ms tie, no other alignment within 10 ms)"""
    best = {}
    for l in open(tab):
        if l[0] == '#':
            if 'bam_bytes=' in l and int(l.split('bam_bytes=')[1].split()[0]) != os.path.getsize(bam): sys.exit(f'seedrule_bam: {tab} is not the table of {bam}')
            continue
        f = l.split('\t', 9)
        best[f[0]] = (int(f[1]), int(f[6]) if f[3] != '1' and int(f[7]) >= int(f[6]) - G.get('gap', 0) else None, f[3] == '1' or int(f[7]) < int(f[6]) - 10)      # [2]: clear (--repick)
    return best

def is_seed(r, b):
    if not r.is_secondary and r.mapping_quality > G['mapq']: return True
    return b is not None and b[1] is not None and r.has_tag('ms') and r.get_tag('ms') >= b[1] - G.get('gap', 0)

def tied_records(job):
    """--repick, pass 1, one contig: the seed records of the reads with a tie -> [(read, ms, contig, start, end, is primary, exons, introns)]"""
    import pysam
    contig = job[1]; best = G['best']; out = []
    for r in pysam.AlignmentFile(G['bam']).fetch(contig):
        b = best.get(r.query_name)
        if b is None or b[1] is None or r.is_supplementary or not r.has_tag('ms') or r.get_tag('ms') < b[1] - G['gap']: continue
        out.append((r.query_name, r.get_tag('ms'), contig, r.reference_start, r.reference_end, not r.is_secondary) + RP.parts(r))
    return out

def clear_counts(job):
    """--repick, pass 2, one contig: cands [(key, exons)] -> [(key, clear reads sharing an aligned base)]; only the candidates' spans are read"""
    import pysam
    contig, cands = job; best = G['best']; idx = RP.Index(); B = pysam.AlignmentFile(G['bam']); merged = []; end = -1
    for s, e in sorted((ex[0][0], ex[-1][1]) for _, ex in cands):
        if merged and s <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], e)
        else: merged.append([s, e])
    for s, e in merged:
        for r in B.fetch(contig, s, e):
            b = best.get(r.query_name)      # a read that starts before the last span's end was read with that span
            if r.is_secondary or r.is_supplementary or b is None or not b[2] or r.reference_start < end: continue
            idx.add(contig, *RP.parts(r))
        end = e
    return [(k, idx.count(contig, ex, frozenset())) for k, ex in cands]

def repick(threads):
    """-> {read: (contig, start, end, clear reads there)} of the reads that move (see --repick)"""
    import pysam
    refs = list(pysam.AlignmentFile(G['bam']).references); R = collections.defaultdict(list); cont = {}; jobs = collections.defaultdict(list)
    with multiprocessing.get_context('fork').Pool(threads) as pool:
        for part in pool.map(tied_records, list(enumerate(refs)), chunksize=1):
            for x in part: R[x[0]].append(x[1:])
        for q, recs in R.items():
            P = next((r for r in recs if r[4]), None)
            if P is None or P[0] < G['best'][q][1]: continue      # an alignment with a higher ms tag: that primary is not arbitrary, it stays
            riv = [r for r in recs if r is not P and RP.other_place(r, P)]
            if riv: cont[q] = [P] + riv
        for q, cs in cont.items():
            for i, c in enumerate(cs): jobs[c[1]].append(((q, i), c[5]))
        ab = dict(kv for part in pool.map(clear_counts, sorted(jobs.items()), chunksize=1) for kv in part)
    moves = {}
    for q, cs in cont.items():
        n = [ab[(q, i)] for i in range(len(cs))]
        if RP.info(n) != 'clear reads at another place only': continue
        i = RP.choose([(c[4], c[0], k) for c, k in zip(cs, n)])
        if i: moves[q] = (cs[i][1], cs[i][2], cs[i][3], n[i])
    return moves

def work(job):
    import pysam, numpy as np
    i, contig = job; best = G['best']; B = pysam.AlignmentFile(G['bam']); part = f"{G['out']}.part.{i:06d}.bam"; n = [0, 0, 0]  # seeds, support, dropped
    d = np.zeros(B.get_reference_length(contig) + 2, dtype=np.int32); own = set()
    if G['mode'] == 'two':
        for r in B.fetch(contig):
            if is_seed(r, best.get(r.query_name)):
                for x, y in r.get_blocks(): d[x] += 1; d[y] -= 1
                own.update(junctions(r))
        np.cumsum(d, out=d); d = (d >= 1).astype(np.int32); np.cumsum(d, out=d)
    deep = np.concatenate(([0], d)); mv = G.get('moves') or {}; done = set()
    with pysam.AlignmentFile(part, 'wb', template=B) as w:
        for r in B.fetch(contig):
            m = mv.get(r.query_name)
            if m is not None and not r.is_supplementary:      # --repick: the re-placed read keeps one alignment, as its primary
                if (contig, r.reference_start, r.reference_end) != m[:3] or r.query_name in done: n[2] += 1; continue
                done.add(r.query_name); r.is_secondary = False; n[0] += 1; w.write(r); continue
            b = best.get(r.query_name)
            if is_seed(r, b): n[0] += 1
            elif G['mode'] == 'two' and (not r.is_secondary or (b is not None and r.has_tag('AS') and r.get_tag('AS') >= G['ratio'] * b[0])) \
                    and sum(int(deep[y] - deep[x]) for x, y in r.get_blocks()) >= 50 and all(j in own for j in junctions(r)): n[1] += 1
            else: n[2] += 1; continue
            w.write(r)
    return part, n

def run(bam, tab, out, mode, mapq=40, ratio=0.99, threads=1, gap=0, re_pick=False):
    import pysam
    G.update(gap=gap); G.update(bam=bam, out=out, mode=mode, mapq=mapq, ratio=ratio, best=load(tab, bam), moves=None)
    if re_pick:
        global RP
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'copies_truth')); import repick_primary as RP
        G['moves'] = repick(threads)
        with open(out + '.repick.tsv.tmp', 'w') as w:
            w.write('read\tcontig\tstart\tend\tclear_reads\n'); w.writelines(f'{q}\t{c}\t{s}\t{e}\t{k}\n' for q, (c, s, e, k) in sorted(G['moves'].items()))
        os.replace(out + '.repick.tsv.tmp', out + '.repick.tsv')
    refs = list(pysam.AlignmentFile(bam).references)
    with multiprocessing.get_context('fork').Pool(threads) as pool: res = pool.map(work, list(enumerate(refs)), chunksize=1)
    parts = [p for p, _ in res]; pysam.cat('-o', out + '.tmp', *parts)
    for p in parts: os.remove(p)
    os.replace(out + '.tmp', out); pysam.index(out)
    n = [sum(x[k] for _, x in res) for k in range(3)]
    print(f'seedrule_bam ({mode}, MAPQ > {mapq}, ms gap {gap}, ratio {ratio}): seeds {n[0]}, support {n[1]}, dropped {n[2]}' + (f', re-placed reads {len(G["moves"])}' if re_pick else '') + f' -> {out}')
    return n

def selftest():
    import tempfile, pysam
    d = tempfile.mkdtemp(); bam = os.path.join(d, 'x.bam'); tab = os.path.join(d, 't.tsv')
    def rd(name, pos, flag, mq, AS, ms, cigar='100M'):
        r = pysam.AlignedSegment(); r.query_name = name; r.reference_id = 0; r.reference_start = pos; r.cigarstring = cigar; r.flag = flag; r.mapping_quality = mq; r.query_sequence = 'A' * 100
        r.set_tag('AS', AS); r.set_tag('ms', ms); return r
    recs = [rd('s', 100, 0, 60, 100, 100, '40M60N60M'),              # strong primary: seed
            rd('w', 100, 0, 30, 100, 100, '40M60N60M'),              # weak primary with the seed's intron: support
            rd('v', 100, 0, 30, 100, 100, '45M60N55M'),              # weak primary with another intron: dropped
            rd('u', 3000, 0, 30, 100, 100),                          # weak primary where no seed is: dropped
            rd('t', 5000, 0, 0, 100, 100), rd('t', 7000, 256, 0, 100, 100),   # exact tie: both records seed
            rd('n', 100, 256, 0, 99, 98, '40M60N60M'), rd('n', 8000, 0, 60, 100, 100),   # near-tied secondary on the seed: support
            rd('f', 110, 256, 0, 90, 90), rd('f', 8500, 0, 60, 100, 100)]     # far secondary: dropped
    recs.sort(key=lambda r: r.reference_start)
    with pysam.AlignmentFile(bam, 'wb', header={'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'c', 'LN': 9000}]}) as w:
        for r in recs: w.write(r)
    pysam.index(bam)
    row = lambda n, k, ms2: f'{n}\t100\t0\t{k}\tc\t100\t100\t{ms2}\t100\t0\n'
    open(tab, 'w').write('#as_table\n' + row('s', 1, 0) + row('w', 1, 0) + row('v', 1, 0) + row('u', 1, 0) + row('t', 2, 100) + row('n', 2, 98) + row('f', 2, 90))
    assert run(bam, tab, os.path.join(d, 'a.bam'), 'strict') == [5, 0, 5]
    assert run(bam, tab, os.path.join(d, 'b.bam'), 'two') == [5, 2, 3]
    assert run(bam, tab, os.path.join(d, 'c.bam'), 'strict', gap=2) == [6, 0, 4]      # n's secondary is 2 ms behind its best: a seed now
    assert sorted((r.query_name, r.reference_start) for r in pysam.AlignmentFile(os.path.join(d, 'b.bam'))) == [('f', 8500), ('n', 100), ('n', 8000), ('s', 100), ('t', 5000), ('t', 7000), ('w', 100)]
    # --repick: read p is tied between 1000 and 8800 (another place: more than 5 kb apart); clear reads lie at 8800 only -> its record
    # there becomes its primary and the one at 1000 is left out; with a clear read at 1000 as well nothing moves; without the flag neither
    def pool(extra, name, **kw):
        ex = [rd('p', 1000, 0, 0, 100, 100), rd('p', 8800, 256, 0, 100, 100)] + extra
        with pysam.AlignmentFile(bam, 'wb', header={'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'c', 'LN': 9000}]}) as w:
            for r in sorted(recs + ex, key=lambda r: r.reference_start): w.write(r)
        pysam.index(bam); open(tab, 'w').write('#as_table\n' + row('s', 1, 0) + row('w', 1, 0) + row('v', 1, 0) + row('u', 1, 0) + row('t', 2, 100) + row('n', 2, 98) + row('f', 2, 90) + row('p', 2, 100) + ''.join(row(r.query_name, 1, 0) for r in extra))
        n = run(bam, tab, os.path.join(d, name), 'strict', **kw); return n, sorted((r.reference_start, r.is_secondary) for r in pysam.AlignmentFile(os.path.join(d, name)) if r.query_name == 'p')
    c8 = [rd('c1', 8810, 0, 60, 100, 100), rd('c2', 8820, 0, 60, 100, 100)]
    assert pool(c8, 'e.bam', re_pick=True) == ([8, 0, 6], [(8800, False)]) and open(os.path.join(d, 'e.bam.repick.tsv')).read().split('\n')[1] == 'p\tc\t8800\t8900\t2'
    assert pool(c8 + [rd('c3', 1010, 0, 60, 100, 100)], 'g.bam', re_pick=True) == ([10, 0, 5], [(1000, False), (8800, True)])
    assert pool(c8, 'h.bam') == ([9, 0, 5], [(1000, False), (8800, True)])
    print('seedrule_bam selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    a = argparse.ArgumentParser(); a.add_argument('bam'); a.add_argument('tab'); a.add_argument('out'); a.add_argument('--mode', required=True, choices=('strict', 'two'))
    a.add_argument('--mapq', type=int, default=40); a.add_argument('--gap', type=int, default=0); a.add_argument('--ratio', type=float, default=0.99); a.add_argument('--threads', type=int, default=4); a.add_argument('--repick', action='store_true'); a = a.parse_args()
    if a.repick and a.mode != 'strict': sys.exit('seedrule_bam: --repick needs --mode strict')
    run(a.bam, a.tab, a.out, a.mode, a.mapq, a.ratio, a.threads, a.gap, a.repick)
