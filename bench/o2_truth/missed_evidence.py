#!/usr/bin/env python3
"""Annotated intron chains the assembly lacks: what the long reads show for each (register 2005, descriptive, no bar).

    missed_evidence.py ANNOTATION.gtf BAM ASSEMBLY.gtf OUT.tsv [POLISH_REASONS.tsv] [--threads N]

Every alignment record is read (primary, secondary, supplementary); a read has no strand here. Per missed chain, the FIRST
class that applies:
  exact         a primary record, mapping quality >= 1, has exactly the chain
  exact_mapq0   only primary records of mapping quality 0 have it
  exact_second  only secondary / supplementary records have it
  near          a primary record has the same number of introns, every junction within 10 bp (junction correction)
  stitch_intron every intron is in a primary record, and compatible partial reads (a contiguous run of the chain, not
                running into the neighbouring intron) tile the chain, each sharing >= 1 intron with the next (extension)
  stitch_exon   the same, but two partial reads only meet inside an exon
  recombine     every intron is in a primary record, no tiling: the introns come from reads of other isoforms
  intron_second every intron is in some record, at least one only in secondary / supplementary records
  part          some introns are in no record; `missing_where` (5p / 3p / both ends / internal, transcript orientation) and
                `missing_kind` (near = a read intron within 10 bp at both ends; one_end = donor or acceptor used with
                another partner; none) say what would have to be invented
  none          no intron is in any record; `locus_reads` says whether any primary record overlaps the chain's span"""
import sys, os, collections, multiprocessing
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import thin_isoforms as T
FUZZ = 10
G = {}

def tile(runs, n, shared):
    """Fewest runs (start, end) covering introns 0..n, 0 if none; shared = consecutive runs must share an intron."""
    reach = used = 0
    while reach < n:
        best = max((e for s, e in runs if s <= reach - (1 if shared and reach else 0) and e > reach), default=None)
        if best is None: return 0
        reach = best; used += 1
    return used

def where(sup, strand):
    """Place of the unsupported introns in transcript orientation; sup has at least one True and one False."""
    if strand == '-': sup = sup[::-1]
    a = sup.index(True); b = len(sup) - 1 - sup[::-1].index(True)
    if not all(sup[a:b + 1]): return 'internal'
    return 'both ends' if a and b < len(sup) - 1 else '5p' if a else '3p'

def scan(contig):
    import pysam
    want = G['by'].get(contig)
    if not want: return []
    chs = list(want); idx = collections.defaultdict(list); fuzzy = collections.defaultdict(list)
    for m, ch in enumerate(chs):
        fuzzy[(len(ch), ch[0][0] // 64)].append(m)
        for k, i in enumerate(ch): idx[i].append((m, k))
    ip = collections.Counter(); ia = collections.Counter(); ex = collections.defaultdict(collections.Counter)
    near = collections.Counter(); runs = collections.defaultdict(set); other = collections.Counter()
    bam = pysam.AlignmentFile(G['bam'])
    for r in bam.fetch(contig):
        if r.is_unmapped or 'N' not in r.cigarstring: continue
        ch = []; p = r.reference_start
        for o, k in r.cigartuples:
            if o == 3: ch.append((p, p + k))
            if o in (0, 2, 3, 7, 8): p += k
        ch = tuple(ch); prim = not (r.is_secondary or r.is_supplementary)
        for i in ch: (ip if prim else ia)[i] += 1
        if ch in want: ex['sec' if not prim else 'p' if r.mapping_quality >= 1 else 'p0'][ch] += 1
        if not prim: continue
        part = set()
        for m, k in idx.get(ch[0], ()):
            c = chs[m]
            if len(ch) < len(c) and c[k:k + len(ch)] == ch and (k == 0 or r.reference_start >= c[k - 1][1] - FUZZ) and (k + len(ch) == len(c) or p <= c[k + len(ch)][0] + FUZZ):
                runs[m].add((k, k + len(ch))); part.add(m)
        for m in {m for i in ch for m, _ in idx.get(i, ())}:
            if m not in part and chs[m] != ch: other[m] += 1
        for d in (-1, 0, 1):
            for m in fuzzy.get((len(ch), ch[0][0] // 64 + d), ()):
                if chs[m] != ch and all(abs(x[0] - y[0]) <= FUZZ and abs(x[1] - y[1]) <= FUZZ for x, y in zip(ch, chs[m])): near[m] += 1
    don = {i[0] for i in ip}; acc = {i[1] for i in ip}; nb = collections.defaultdict(list)
    for i in ip: nb[i[0] // 16].append(i)
    rows = []
    for m, ch in enumerate(chs):
        n = len(ch); e = {k: ex[k][ch] for k in ('p', 'p0', 'sec')}; sp = [ip[i] > 0 for i in ch]; sa = [ip[i] + ia[i] > 0 for i in ch]
        ts = tile(runs[m], n, True) if all(sp) else 0; te = tile(runs[m], n, False) if all(sp) and not ts else 0
        mw = mk = lr = '.'
        if e['p']: k = 'exact'
        elif e['p0']: k = 'exact_mapq0'
        elif e['sec']: k = 'exact_second'
        elif near[m]: k = 'near'
        elif ts: k = 'stitch_intron'
        elif te: k = 'stitch_exon'
        elif all(sp): k = 'recombine'
        elif all(sa): k = 'intron_second'
        elif any(sa):
            k = 'part'; mw = where(sa, want[ch]); kinds = set()
            for i in (i for i, s in zip(ch, sa) if not s):
                if any(abs(x[0] - i[0]) <= FUZZ and abs(x[1] - i[1]) <= FUZZ for d in (-1, 0, 1) for x in nb.get(i[0] // 16 + d, ())): kinds.add('near')
                elif i[0] in don or i[1] in acc: kinds.add('one_end')
                else: kinds.add('none')
            mk = 'none' if 'none' in kinds else 'one_end' if 'one_end' in kinds else 'near'  # the hardest missing intron names the chain
        else:
            k = 'none'; lr = int(any(not (r.is_secondary or r.is_supplementary) for r in bam.fetch(contig, ch[0][0], ch[-1][1])))
        rows.append((contig, want[ch], n, f'{ch[0][0]}-{ch[-1][1]}', k, e['p'], e['p0'], e['sec'], near[m], sum(sp), sum(sa), min(ip[i] for i in ch),
                     max((b - a for a, b in runs[m]), default=0), ts or te, other[m], mw, mk, lr, ','.join(f'{a}-{b}' for a, b in ch)))
    return rows

COLS = 'contig strand introns span class exact_primary exact_mapq0 exact_secondary near_reads introns_in_primary introns_in_any min_intron_reads longest_partial_run tiling_reads other_isoform_reads missing_where missing_kind locus_reads reason chain'.split()
ORDER = ['exact', 'exact_mapq0', 'exact_second', 'near', 'stitch_intron', 'stitch_exon', 'recombine', 'intron_second', 'part', 'none']

def main(argv):
    thr = 32
    if '--threads' in argv: k = argv.index('--threads'); thr = int(argv[k + 1]); del argv[k:k + 2]
    gtf, bam, asm_p, out = argv[:4]; reasons = argv[4] if len(argv) > 4 else None
    import pysam
    ann = T.chains_gtf(gtf); asm = T.chains_gtf(asm_p); by = collections.defaultdict(dict)
    for c, s, ch in ann - asm: by[c][ch] = s
    G.update(bam=bam, by=by); refs = [c for c in pysam.AlignmentFile(bam).references if c in by]
    with multiprocessing.get_context('fork').Pool(thr) as pool: res = pool.map(scan, refs, chunksize=1)
    why = {}
    if reasons:
        for l in list(open(reasons))[1:]:
            t, c, s, exs, n, rule = l.rstrip('\n').split('\t')[:6]; e = [tuple(map(int, x.split('-'))) for x in exs.split(',')]
            if len(e) > 1: why.setdefault((c, tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1))), rule)
    C = collections.Counter(); sub = collections.Counter(); n = 0
    with open(out + '.tmp', 'w') as w:
        w.write('\t'.join(COLS) + '\n')
        for rows in res:
            for r in rows:
                ch = tuple(tuple(map(int, x.split('-'))) for x in r[-1].split(',')); y = why.get((r[0], ch), 'no candidate'); n += 1
                w.write('\t'.join(map(str, r[:-1] + (y, r[-1]))) + '\n'); C[r[4]] += 1
                if r[4] == 'exact': sub[('exact', ('1 read' if r[5] == 1 else '2 or more reads') + ', ' + y)] += 1
                if r[4] in ('stitch_intron', 'stitch_exon'): sub[(r[4], f'{min(r[13], 4)}{"+" if r[13] >= 4 else ""} reads tile it')] += 1
                if r[4] == 'part': sub[('part', f'missing at {r[15]}, {r[16]}')] += 1
                if r[4] == 'none': sub[('none', 'primary reads overlap the span' if r[17] else 'no primary read at the locus')] += 1
    os.replace(out + '.tmp', out)
    on = sum(len(v) for c, v in by.items() if c in refs)
    print(f'annotated spliced chains {len(ann)}; in the assembly {len(ann & asm)}; missed {len(ann - asm)} ({on} on contigs of the BAM)')
    print('class\tchains\tshare of missed')
    for k in ORDER:
        print(k, C[k], f'{C[k] / max(n, 1):.3f}', sep='\t')
        for (a, b), v in sorted(sub.items(), key=lambda x: -x[1]):
            if a == k: print('    ' + b, v, f'{v / max(n, 1):.3f}', sep='\t')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert tile({(0, 2), (1, 4)}, 4, True) == 2 and tile({(0, 2), (2, 4)}, 4, True) == 0 and tile({(0, 2), (2, 4)}, 4, False) == 2 and tile({(1, 4)}, 4, False) == 0
        assert where([False, True, True], '+') == '5p' and where([False, True, True], '-') == '3p' and where([True, False, True], '+') == 'internal' and where([False, True, False], '+') == 'both ends'
        print('missed_evidence selftest ok')
    else: main(sys.argv[1:])
