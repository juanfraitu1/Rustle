#!/usr/bin/env python3
"""Real copies removed from the reference of the reads' own individual: what is left, and can it be rescued (register 2004).

    missing_real.py regions COPIES.tsv ASSEMBLY.gtf OUT.bed OUT.gtf [MOVED_NEW.bam]
    missing_real.py score   HIDDEN.tsv MOVED_ORIG.bam MASKED.bam DET_MASKED.tsv DET_FULL.tsv DUMP_MASKED.tsv OUT_PREFIX
    missing_real.py rates   DET_REFERENCE_INDIVIDUAL.tsv DET_OTHER_INDIVIDUAL.tsv

regions: the spans of every family copy (and of the primaries of MOVED_NEW.bam) -> OUT.bed, and the genes of
  ASSEMBLY.gtf overlapping them -> OUT.gtf: the loci the detector reads; every read touching OUT.bed must be in its BAM.
score: a read BELONGS to a removed copy when its primary on the full reference (MOVED_ORIG.bam) has at least half of its
  aligned bases in the copy's span. On the reduced reference (MASKED.bam; detector outputs made with --names / --dump):
  per removed copy where its reads went and what they look like; a group is POSITIVE with >= 10 such primaries, NULL
  with none and >= 20 primaries; the BASELINE of a positive group is the flag, on the full reference, of the group
  holding most of its other reads; a copy is SEEN when a counted sequence has >= 5 reads, >= 80% of them its own; its
  representative read (median length) is written to OUT_PREFIX.rescued.fa with its identity to the removed copy and to
  the place it landed. Prints tables and one COUNTS line for pooling; OUT_PREFIX.copies.tsv has one row per copy.
rates: share of flagged groups by number of primaries (20-99, 100-499, 500+), and the second file's rate re-weighted to
  the first file's groups per bin."""
import sys, os, csv, bisect, statistics, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
csv.field_size_limit(1 << 40)
BINS = [20, 100, 500]

def merged(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out

def hits(m, a, b):
    """does [a, b) overlap a merged, sorted interval list"""
    i = bisect.bisect_right(m, [b - 1, 1 << 60]) - 1
    return i >= 0 and m[i][1] > a

def owner(blocks, spans):
    """blocks [(start, end)], spans [(start, end, name)] -> the span holding >= half of the blocks' bases, or None"""
    tot = sum(b - a for a, b in blocks); ov = collections.Counter()
    for a, b in blocks:
        for s, e, n in spans:
            if s < b and a < e: ov[n] += min(b, e) - max(a, s)
    n = max(ov, key=lambda k: (ov[k], k), default=None)
    return n if n is not None and 2 * ov[n] >= tot else None

def std_rate(a, b):
    """a, b {bin: (flagged, groups)} -> (rate of a, rate of b, rate of b re-weighted to a's groups per bin)"""
    r = lambda d: sum(f for f, _ in d.values()) / max(1, sum(n for _, n in d.values()))
    ok = [k for k in a if a[k][1] and b.get(k, (0, 0))[1]]
    return r(a), r(b), sum(a[k][1] * b[k][0] / b[k][1] for k in ok) / max(1, sum(a[k][1] for k in ok))

def regions(copies, gtf, obed, ogtf, bam=None):
    iv = collections.defaultdict(list); L = [l.rstrip('\n').split('\t') for l in open(copies)]; h = {k: i for i, k in enumerate(L[0])}
    for f in L[1:]: iv[f[h['chrom']]].append((int(f[h['locus_start']]) - 1, int(f[h['locus_end']])))
    if bam:
        import pysam
        for r in pysam.AlignmentFile(bam):
            if not (r.is_unmapped or r.is_secondary or r.is_supplementary): iv[r.reference_name].append((r.reference_start, r.reference_end))
    M = {c: merged(v) for c, v in iv.items()}
    with open(obed, 'w') as o: [o.write(f'{c}\t{max(0, a)}\t{b}\n') for c in sorted(M) for a, b in M[c]]
    span = {}; lines = collections.defaultdict(list)
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9: continue
        g = f[8].split('gene_id "')[1].split('"')[0]; lines[g].append(l); s = span.get(g, (f[0], 1 << 60, 0)); span[g] = (f[0], min(s[1], int(f[3]) - 1), max(s[2], int(f[4])))
    keep = [g for g, (c, a, b) in span.items() if c in M and hits(M[c], a, b)]
    with open(ogtf, 'w') as o: [o.writelines(lines[g]) for g in keep]
    print(f'regions {sum(map(len, M.values()))}; genes kept {len(keep)} of {len(span)}')

def det(p): return [(r['group'], int(r['flag']), r['primary_names'].split(',') if r['primary_names'] else []) for r in csv.DictReader(open(p), delimiter='\t')]

def score(hidden, orig, masked, dmask, dfull, dump, out):
    import pysam; from tag_census import auc
    H = list(csv.DictReader(open(hidden), delimiter='\t')); spans = collections.defaultdict(list)
    for r in H: spans[r['chrom']].append((int(r['start']) - 1, int(r['end']), r['copy']))
    origin = {}; O = {}; sec = collections.defaultdict(list)
    for r in pysam.AlignmentFile(orig):
        if r.is_unmapped or r.is_supplementary: continue
        if r.is_secondary: sec[r.query_name].append((r.reference_name, r.reference_start, r.reference_end)); continue
        c = owner(r.get_blocks(), spans.get(r.reference_name, ()))
        if c: origin[r.query_name] = c; O[r.query_name] = (r.get_tag('NM'), sum(b - a for a, b in r.get_blocks()))
    DM = det(dmask); grp = {q: i for i, (_, _, ns) in enumerate(DM) for q in ns}
    nh = [sum(q in origin for q in ns) for _, _, ns in DM]; pos = [i for i, n in enumerate(nh) if n >= 10]
    want = set(origin) | {q for i in pos for q in DM[i][2]}; M = {}; nsec = collections.Counter(); seqs = {}
    for r in pysam.AlignmentFile(masked, threads=4):
        q = r.query_name
        if q not in want or r.is_supplementary: continue
        if r.is_secondary: nsec[q] += 1; continue
        if r.is_unmapped: M[q] = None; continue
        ct = r.cigartuples; al = sum(b - a for a, b in r.get_blocks())
        M[q] = (r.reference_name, r.reference_start, r.reference_end, r.get_tag('NM'), al, max(ct[0][1] if ct[0][0] == 4 else 0, ct[-1][1] if ct[-1][0] == 4 else 0), r.query_length)
        if q in origin: seqs[q] = r.query_sequence
    nmkb = lambda q: 1000 * M[q][3] / max(1, M[q][4])
    # the detector on the full reference: baseline of each positive group
    DF = det(dfull); gfull = {q: i for i, (_, _, ns) in enumerate(DF) for q in ns}; base = {}
    for i in pos:
        c = collections.Counter(gfull[q] for q in DM[i][2] if q not in origin and q in gfull)
        if c: base[i] = DF[c.most_common(1)[0][0]][1]
    nul = [i for i, n in enumerate(nh) if n == 0 and len(DM[i][2]) >= 20]; nulf = [i for i, (_, _, ns) in enumerate(DF) if len(ns) >= 20]
    # sequences the detector counted: is one of them a removed copy's own
    seen = {}
    for r in csv.DictReader(open(dump), delimiter='\t'):
        S = r['read_names'].split(','); c = collections.Counter(origin[q] for q in S if q in origin)
        if c and len(S) >= 5:
            h, k = c.most_common(1)[0]
            if k >= 0.8 * len(S) and k > seen.get(h, (0,))[0]: seen[h] = (k, r['locus'], [q for q in S if origin.get(q) == h and M.get(q)])
    reads = collections.defaultdict(list)
    for q, c in origin.items(): reads[c].append(q)
    rows = []; fa = open(out + '.rescued.fa', 'w')
    for r in H:
        c = r['copy']; R = reads.get(c, []); mp = [q for q in R if M.get(q)]; pl = [q for q in mp if q in grp]; g = collections.Counter(grp[q] for q in pl)
        top, k = g.most_common(1)[0] if g else (None, 0)
        add = statistics.median(nmkb(q) - 1000 * O[q][0] / max(1, O[q][1]) for q in mp) if mp else float('nan')
        prior = sum(any(s[0] == M[q][0] and s[1] < M[q][2] and M[q][1] < s[2] for s in sec[q]) for q in mp)
        ids = ('nan', 'nan')
        if c in seen and seen[c][2]:
            S = sorted(seen[c][2], key=lambda q: M[q][6]); q = S[len(S) // 2]; ids = (f'{1 - O[q][0] / max(1, O[q][1]):.5f}', f'{1 - M[q][3] / max(1, M[q][4]):.5f}')
            fa.write(f'>{c} read={q} cluster_reads={seen[c][0]} landed={M[q][0]}:{M[q][1]}-{M[q][2]} identity_removed={ids[0]} identity_landed={ids[1]}\n{seqs[q]}\n')
        rows.append(dict(copy=c, family=r['family'], reads=len(R), unmapped=len(R) - len(mp), clipped100=sum(M[q][5] >= 100 for q in mp), placed=len(pl), top_share=k / max(1, len(pl)),
                         landed_on_old_secondary=prior, added_per_kb=add, flagged=DM[top][1] if top is not None else 0, baseline=base.get(top, 'NA') if top is not None else 'NA',
                         seen=int(c in seen), cluster_reads=seen.get(c, (0,))[0], identity_removed=ids[0], identity_landed=ids[1]))
    fa.close()
    with open(out + '.copies.tsv', 'w') as o:
        w = csv.DictWriter(o, list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
    T = lambda k: sum(r[k] for r in rows); n = T('reads'); mapped = n - T('unmapped')
    print(f"removed copies {len(rows)}, with >= 1 read {sum(r['reads'] > 0 for r in rows)}; their reads {n}: unmapped {T('unmapped')} ({T('unmapped') / max(1, n):.3f}), clipped >= 100 {T('clipped100')} ({T('clipped100') / max(1, mapped):.3f} of mapped), "
          f"at a locus the detector reads {T('placed')} ({T('placed') / max(1, mapped):.3f}), landed where the read had a secondary before {T('landed_on_old_secondary')} ({T('landed_on_old_secondary') / max(1, mapped):.3f})")
    big = [r for r in rows if r['placed'] >= 20]; cls = lambda r: 'under 1' if r['added_per_kb'] < 1 else '1 to 10' if r['added_per_kb'] < 10 else '10 or more'
    print('copies with >= 20 placed reads, by added differences per kb\nclass\tcopies\tmedian top share\tflagged\tseen')
    for k in ('under 1', '1 to 10', '10 or more'):
        v = [r for r in big if cls(r) == k]
        print(f"{k}\t{len(v)}\t{statistics.median(r['top_share'] for r in v) if v else float('nan'):.2f}\t{sum(r['flagged'] for r in v)}\t{sum(r['seen'] for r in v)}")
    d = [r for r in big if r['added_per_kb'] >= 1]; pf = sum(DM[i][1] for i in pos); bf = sum(base.values()); new = sum(DM[i][1] and not base.get(i, 0) for i in pos)
    hid = [q for i in pos for q in DM[i][2] if q in origin and M.get(q)]; res = [q for i in pos for q in DM[i][2] if q not in origin and M.get(q)]
    for nm, f in (('differences per kb', nmkb), ('largest clip', lambda q: M[q][5]), ('secondaries', lambda q: nsec[q])):
        print(f'AUC removed-copy read v other read in positive groups, {nm}: {auc([f(q) for q in hid], [f(q) for q in res]):.3f}')
    print(f"positive groups {len(pos)}: flagged {pf}; with a baseline {len(base)}: flagged on the full reference {bf}; newly flagged {new}")
    print(f"null groups on the reduced reference {len(nul)}: flagged {sum(DM[i][1] for i in nul)}; groups >= 20 primaries on the full reference {len(nulf)}: flagged {sum(DF[i][1] for i in nulf)}")
    print(f"copies >= 20 placed reads and >= 1 added difference per kb {len(d)}: seen {sum(r['seen'] for r in d)}")
    sh = sorted(r['cluster_reads'] / r['placed'] for r in d if r['seen']); print(f"seen copies: the cluster holds a median {sh[len(sh) // 2] if sh else float('nan'):.3f} of the copy's placed reads; positive groups with no other read on the full reference {len(pos) - len(base)}")
    print(f"COUNTS pos={len(pos)} pos_flag={pf} base={len(base)} base_flag={bf} new={new} null={len(nul)} null_flag={sum(DM[i][1] for i in nul)} full={len(nulf)} full_flag={sum(DF[i][1] for i in nulf)} "
          f"dist={len(d)} dist_seen={sum(r['seen'] for r in d)} reads={n} unmapped={T('unmapped')} clipped={T('clipped100')} placed={T('placed')} prior={T('landed_on_old_secondary')}")

def rates(a, b):
    tab = []
    for p in (a, b):
        d = collections.defaultdict(lambda: [0, 0])
        for _, f, ns in det(p):
            if len(ns) >= BINS[0]: k = bisect.bisect_right(BINS, len(ns)); d[k][0] += f; d[k][1] += 1
        tab.append({k: tuple(v) for k, v in d.items()})
    print('primaries\treference individual: flagged / groups\tother individual: flagged / groups')
    for k, nm in ((1, '20-99'), (2, '100-499'), (3, '500+')): print(nm + ''.join(f"\t{t.get(k, (0, 0))[0]} / {t.get(k, (0, 0))[1]} ({t.get(k, (0, 0))[0] / max(1, t.get(k, (0, 0))[1]):.3f})" for t in tab))
    ra, rb, rs = std_rate(*tab); print(f'rate: reference individual {ra:.4f}, other {rb:.4f}, other re-weighted to the reference individual\'s bins {rs:.4f}; ratio {rs / max(1e-9, ra):.2f}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        m = merged([(5, 9), (1, 3), (8, 12)]); assert m == [[1, 3], [5, 12]] and hits(m, 3, 5) is False and hits(m, 2, 4) and hits(m, 11, 20) and not hits(m, 12, 20)
        assert owner([(0, 10), (20, 30)], [(0, 12, 'a'), (25, 40, 'b')]) == 'a' and owner([(0, 10), (20, 30)], [(25, 40, 'b')]) is None
        ra, rb, rs = std_rate({1: (1, 10), 2: (5, 10)}, {1: (2, 10), 2: (5, 30)}); assert abs(ra - 0.3) < 1e-9 and abs(rs - (10 * 0.2 + 10 / 6) / 20) < 1e-9
        print('missing_real selftest ok'); sys.exit()
    {'regions': regions, 'score': score, 'rates': rates}[sys.argv[1]](*sys.argv[2:])
