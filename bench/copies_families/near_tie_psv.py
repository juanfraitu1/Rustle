#!/usr/bin/env python3
"""row 2440: assign near-tied reads to a copy by the PSVs the sample confirms (pileup of uniquely placed reads).

    near_tie_psv.py SEL.bam FULL.bam TIES.tsv.gz OUT.tsv [THREADS]      |      near_tie_psv.py --selftest

SEL.bam   every record of the reads to assign (as given to neutral_truth.py score: loci are built the same way, so a pick is
          the truth's locus index). FULL.bam  the run's BAM (indexed, --eqx), for the pileups. TIES.tsv.gz  the run's tie table:
          a read listed there is not uniquely placed and stays out of every pileup.
Per read: candidates = loci with AS >= best - 10. Distinguishing read positions = covered by every candidate's best record as
= or X, with at least one = and one X. Arms:
  ref     the read votes for each candidate whose record says = there (the reference base; no pileup)
  pileup  only positions where every candidate's reference position has a sample base (>= 2 unique reads, >= 0.90 agree)
          and the sample bases are not all equal; the read votes for each candidate whose sample base is the read's base
A read is assigned to the candidate leading the next by >= 2 votes, else abstains (reason: no_position / none_confirmed / margin).
OUT.tsv: read, candidates, primary, ref_pick, pileup_pick, ref_reason, pileup_reason, positions, confirmed
"""
import collections, gzip, multiprocessing, os, sys

COMP = str.maketrans('ACGTN', 'TGCAN')
MARGIN, MINREAD, AGREE, MAXDEPTH, BAND = 2, 2, 0.90, 300, int(os.environ.get('NEAR_TIE_BAND_WIDTH', 10))   # row 2444 step 15: wider band for separated reads
BAND_BY = os.environ.get('NEAR_TIE_BAND', 'AS')   # row 2444: 'ms' = the tie table's band (row 2440 ran AS)
POST, EFLOOR = 0.99, 0.0005
HET_VCF = os.environ.get('HET_VCF')                 # row 2444 goal 3 M5h: the sample's own phased calls; their heterozygous sites do not vote                          # row 2444 M5: posterior to assign, floor of the read's error rate
EQ, DIFF = 7, 8   # pysam cigar codes for = and X


def loci_with_records(recs):
    """neutral_truth.loci_of with each locus's best-AS record kept: recs = pysam records in file order"""
    out = []
    for r in sorted(recs, key=lambda r: -r.get_tag('AS')):
        c, st, s, e = r.reference_name, '-' if r.is_reverse else '+', r.reference_start, r.reference_end
        for L in out:
            if L['chrom'] == c and L['strand'] == st and L['s'] < e and s < L['e']:
                L['s'] = min(L['s'], s); L['e'] = max(L['e'], e); L['primary'] |= not r.is_secondary; L['ms'] = max(L['ms'], r.get_tag('ms')); break
        else:
            out.append(dict(chrom=c, strand=st, s=s, e=e, AS=r.get_tag('AS'), ms=r.get_tag('ms'), primary=not r.is_secondary, rec=r))
    return out


def read_map(cigar, ref_start, reverse, length):
    """{forward read position: (reference position, is_match)} over = / X columns; length = full read length (hard clips in)"""
    out = {}; q = 0; t = ref_start
    for op, n in cigar:
        if op in (EQ, DIFF):
            for k in range(n):
                f = q + k if not reverse else length - 1 - (q + k)
                out[f] = (t + k, op == EQ)
            q += n; t += n
        elif op in (1, 4, 5): q += n            # I, S, H consume the read
        elif op in (2, 3): t += n               # D, N consume the reference
        elif op == 0: raise ValueError('M in CIGAR: needs --eqx')
    return out


def distinguishing(maps):
    """positions covered by every map, with both a match and a mismatch among them"""
    common = set(maps[0]).intersection(*maps[1:])
    return sorted(p for p in common if len({m[p][1] for m in maps}) == 2)


def vote(cands, pos, maps, base_of):
    """base_of(candidate index, forward position) -> True if that candidate takes the read's vote there, None if unusable"""
    v = collections.Counter(); used = 0
    for p in pos:
        b = [base_of(i, p) for i in range(len(cands))]
        if None in b: continue
        used += 1
        for i, x in enumerate(b):
            if x: v[i] += 1
    if not pos: return None, 'no_position', used
    if not used: return None, 'none_confirmed', used
    top = (v.most_common(2) + [(None, 0), (None, 0)])[:2]   # no vote at all (read base matches no copy) -> margin
    if top[0][0] is not None and top[0][1] - top[1][1] >= MARGIN: return cands[top[0][0]], 'assigned', used
    return None, 'margin', used


def likelihood(cands, pos, maps, err):
    """row 2444 M5: posterior of each candidate from the read's = / X at the positions where the candidates' records disagree,
    with the read's own error rate; flat prior. -> (candidate or None, top posterior)"""
    import math
    if not pos: return None, 1.0 / len(cands)
    lm, lx = math.log(1 - err), math.log(err / 3)
    ll = [sum(lm if m[p][1] else lx for p in pos) for m in maps]
    top = max(ll); z = sum(math.exp(x - top) for x in ll); post = [math.exp(x - top) / z for x in ll]
    k = max(range(len(cands)), key=lambda i: post[i])
    return (cands[k] if post[k] >= POST else None), post[k]


def credible_set(cands, pos, maps, err):
    """row 2444 M6: the fewest candidates, highest posterior first, whose posteriors sum to >= POST (all candidates if no position)"""
    import math
    if not pos: return list(cands)
    lm, lx = math.log(1 - err), math.log(err / 3)
    ll = [sum(lm if m[p][1] else lx for p in pos) for m in maps]
    top = max(ll); z = sum(math.exp(x - top) for x in ll); post = sorted(((math.exp(x - top) / z, c) for x, c in zip(ll, cands)), reverse=True)
    out, acc = [], 0.0
    for p_, c in post:
        out.append(c); acc += p_
        if acc >= POST: break
    return sorted(out)


EDGE, XWIN = 20, 5   # row 2444 M7: read bases trimmed at each record end; an X with another X this close = misaligned stretch


def usable(m):
    """row 2444 M7: positions of one record's read map that may vote (see PREREG step 3)"""
    import bisect
    if not m: return set()
    lo, hi = min(m), max(m); xs = sorted(p for p, (_, eq) in m.items() if not eq)
    def clustered(p):
        i = bisect.bisect_left(xs, p - XWIN); j = bisect.bisect_right(xs, p + XWIN)
        return j - i >= 2
    return {p for p in xs if lo + EDGE <= p <= hi - EDGE and not clustered(p)}, lo, hi


def pairwise_set(cands, maps, err):
    """row 2444 M7: drop each candidate that some other candidate beats by LLR >= log(99) on the positions both may use"""
    import math
    w = math.log((1 - err) / (err / 3)); cut = math.log(99)
    U = [usable(m) if m else (set(), 0, -1) for m in maps]
    out = set()
    for i in range(len(cands)):
        xi, loi, hii = U[i]
        for j in range(i + 1, len(cands)):
            xj, loj, hij = U[j]; lo, hi = max(loi, loj) + EDGE, min(hii, hij) - EDGE; llr = 0.0
            for p in xi | xj:
                if not (lo <= p <= hi) or p not in maps[i] or p not in maps[j]: continue
                ei, ej = maps[i][p][1], maps[j][p][1]
                if ei == ej: continue
                if (not ei and p not in xi) or (not ej and p not in xj): continue   # the X side is a clustered / edge X
                llr += w if ei else -w
            if llr >= cut: out.add(j)
            elif llr <= -cut: out.add(i)
    S = [c for k, c in enumerate(cands) if k not in out]
    return S or list(cands)


G = {}


def pile_init(bam, tied):
    import pysam
    G['bam'] = pysam.AlignmentFile(bam); G['tied'] = tied


def pile(job):
    """job = (chrom, start, end, positions) -> {(chrom, pos): base or None}"""
    c, s, e, want = job; out = {}; want = set(want)
    for col in G['bam'].pileup(c, s, e, truncate=True, max_depth=MAXDEPTH * 20, min_base_quality=0, stepper='nofilter', ignore_orphans=False):
        p = col.reference_pos
        if p not in want: continue
        n = collections.Counter(); k = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or pr.is_del or pr.is_refskip or a.query_name in G['tied']: continue
            n[a.query_sequence[pr.query_position].upper()] += 1; k += 1
            if k >= MAXDEPTH: break
        tot = sum(n.values()); b, m = (n.most_common(1)[0] if n else (None, 0))
        out[(c, p)] = b if tot >= MINREAD and m >= AGREE * tot else None
    return out


def jobs_of(positions, gap=1000):
    by = collections.defaultdict(list)
    for c, p in positions: by[c].append(p)
    for c, ps in by.items():
        ps.sort(); a = ps[0]; cur = [a]
        for p in ps[1:]:
            if p - cur[-1] > gap:
                yield (c, cur[0], cur[-1] + 1, cur); cur = []
            cur.append(p)
        yield (c, cur[0], cur[-1] + 1, cur)


HET = set()


def load_het(path):
    """heterozygous sites of a VCF (GT with two different alleles) -> {(chrom, 0-based pos)}"""
    out = set()
    for l in (gzip.open(path, 'rt') if path.endswith('.gz') else open(path)):
        if l[0] == '#': continue
        f = l.split('\t', 10)
        if len(f) < 10: continue
        gt = f[9].strip().split(':', 1)[0].replace('|', '/').split('/')
        if len(gt) == 2 and gt[0] != gt[1] and '.' not in gt: out.add((f[0], int(f[1]) - 1))
    return out


def main(sel, full, ties, out, threads=1):
    import pysam
    if HET_VCF: HET.update(load_het(HET_VCF)); print(f'{HET_VCF}: {len(HET)} heterozygous sites do not vote in M5h')
    tied = set()
    with gzip.open(ties, 'rt') as f:
        for l in f:
            if l[0] != '#' and not l.startswith('read\t'): tied.add(l.split('\t', 1)[0])
    recs = collections.defaultdict(list)
    for r in pysam.AlignmentFile(sel, check_sq=False):
        if not r.is_unmapped and not r.is_supplementary: recs[r.query_name].append(r)
    R = {}; need = set()
    for q, rs in recs.items():
        L = loci_with_records(rs); key = 'ms' if BAND_BY == 'ms' else 'AS'; best = max(x[key] for x in L)
        cands = [i for i, x in enumerate(L) if x[key] >= best - BAND]
        prim = next((i for i, x in enumerate(L) if x['primary']), None)
        pr = next((r for r in rs if not r.is_secondary), None)
        if len(cands) < 2 or pr is None or pr.query_sequence is None:
            R[q] = (cands, prim, None, None, []); continue
        length = pr.infer_read_length(); fwd = pr.query_sequence.upper()
        if pr.is_reverse: fwd = fwd.translate(COMP)[::-1]
        err = max(EFLOOR, pr.get_tag('NM') / max(pr.query_alignment_length, 1))
        maps = [read_map(L[i]['rec'].cigartuples, L[i]['rec'].reference_start, L[i]['rec'].is_reverse, length) for i in cands]
        pos = distinguishing(maps)
        for i, m in zip(cands, maps):
            for p in pos: need.add((L[i]['chrom'], m[p][0]))
        R[q] = (cands, prim, L, maps, pos, fwd, err)
    sample = {}
    with multiprocessing.Pool(threads, pile_init, (full, tied)) as pool:
        for d in pool.imap_unordered(pile, list(jobs_of(need)), chunksize=4): sample.update(d)
    n = collections.Counter()
    with open(out, 'w') as w:
        w.write('read\tcandidates\tprimary\tref_pick\tpileup_pick\tref_reason\tpileup_reason\tpositions\tconfirmed\tlik_pick\tlik_post\tlik_set\tpair_set\tlik_pick_h\tlik_het_positions\tlik_clustered_positions\n')
        for q, v in R.items():
            cands, prim = v[0], v[1]
            if v[2] is None:
                w.write(f'{q}\t{",".join(map(str, cands))}\t{prim}\tNA\tNA\tno_rival\tno_rival\t0\t0\tNA\tNA\t{",".join(map(str, cands))}\t{",".join(map(str, cands))}\tNA\t0\t0\n'); n['no_rival'] += 1; continue
            _, _, L, maps, pos, fwd, err = v
            lik_pick, lik_post = likelihood(cands, pos, maps, err); cset = credible_set(cands, pos, maps, err); pset = pairwise_set(cands, maps, err)
            hetp = [p for p in pos if any((L[c]['chrom'], m[p][0]) in HET for c, m in zip(cands, maps))]
            lik_h, _ = likelihood(cands, [p for p in pos if p not in set(hetp)], maps, err)
            clus = sum(1 for p in pos if any(0 < abs(p - x) <= 5 for x in pos))
            ref_pick, ref_why, _ = vote(cands, pos, maps, lambda i, p: maps[i][p][1])
            def sb(i, p):
                return sample.get((L[cands[i]]['chrom'], maps[i][p][0]))
            def pile_base(i, p):
                bs = [sb(j, p) for j in range(len(cands))]
                if None in bs or len(set(bs)) < 2: return None
                rb = fwd[p] if L[cands[i]]['strand'] == '+' else fwd[p].translate(COMP)
                return bs[i] == rb
            pile_pick, pile_why, used = vote(cands, pos, maps, pile_base)
            n[pile_why] += 1
            w.write(f'{q}\t{",".join(map(str, cands))}\t{prim}\t{"NA" if ref_pick is None else ref_pick}\t{"NA" if pile_pick is None else pile_pick}'
                    f'\t{ref_why}\t{pile_why}\t{len(pos)}\t{used}\t{"NA" if lik_pick is None else lik_pick}\t{lik_post:.6f}\t{",".join(map(str, cset))}\t{",".join(map(str, pset))}'
                    f'\t{"NA" if lik_h is None else lik_h}\t{len(hetp)}\t{clus}\n')
    print(f'reads {len(R)}; positions to pile {len(need)}; pileup arm: ' + ', '.join(f'{k} {v}' for k, v in sorted(n.items())))


def selftest():
    # forward read 0..9; record A '+' at ref 100: 3= 1X 6=; record B '-' at ref 500: 10= (B's positions run backwards)
    a = read_map([(EQ, 3), (DIFF, 1), (EQ, 6)], 100, False, 10)
    b = read_map([(EQ, 10)], 500, True, 10)
    assert a[3] == (103, False) and b[3] == (506, True) and b[0] == (509, True)
    assert distinguishing([a, b]) == [3]
    # soft clip and deletion and hard clip: 2S 2= 1D 2X 1H on '+', length 7
    c = read_map([(4, 2), (EQ, 2), (2, 1), (DIFF, 2), (5, 1)], 10, False, 7)
    assert c == {2: (10, True), 3: (11, True), 4: (13, False), 5: (14, False)}, c
    # vote: two candidates, three positions, candidate 1 wins all -> assigned (margin 3); one position -> margin 1 -> abstain
    pick = vote([5, 9], [1, 2, 3], None, lambda i, p: i == 1)
    assert pick[:2] == (9, 'assigned') and vote([5, 9], [1], None, lambda i, p: i == 1)[1] == 'margin'
    assert vote([5, 9], [1, 2], None, lambda i, p: False)[1] == 'margin'   # usable positions, no copy matches
    assert vote([5, 9], [], None, None)[1] == 'no_position' and vote([5, 9], [1], None, lambda i, p: None)[1] == 'none_confirmed'
    assert list(jobs_of({('c', 5), ('c', 10), ('c', 3000)})) == [('c', 5, 11, [5, 10]), ('c', 3000, 3001, [3000])]
    # M5: one PSV, read matches candidate 9 (=) and not 5 (X) at e = 0.001 -> posterior ~0.9997, assigned; no PSV -> abstain
    m5, m9 = {0: (10, False)}, {0: (20, True)}
    k, post = likelihood([5, 9], [0], [m5, m9], 0.001)
    assert k == 9 and post > 0.999, (k, post)
    assert likelihood([5, 9], [], [m5, m9], 0.001) == (None, 0.5)
    k, post = likelihood([5, 9], [0], [m5, m9], 0.4)        # a very noisy read: one PSV is not enough
    assert k is None and post < 0.99, (k, post)
    # M6: three candidates, read matches 7 and 9 (=) but not 5 (X) at one position -> set {7, 9}; no position -> all
    m7 = {0: (30, True)}
    assert credible_set([5, 7, 9], [0], [m5, m7, m9], 0.001) == [7, 9]
    assert credible_set([5, 7, 9], [], [m5, m7, m9], 0.001) == [5, 7, 9]
    assert credible_set([5, 9], [0], [m5, m9], 0.001) == [9]
    # M7: read positions 0..99; record A has one X at 50 (a PSV), B all =, C has X at 50 and an X cluster at 70-72 -> A loses to B;
    # C loses to B on position 50 (its 70-72 cluster does not vote); an X within 20 of the end (at 5) does not vote
    full = lambda xs: {p: (1000 + p, p not in xs) for p in range(100)}
    mA, mB, mC = full({50}), full(set()), full({50, 70, 71, 72})
    assert pairwise_set([1, 2, 3], [mA, mB, mC], 0.001) == [2], pairwise_set([1, 2, 3], [mA, mB, mC], 0.001)
    assert pairwise_set([1, 2], [full({5}), mB], 0.001) == [1, 2]                     # edge X: nothing excluded
    assert pairwise_set([1, 2], [full({70, 71}), mB], 0.001) == [1, 2]                # clustered X: nothing excluded
    import tempfile
    d = tempfile.mkdtemp(); open(f'{d}/v.vcf', 'w').write('#h\nc\t11\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\nc\t20\t.\tA\tG\t.\tPASS\t.\tGT\t1|1\n')
    assert load_het(f'{d}/v.vcf') == {('c', 10)}
    print('selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif len(a) in (4, 5): main(*a[:4], threads=int(a[4]) if len(a) == 5 else 1)
    else: sys.exit(__doc__)
