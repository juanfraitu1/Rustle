#!/usr/bin/env python3
"""PREREG r2074 (docs/PREREG_psv_labels_2026-12-02.md): a sequence label for the loci the tied reads seed (user: undecidable
reads seed every place they fit, then PSVs decide which places are real, and the differences must not be simple errors).
Row 1870's per-copy check, run on the copies loci instead of annotated copies.

For every read the tie table lists at two loci A and B, its best-AS record at each (needs --eqx): read positions where one
record says = and the other X are DISTINGUISHING; the read votes for the locus it matches there, at that locus's reference
position. A position counts as SUPPORT for a locus only when >= MINREC different reads vote for it there (one read's error
does not). Per pair: covered (any vote) or not. Per locus:
  identical     no partner pair has a distinguishing position on any shared read: the reads cannot tell the places apart
  contradicted  some covered partner has recurrent support and this locus has none against it (PSV_RULE=1, row 2074)
                PSV_RULE=2 (row 2075): >= MINAGAINST reads vote for a partner and NO read votes for this locus
  supported     recurrent support against every covered partner
  weak          the rest (only single-read votes)

  psv_labels.py label copies.gtf TIES.tsv.gz BAM OUT.tsv [THREADS] [CHROMS,comma]
  psv_labels.py column copies.gtf TIES.tsv.gz BAM OUT.tsv [THREADS]   the pipeline's column (RUSTLE_COPIES_PSV, default on): the
                 per-copy test of row 2206 (PSV_RULE=3, below). With PSV_RULE=1 or 2 set: the one-sided label of rows
                 2074 / 2075: supported / identical / unconfirmed (weak and contradicted are NOT told apart)
  psv_labels.py score-planted PLANT_DIR SCENARIO copies.gtf LABELS.tsv [PLANT_DIR SCENARIO copies.gtf LABELS.tsv ...]   (several = pooled)
  psv_labels.py score-hg TRUTH_READS.tsv LABELS.tsv [NAME]
  psv_labels.py --selftest

PSV_RULE=3 (row 2206, docs/PREREG_copy_base_test_2026-12-07.md): the per-copy test at distinguishing bases. Per read, over the
read positions that ALL of its tied records cover by = or X and where they do not all mismatch: mismatches per copy. The read
CARRIES a copy when that copy alone has the fewest mismatches (it has this copy's bases where the copies differ), FITS every
copy that shares the fewest, and LACKS a copy that has more mismatches than the best one.
  supported     >= MINREC reads carry the copy, and more than read errors explain (binomial on carry + lack reads, EPS, ALPHA)
  not_carried   no read fits it and >= MINLACK reads lack it: at most own_share_max of the reads here come from this copy
                (upper bound at 95%: 1 - 0.05^(1/n))
  identical     no read carries it, and every read that fits it fits another copy as well: these reads cannot tell them apart
  unconfirmed   the rest (too few reads to say)
Extra columns: own_reads, fit_reads (carry included), lack_reads, own_share_max. Substitutions only (no indels), bases of the reference copies."""
import sys, os, re, gzip, bisect, itertools, collections, math
MINREC, BAND, MINAGAINST = 2, 10, 5
EPS = float(os.environ.get('PSV_EPS', '0.002')); ALPHA = 1e-3   # row 2206: chance that an error makes a read carry a copy; level
MINLACK = int(os.environ.get('PSV_MINLACK', '59'))   # row 2206: 59 reads without the base = own share <= 0.05 at 95%
RULE = int(os.environ.get('PSV_RULE', '1'))  # 1 = row 2074; 2 = row 2075 (contradicted needs reads voting against)
LAB = ('supported', 'weak', 'identical', 'contradicted')

def compact(cig, start, rev, L):
    """CIGAR tuples -> (= runs [(read start, read end, ref start)], {X read position: ref position}); read positions in the
    original orientation; M runs are not usable (no =/X)"""
    runs = []; xs = {}; q = 0; p = start
    for op, n in cig:
        if op == 7:
            runs.append((L - q - n, L - q, p + n - 1) if rev else (q, q + n, p)); q += n; p += n
        elif op == 8:
            for i in range(n): xs[(L - 1 - (q + i)) if rev else (q + i)] = p + i
            q += n; p += n
        elif op == 0: q += n; p += n
        elif op in (1, 4): q += n
        elif op in (2, 3): p += n
    runs.sort(); return runs, xs

def votes(recs):
    """recs {locus: (runs, xs, rev)} of one read -> [(pair (A, B) sorted, winner, winner ref pos)]: a position that is = at one
    locus and X at the other votes for the = locus"""
    out = []
    for a, b in itertools.combinations(sorted(recs), 2):
        for w, l in ((a, b), (b, a)):
            runs, _, rev = recs[w]
            for qp in recs[l][1]:
                i = bisect.bisect_right(runs, (qp, float('inf'), 0)) - 1
                if i >= 0 and runs[i][0] <= qp < runs[i][1]:
                    s, e, r = runs[i]; out.append(((a, b), w, r - (qp - s) if rev else r + (qp - s)))
    return out

SITES = None   # row 2439 (PSV_SITES=FILE, opt-in, PSV_RULE=3 only): lines `contig<TAB>0-based position` (a `minilift psv` copy pos - 1); header / comment lines skipped; None = every position

def private(recs, chrom=None):
    """recs {locus: (runs, xs, rev)} of one read -> (loci with the fewest mismatches: one = the read carries it, set of loci it lacks).
    With SITES: a read position counts only when the reference base of at least one tied record there is a site (chrom {locus: contig})"""
    if len(recs) < 2: return [], set()
    def at(g, qp):  # '=' | 'X' | None
        runs, xs, rev = recs[g]
        if qp in xs: return 'X'
        i = bisect.bisect_right(runs, (qp, float('inf'), 0)) - 1
        return '=' if i >= 0 and runs[i][0] <= qp < runs[i][1] else None
    def ref(g, qp):  # reference position of a covered read position
        runs, xs, rev = recs[g]
        if qp in xs: return xs[qp]
        s, e, r = runs[bisect.bisect_right(runs, (qp, float('inf'), 0)) - 1]; return r - (qp - s) if rev else r + (qp - s)
    mm = dict.fromkeys(recs, 0)
    for qp in {q for g in recs for q in recs[g][1]}:
        st = {g: at(g, qp) for g in recs}
        if None in st.values() or '=' not in st.values(): continue
        if SITES is not None and not any((chrom[g], ref(g, qp)) in SITES for g in recs): continue
        for g, v in st.items(): mm[g] += v == 'X'
    lo = min(mm.values()); best = [g for g in mm if mm[g] == lo]
    return best, {g for g in mm if mm[g] > lo}

def sf(k, n, p):
    """P(Binomial(n, p) >= k)"""
    lp = lambda i: math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) + i * math.log(p) + (n - i) * math.log1p(-p)
    return max(0.0, 1.0 - sum(math.exp(lp(i)) for i in range(k)))   # logs: math.comb overflows a float at thousands of reads

def base_test(own, fit, lack, loci):
    """own / fit / lack {locus: number of reads} -> {locus: (label, detail, own, fit, lack, bound)}"""
    out = {}
    for g in loci:
        o, f, l = own.get(g, 0), fit.get(g, 0), lack.get(g, 0)
        bound = f'{1 - 0.05 ** (1 / l):.3f}' if f == 0 and l else '.'
        lab = ('supported' if o >= MINREC and sf(o, o + l, EPS) < ALPHA else 'unconfirmed' if o else 'identical' if f or not l
               else 'not_carried' if l >= MINLACK else 'unconfirmed')
        out[g] = (lab, f'reads that carry it {o}, fit it {f}, lack it {l}', o, f, l, bound)
    return out

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import read_class as RC
_B = {}
from read_class import no_eqx, check_eqx      # one copy of the --eqx check

def labels(pairs_shared, V, NR=None):
    """pairs_shared: set of locus pairs sharing >= 1 read; V {(pair, winner, refpos): number of reads} -> {locus: (label, detail)}"""
    rec = collections.defaultdict(bool); cov = set()
    for (pr, w, _), n in V.items():
        cov.add(pr)
        if n >= MINREC: rec[(pr, w)] = True
    part = collections.defaultdict(list)
    for a, b in pairs_shared: part[a].append((b, (a, b))); part[b].append((a, (a, b)))
    out = {}
    for x, ps in part.items():
        c = [(y, pr) for y, pr in ps if pr in cov]
        if not c: out[x] = ('identical', f'partners {len(ps)}, none covered'); continue
        if RULE == 2:  # row 2075: >= MINAGAINST reads vote for the partner and NO read votes for this locus
            lost = [y for y, pr in c if NR[(pr, y)] >= MINAGAINST and NR[(pr, x)] == 0]
        else: lost = [y for y, pr in c if rec[(pr, y)] and not rec[(pr, x)]]
        won = sum(1 for y, pr in c if rec[(pr, x)])
        lab = 'contradicted' if lost else 'supported' if won == len(c) else 'weak'
        out[x] = (lab, f'partners {len(ps)}, covered {len(c)}, supported against {won}, lost to {len(lost)}')
    return out

def loci_of(gtf):
    """-> {gene_id: [chrom, start0, end, em status]}"""
    return RC.loci_of(gtf, 'copies_status')

def fetch(job):
    """one locus: the record of each of its tied reads, compacted. Audit 2026-12-05: the record is picked by the rule of
    tools/read_class.py (the record the tie table gives this locus; a primary first, then best ms). Before, this took every
    record inside the locus span by best AS, so the two opt-in columns could describe different records of one read."""
    import pysam
    bam, g, c, s, e, want = job; best = {}
    B = _B.get(bam) or _B.setdefault(bam, pysam.AlignmentFile(bam))      # one handle per worker, not one per locus
    for r in B.fetch(c, s, e):
        if r.query_name not in want or r.is_unmapped or r.is_supplementary or not r.has_tag('AS'): continue
        if r.reference_end <= s or r.reference_start >= e: continue
        if RC.GEX is not None and RC.locus_of(r, c) != g: continue
        a = (not r.is_secondary, r.get_tag('ms') if r.has_tag('ms') else r.get_tag('AS')); q = r.query_name
        if q in best and best[q][0] >= a: continue
        best[q] = (a, r.cigartuples, r.reference_start, r.is_reverse, r.infer_read_length())
    return g, {q: (*compact(cg, st, rv, L), rv) for q, (_, cg, st, rv, L) in best.items()}

def label(gtf, ties, bam, out, threads=8, chroms=None, onesided=False):
    from multiprocessing import Pool
    check_eqx(bam)
    _, RC.GEX = RC.E.load_loci(gtf); RC.IDX = {k: ([x for x, _, _ in v], max(b - x for x, b, _ in v)) for k, v in RC.GEX.items()}   # as read_class.main; the workers inherit it
    L = loci_of(gtf); at = collections.defaultdict(set)
    global SITES
    if os.environ.get('PSV_SITES'): SITES = {(f[0], int(f[1])) for f in (l.rstrip('\n').split('\t') for l in open(os.environ['PSV_SITES'])) if len(f) > 1 and f[1].isdigit()}
    with gzip.open(ties, 'rt') as f:
        for l in f:
            if l[0] == '#' or l.startswith('read\t'): continue
            q, g, gap = l.rstrip('\n').split('\t')[:3]   # tie table v4 has 5 columns
            if g in L and int(gap) <= BAND: at[q].add(g)
    placed = {}
    for l in open(ties + '.placed.tsv'):
        f = l.rstrip('\n').split('\t')
        if len(f) >= 2 and f[1].isdigit(): placed[f[0]] = int(f[1])
    # shortcut: panel = reads with a tied locus on CHROMS (their partners elsewhere included)
    at = {q: gs for q, gs in at.items() if len(gs) >= 2 and (not chroms or any(L[g][0] in chroms for g in gs))}
    reads_at = collections.defaultdict(set)
    for q, gs in at.items():
        for g in gs: reads_at[g].add(q)
    jobs = sorted(((bam, g, *L[g][:3], reads_at[g]) for g in reads_at), key=lambda j: -len(j[5]))
    DUMP = open(os.environ['PSV_DUMP'], 'w') if os.environ.get('PSV_DUMP') else None   # row 2219 amendment 2: locus, read that carries it
    R = collections.defaultdict(dict)
    with Pool(threads) as P:
        for i, (g, recs) in enumerate(P.imap_unordered(fetch, jobs)):
            for q, x in recs.items(): R[q][g] = x
            if i % 500 == 0: print(f'{i} of {len(jobs)} loci read', file=sys.stderr, flush=True)
    V = collections.Counter(); NR = collections.Counter(); shared = set()
    own = collections.Counter(); fit = collections.Counter(); lack = collections.Counter()
    for q, recs in R.items():
        for pr in itertools.combinations(sorted(recs), 2): shared.add(pr)
        if RULE == 3:
            o, ls = private(recs, {g: L[g][0] for g in recs})
            if len(o) == 1: own[o[0]] += 1
            if len(o) == 1 and DUMP: DUMP.write(f'{o[0]}\t{q}\n')
            if ls:   # a read that tells no copy from another says nothing
                for g in o: fit[g] += 1
            for g in ls: lack[g] += 1
            continue
        vs = votes(recs)
        for v in vs: V[v] += 1
        for k in {v[:2] for v in vs}: NR[k] += 1   # reads voting for a locus in a pair
    del R
    if DUMP: DUMP.close()
    got = base_test(own, fit, lack, {g for pr in shared for g in pr}) if RULE == 3 else labels(shared, V, NR)
    if onesided and RULE != 3: got = {g: (l if l in ('supported', 'identical') else 'unconfirmed', d) for g, (l, d) in got.items()}
    with open(out, 'w') as w:
        w.write('locus\tchrom\tstart\tend\tem_status\tplaced_reads\ttied_reads\tpsv_label\tdetail' + '\town_reads\tfit_reads\tlack_reads\town_share_max' * (RULE == 3) + '\n')
        for g in sorted(got):
            c, s, e, st = L[g]; lab, d = got[g][:2]
            w.write(f'{g}\t{c}\t{s}\t{e}\t{st}\t{placed.get(g, 0)}\t{len(reads_at[g])}\t{lab}\t{d}' + ''.join(f'\t{x}' for x in got[g][2:]) + '\n')
    n = collections.Counter(v[0] for v in got.values())
    print(f'# loci read {len(jobs)}, loci labelled {len(got)}: ' + ', '.join(f'{k} {n[k]}' for k in (('supported', 'not_carried', 'identical', 'unconfirmed') if RULE == 3 else ('supported', 'identical', 'unconfirmed') if onesided else LAB)))
    # S0: every locus that shares a tied read with another got a label
    want = {g for pr in shared for g in pr}
    print(f'# S0 every locus with a shared tied read labelled: {len(want & set(got))} of {len(want)} -> ' + ('HOLDS' if want <= set(got) else 'FAILS'))

def read_labels(p):
    return {f[0]: f for f in (l.rstrip('\n').split('\t') for l in list(open(p))[1:])}

ALL = os.environ.get('PSV_ALL') == '1'   # row 2206: judge every labelled locus, not only the ones no read is placed on alone
def target(f):
    """the loci the label is for: no read placed there alone (EM `shared` or `homology_only`)"""
    return f[4] in ('shared', 'homology_only') and int(f[5]) == 0

def report(rows, name):
    """rows: [(label, em status, truth 'exp' / 'sil')] -> prints the table and the registered bars"""
    t = collections.Counter((l, tr) for l, _, tr in rows)
    print(f'## {name}: target loci with truth {len(rows)}')
    NEG = 'not_carried' if RULE == 3 else 'contradicted'
    for l in (('supported', 'unconfirmed', 'identical', NEG) if RULE == 3 else LAB): print(f'#   {l:13s} expressed {t[(l, "exp")]:5d}   silent {t[(l, "sil")]:5d}')
    def bar(lbl, num, den, op, v):
        if den < 20: return f'# {lbl}: {num} of {den} -> too few (< 20)'
        x = num / den; ok = x >= v if op == '>=' else x <= v
        return f'# {lbl}: {num} of {den} = {x:.3f} (bar {op} {v}) -> ' + ('HOLDS' if ok else 'FAILS')
    s = t[('supported', 'exp')] + t[('supported', 'sil')]; c = t[(NEG, 'exp')] + t[(NEG, 'sil')]
    print(bar(f'{name} P1 supported are expressed', t[('supported', 'exp')], s, '>=', 0.90))
    print(bar(f'{name} P2 {NEG} are silent', t[(NEG, 'sil')], c, '>=', 0.80))
    es = [r for r in rows if r[1] == 'shared' and r[2] == 'sil']; ex = [r for r in rows if r[2] == 'exp']
    print(bar(f'{name} P3a EM-shared silent loci called {NEG}', sum(r[0] == NEG for r in es), len(es), '>=', 0.25))
    print(bar(f'{name} P3b expressed loci called {NEG}', sum(r[0] == NEG for r in ex), len(ex), '<=', 0.05))
    print(f'# {name} D identical share {sum(r[0] == "identical" for r in rows)} of {len(rows)}')

def score_planted(d, sc, gtf, lab):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'copies_families'))
    import score as S
    truth, planted, _ = S.load_plan(d, sc)
    creads = collections.Counter()
    for t, n in planted.items(): creads[truth[t][3]] += n
    U = {l.split('\t')[1]: l.split('\t')[3] for l in list(open(f'{d}/units.tsv'))[1:]}
    uexp = {U[g] for g in creads if creads[g] > 0}
    cex = collections.defaultdict(list); cloc = {}
    for t, (c, st, ex, g) in truth.items(): cex[g] += ex; cloc[g] = (c, st)
    by = collections.defaultdict(list)
    for g in cex: cex[g] = S.merge(cex[g]); by[cloc[g][0]].append(g)
    tr = collections.defaultdict(set)  # locus -> truth of the copies its transcripts sit on (as label_score.copy_labels)
    for t, (c, st, ex, gid) in S.load_gtf(gtf).items():
        best, bg = 0, None
        for g in by.get(c, ()):
            if st in '+-' and st != cloc[g][1]: continue
            n = S.ov(ex, cex[g])
            if n >= 50 and (n > best or (n == best and g > (bg or ''))): best, bg = n, g
        if bg: tr[gid].add('exp' if U[bg] in uexp else 'sil')
    return [(f[7], f[4], 'exp' if 'exp' in tr[g] else 'sil') for g, f in read_labels(lab).items() if (target(f) or ALL) and tr.get(g)]

def score_hg(truth, lab, name='HG002'):
    """truth = row 1785 HG002 reads (decidable reads only): a locus is expressed when >= 1 decidable read originates on it,
    silent when >= 2 decidable reads have a candidate on it and none originates there"""
    F = read_labels(lab); byc = collections.defaultdict(list)
    for g, f in F.items(): byc[f[1]].append((int(f[2]), int(f[3]), g))
    def hit(c, s, e): return [g for a, b, g in byc.get(c, ()) if a < e and s < b]
    cand = collections.Counter(); orig = collections.Counter()
    for l in list(open(truth))[1:]:
        f = l.rstrip('\n').split('\t')
        if f[3] != 'decidable' or not f[6]: continue
        loc = {}
        for x in f[6].split(';'):
            i, c, se, *_ = x.split(':'); s, e = se.split('-'); loc[i] = (c, int(s), int(e))
        cs = set(g for v in loc.values() for g in hit(*v)); os_ = set(g for i in f[5].split(',') if i in loc for g in hit(*loc[i]))
        for g in cs: cand[g] += 1
        for g in os_: orig[g] += 1
    rows = []
    for g, f in F.items():
        if not (target(f) or ALL): continue
        if orig[g] >= 1: rows.append((f[7], f[4], 'exp'))
        elif cand[g] >= 2: rows.append((f[7], f[4], 'sil'))
    report(rows, name)

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        # compact: forward 2= 1X 1I 1= at ref 100 -> runs (0,2,100) (4,5,103), X at read 2 -> ref 102
        assert compact([(7, 2), (8, 1), (1, 1), (7, 1)], 100, False, 5) == ([(0, 2, 100), (4, 5, 103)], {2: 102})
        # reverse read of length 3, 3= at ref 10: original read position 0 is ref 12
        assert compact([(7, 3)], 10, True, 3) == ([(0, 3, 12)], {})
        # read is = at A over read 0-9 (ref 50..), X at B on read position 3 -> one vote for A at ref 53
        assert votes({'A': ([(0, 10, 50)], {}, False), 'B': ([(0, 3, 90), (4, 10, 94)], {3: 93}, False)}) == [(('A', 'B'), 'A', 53)]
        assert votes({'A': ([(0, 10, 59)], {}, True), 'B': ([], {3: 93}, False)}) == [(('A', 'B'), 'A', 56)]
        # A: two reads vote at the same position -> supported; B lost; C identical to A on every shared read
        V = {(('A', 'B'), 'A', 50): 2, (('A', 'B'), 'B', 95): 1}
        got = labels({('A', 'B'), ('A', 'C')}, V)
        assert got['A'][0] == 'supported' and got['B'][0] == 'contradicted' and got['C'][0] == 'identical', got
        assert labels({('A', 'B')}, {(('A', 'B'), 'A', 50): 1})['A'][0] == 'weak'  # one read = possible error
        globals()['RULE'] = 2; NR = collections.Counter({(('A', 'B'), 'A'): 6, (('A', 'C'), 'A'): 6, (('A', 'C'), 'C'): 1})
        g2 = labels({('A', 'B'), ('A', 'C')}, {(('A', 'B'), 'A', 50): 6, (('A', 'C'), 'A', 50): 6, (('A', 'C'), 'C', 70): 1}, NR)
        assert g2['B'][0] == 'contradicted' and g2['C'][0] == 'weak' and g2['A'][0] == 'supported', g2  # one stray vote = not contradicted
        # row 2206: A mismatches once (read position 7), B and C once each (position 3): nobody is best alone, nobody lacks
        rr = {'A': ([(0, 7, 50), (8, 10, 58)], {7: 57}, False), 'B': ([(0, 3, 90), (4, 10, 94)], {3: 93}, False), 'C': ([(0, 3, 10), (4, 10, 14)], {3: 13}, False)}
        assert private(rr) == (['A', 'B', 'C'], set())
        rr['A'] = ([(0, 10, 50)], {}, False); assert private(rr) == (['A'], {'B', 'C'})          # A fits alone
        rr['B'] = ([(0, 10, 90)], {}, False); assert private(rr) == (['A', 'B'], {'C'})          # A and B tie, C lacks
        assert private({'A': rr['A'], 'C': ([(4, 10, 14)], {}, False)}) == (['A', 'C'], set())   # no position with a difference
        # row 2439 PSV_SITES: A = at read 3 (ref 53), B X at read 3 (ref 93), C X at read 3 (ref 13); sites given per contig
        s3 = {'A': ([(0, 10, 50)], {}, False), 'B': ([(0, 3, 90), (4, 10, 94)], {3: 93}, False), 'C': ([(0, 3, 10), (4, 10, 14)], {3: 13}, False)}
        ch = {'A': 'c1', 'B': 'c2', 'C': 'c3'}
        globals()['SITES'] = {('c1', 53)}; assert private(s3, ch) == (['A'], {'B', 'C'})     # the = record is at a site: counted
        globals()['SITES'] = {('c2', 93)}; assert private(s3, ch) == (['A'], {'B', 'C'})     # one X record at a site is enough
        globals()['SITES'] = {('c1', 54), ('c2', 92)}; assert private(s3, ch) == (['A', 'B', 'C'], set())   # no record at a site: dropped
        globals()['SITES'] = {('c1', 56)}; assert private({'A': ([(0, 10, 59)], {}, True), 'B': ([(0, 3, 90), (4, 10, 94)], {3: 93}, False)}, {'A': 'c1', 'B': 'c2'}) == (['A'], {'B'})   # reverse record: read 3 = ref 56
        globals()['SITES'] = None; assert private(s3, ch) == (['A'], {'B', 'C'})              # unset: as before
        assert abs(sf(2, 2, 0.5) - 0.25) < 1e-9 and sf(0, 5, 0.1) == 1.0 and sf(900, 5000, 0.002) < 1e-9 and sf(2, 5000, 0.002) > 0.99
        bt = base_test({'A': 3, 'B': 1, 'F': 2}, {'A': 3, 'B': 1, 'F': 2, 'G': 9}, {'C': 60, 'D': 5, 'F': 400, 'G': 300}, 'ABCDEFG')
        # G: 300 reads lack it but 9 fit it together with another copy -> identical, never not_carried (the CT47A2-6 case)
        assert [bt[g][0] for g in 'ABCDEFG'] == ['supported', 'unconfirmed', 'not_carried', 'unconfirmed', 'identical', 'unconfirmed', 'identical'], bt
        assert bt['C'][5] == '0.049' and bt['G'][5] == '.'
        assert no_eqx([((0, 50), (3, 100), (0, 20))]) and not no_eqx([((7, 50), (8, 1))]) and not no_eqx([])
        print('selftest ok')
    elif a[0] == 'column':
        # the Rust binary writes the default column when it is found (`bam_tables psv-column`, src/bam_tables.rs: same table
        # and summary, register 2368; $RUSTLE_BAM_TABLES_BIN, else on PATH). The script runs
        # when any PSV_* setting is given (the binary knows the defaults only), or when the binary fails.
        import shutil, subprocess
        exe = None if any(k.startswith('PSV_') for k in os.environ) else os.environ.get('RUSTLE_BAM_TABLES_BIN') or shutil.which('bam_tables')
        if exe and subprocess.run([exe, 'psv-column', *a[1:5], a[5] if len(a) > 5 else '8']).returncode == 0: sys.exit(0)
        if 'PSV_RULE' not in os.environ: RULE = 3   # the stage's default since row 2206
        label(a[1], a[2], a[3], a[4], int(a[5]) if len(a) > 5 else 8, None, True)
    elif a[0] == 'label': label(a[1], a[2], a[3], a[4], int(a[5]) if len(a) > 5 else 8, set(a[6].split(',')) if len(a) > 6 else None)
    elif a[0] == 'score-planted':  # one or several sets (PLANT_DIR SCENARIO copies.gtf LABELS.tsv each); several = pooled
        rows = [r for i in range(1, len(a), 4) for r in score_planted(*a[i:i + 4])]
        report(rows, 'planted' + (f' ({(len(a) - 1) // 4} sets pooled)' if len(a) > 5 else ''))
    elif a[0] == 'score-hg': score_hg(*a[1:4])
