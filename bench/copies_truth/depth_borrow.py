#!/usr/bin/env python3
"""Registers 2216-2218 (docs/PREREG_depth_and_family_background_2026-12-08.md): is the limit at two-read sites depth, and
can reads placed elsewhere in the family, or the other reads of the same place, supply it?

    depth_borrow.py chance RUN_DIR SITES.tsv                 2216: not-in-DNA sites against chance coincidence of errors
    depth_borrow.py table  RUN_DIR BAM OUT_DIR SITES.tsv [--threads N] > SITES.more.tsv
    depth_borrow.py report KB.more.tsv HG.more.tsv           2217 (B1-B3) and 2218 (C1-C3), per sample
    depth_borrow.py selftest
SITES.tsv = site_evidence.py table (row 2179); RUN_DIR and OUT_DIR as there (the sequence test's cache; row 2040's ref.paf).
`table` adds per site: own_cov / own_alt (primaries at the locus outside the tied group), bg_cov / bg_alt / bg_places
(primaries of mapping quality >= 20 at other copies whose reference base equals the locus's), sample_col (such a place
with >= 10 reads, >= 0.25 showing the base), psv_cov / psv_alt (places whose reference base IS the site's base), iso_max
(most carriers inside one isoform). No haplotype enters these columns."""
import sys, os, re, math, collections, functools, multiprocessing
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, '..', 'copies_families')); sys.path.insert(0, H)
import family_correction as FC
from site_evidence import merged, MAXPAT

COMP = str.maketrans('ACGT', 'TGCA')
MAXPLACES, MAPQ, SAMPLE_MIN, SAMPLE_FRAC, BG_MIN = 50, 20, 10, 0.25, 50
BIAS = (0.7, 0.15, 0.15)


def p_two(c, e):
    """chance that >= 2 of c reads show the same wrong base at one position, error rate e split by BIAS"""
    return sum(1 - (1 - p) ** c - c * p * (1 - p) ** (c - 1) for p in (e * b for b in BIAS))


def segments(blocks):
    """[(length, coverage)] of the positions covered by the reads' merged blocks"""
    ev = collections.Counter()
    for bl in blocks:
        for a, b in bl: ev[a] += 1; ev[b] -= 1
    out = []; c = 0; prev = None
    for p in sorted(ev):
        if c and prev is not None: out.append((p - prev, c))
        c += ev[p]; prev = p
    return out


def usable(units, ex):
    for u in units:
        if FC.locus(u[2], ex) is not None and len({frozenset(v[0]) for v in u[3].values()}) <= MAXPAT: yield u


def rows(path):
    with open(path) as f:
        h = f.readline().rstrip('\n').split('\t')
        return h, [dict(zip(h, l.rstrip('\n').split('\t'))) for l in f]


BINS = ((2, 9), (10, 29), (30, 99), (100, 10 ** 9))
def chance(run, sites):
    units = FC.load(run); ex, _ = FC.exons_of(run); bases = single = 0; segs = []
    for k, loci, rep, rd, mult in usable(units, ex):
        mb = [merged(v[1]) for v in rd.values()]; bases += sum(b - a for bl in mb for a, b in bl)
        single += sum(1 for n in collections.Counter(x for v in rd.values() for x in v[0] if x[1] == 'S').values() if n == 1)
        segs += segments(mb)
    e = single / bases
    exp = [sum(L * p_two(c, e) for L, c in segs if lo <= c <= hi) for lo, hi in BINS]
    _, rs = rows(sites); out = [r for r in rs if r['label'] == 'out' and r['ag'] == '0']
    obs = [sum(1 for r in out if lo <= int(r['cov']) <= hi) for lo, hi in BINS]
    print(f'{run}: aligned bases {bases}, one-read substitutions {single}, error rate {e:.5f} per base')
    print('covering reads\t' + '\t'.join(f'{lo}-{hi}' if hi < 10 ** 9 else f'{lo}+' for lo, hi in BINS) + '\tall')
    print('expected by chance\t' + '\t'.join(f'{x:.1f}' for x in exp) + f'\t{sum(exp):.1f}')
    print('observed not in DNA, not A>G-like\t' + '\t'.join(map(str, obs)) + f'\t{len(out)}')
    deep = [r for r in out if int(r['cov']) >= 30]; d3 = sum(1 for r in deep if int(r['n']) >= 3)
    r1 = len(out) / sum(exp) if sum(exp) else float('inf')
    print(f'D1 observed / expected = {r1:.1f} (bar >= 10): {"holds" if r1 >= 10 else "FAILS"}')
    print(f'D2 sites with >= 30 covering reads: {len(deep)}, with >= 3 carriers {d3} ({d3 / max(1, len(deep)):.3f}; bar >= 0.5): {"holds" if 2 * d3 >= len(deep) and deep else "FAILS"}')
    med = lambda v: sorted(v)[len(v) // 2] if v else float('nan')
    print('median share of covering reads (n / cov) at those sites, by covering reads:\t' + '\t'.join(f'{med([float(r["frac"]) for r in out if lo <= int(r["cov"]) <= hi]):.3f}' for lo, hi in BINS))
    print('all A>G-like not-in-DNA sites (left out above):', sum(1 for r in rs if r['label'] == 'out' and r['ag'] == '1'))


def walk(f, want):
    """one PAF line (fields) with cs -> {query offset: (target pos0, member base in the query's orientation or None when it
    equals the query's)} for the offsets in `want`"""
    qs, qe, strand, t = int(f[2]), int(f[3]), f[4], int(f[7])
    cs = next(x[5:] for x in f[12:] if x.startswith('cs:Z:')); out = {}
    q = qs if strand == '+' else qe - 1; step = 1 if strand == '+' else -1
    for op, val in re.findall(r'([:*+\-~])([0-9a-z]+)', cs):
        if op == ':':
            n = int(val)
            for o in want:
                d = (o - q) * step
                if 0 <= d < n: out[o] = (t + d, None)
            q += step * n; t += n
        elif op == '*':
            if q in want: out[q] = (t, val[0].upper() if strand == '+' else val[0].upper().translate(COMP))
            q += step; t += 1
        elif op == '+': q += step * len(val)
        elif op == '-': t += len(val)
        else: t += int(re.search(r'\d+', val).group())
    return out


_G = {}
@functools.lru_cache(maxsize=None)
def _prep(i):
    """unit i -> ({wanted site: its carrier reads}, isoform groups)"""
    k, loci, rep, rd, mult = _G['units'][i]; car = collections.defaultdict(set)
    for q, v in rd.items():
        for x in v[0]:
            if x[1] == 'S' and x[2] in 'ACGT' and (k, x[0], x[2]) in _G['want']: car[x].add(q)
    return car, (FC.by_isoform({q: v[2] for q, v in rd.items()})[0] if car else {})


def _site(task):
    """one site of one unit; a task per site because one large family on one core ran for hours"""
    import pysam
    i, x = task; k, loci, rep, rd, mult = _G['units'][i]; ex, loc, paf = _G['ex'], _G['loc'], _G['paf']
    g = FC.locus(rep, ex); B = _G.get('B') or _G.setdefault('B', pysam.AlignmentFile(_G['bam']))
    car, iso = _prep(i); qs = car[x]; pos, _, b = x
    own = lambda r: not (r.is_secondary or r.is_supplementary or r.query_name in rd)
    far = lambda r: own(r) and r.mapping_quality >= MAPQ
    def count(contig, p, base, keep):
        # a plain walk: count_coverage gives the same numbers 14 times slower
        n = a = 0
        for r in B.fetch(contig, p, p + 1):
            if not keep(r): continue
            t, q = r.reference_start, 0
            for op, L in r.cigartuples:
                if op in (0, 7, 8):
                    if t <= p < t + L:
                        c = r.query_sequence[q + p - t]; n += c in 'ACGT'; a += c == base; break
                    t += L; q += L
                elif op in (1, 4): q += L
                elif op in (2, 3): t += L
                if t > p: break
        return n, a
    oc, oa = count(loc[g], pos, b, own); bc = ba = pc = pa = places = 0; sample = 0
    for s, t, f in paf.get(g, ()):
        if not s <= pos < t or places >= MAXPLACES: continue
        if f[5] == loc[g] and int(f[7]) < t and int(f[8]) > s: continue      # the locus itself
        hit = walk(f, {pos - s}).get(pos - s)
        if hit is None or (hit[1] is not None and hit[1] != b): continue
        places += 1
        n, a = count(f[5], hit[0], b if f[4] == '+' else b.translate(COMP), far)
        if hit[1] is None:
            bc += n; ba += a
            if n >= SAMPLE_MIN and a >= SAMPLE_FRAC * n: sample = 1
        else: pc += n; pa += a
    return (k, pos, b), (oc, oa, bc, ba, places, sample, pc, pa, max(len(qs & set(m)) for m in iso.values()) if iso else 0)


def table(run, bam, od, sites, threads):
    h, rs = rows(sites); units = list(usable(FC.load(run), FC.exons_of(run)[0])); ex, loc = FC.exons_of(run)
    paf = collections.defaultdict(list)
    for l in open(od + '/ref.paf'):
        f = l.rstrip('\n').split('\t'); g, c, s, t = f[0].split('|'); paf[g].append((int(s), int(t), f))
    _G.update(units=units, ex=ex, loc=loc, paf=paf, bam=bam, want={(r['group'], int(r['pos']), r['base']) for r in rs})
    tasks = [(i, x) for i in range(len(units)) for x in _prep(i)[0]]
    with multiprocessing.get_context('fork').Pool(threads) as pool: got = dict(pool.imap_unordered(_site, tasks, chunksize=4))
    add = 'own_cov own_alt bg_cov bg_alt bg_places sample_col psv_cov psv_alt iso_max'.split()
    print(*h, *add, sep='\t')
    for r in rs:
        v = got.get((r['group'], int(r['pos']), r['base']))
        if v is not None: print(*(r[c] for c in h), *v, sep='\t')
    print('sites', len(rs), 'with the new columns', sum(1 for r in rs if (r['group'], int(r['pos']), r['base']) in got), file=sys.stderr)


def bg_like(r):
    n, cov, bc, ba = int(r['n']), int(r['cov']), int(r['bg_cov']), int(r['bg_alt'])
    return bc >= BG_MIN and ba >= 2 and ba / bc >= 0.5 * n / max(1, cov) and r['sample_col'] == '0' and r['psv'] == '0'

def p_all(r):
    n = int(r['n']) + int(r['own_alt']); cov = int(r['cov']) + int(r['own_cov'])
    return (r['psv'] == '1' and n >= 2) or (n >= 10 and n >= 0.10 * max(1, cov))

def report(paths):
    for path in paths:
        _, rs = rows(path); rs = [r for r in rs if r['label'] in ('in', 'out')]; y = lambda v: sum(1 for r in v if r['label'] == 'in')
        sh = lambda v: f'{y(v)} of {len(v)} ({y(v) / len(v):.3f})' if v else '0 of 0'
        pr = lambda v: (y(v) / len(v) if v else 0.0, y(v) / max(1, y(rs)))
        P = [r for r in rs if r['p_rule'] == '1']; pp, prc = pr(P)
        print(f'## {path}: judged sites {len(rs)}, in DNA {sh(rs)}; rule P precision {pp:.3f} recall {prc:.3f} kept {len(P)}')
        bg = [r for r in rs if int(r['bg_cov']) >= BG_MIN and r['psv'] == '0']; like = [r for r in bg if bg_like(r)]; rest = [r for r in bg if not bg_like(r)]
        out_bg = [r for r in rs if r['label'] == 'out' and int(r['bg_cov']) >= BG_MIN]; reach = sum(1 for r in out_bg if bg_like(r)) / max(1, len(out_bg))
        a = y(like) / max(1, len(like)); b = y(rest) / max(1, len(rest))
        print(f'sites with any place read {sum(1 for r in rs if int(r["bg_places"]) > 0)}, with bg_cov >= {BG_MIN}: {sum(1 for r in rs if int(r["bg_cov"]) >= BG_MIN)}')
        print(f'B1 background-like in DNA {sh(like)} (bar <= 0.25), others {sh(rest)} (bar >= 0.50), share of not-in-DNA sites with a background that are background-like {reach:.3f} (bar >= 0.10): {"holds" if like and a <= 0.25 and b >= 0.5 and reach >= 0.10 else "FAILS"}')
        drop = [r for r in rs if r['p_rule'] == '0']; sc = [r for r in drop if r['sample_col'] == '1']; s1 = y(sc) / max(1, len(sc)); s2 = y(sc) / max(1, y(drop))
        print(f'B2 dropped by P with a sample column: in DNA {sh(sc)} (bar >= 0.80), = {s2:.3f} of the in-DNA sites P drops (bar >= 0.05): {"holds" if sc and s1 >= 0.8 and s2 >= 0.05 else "FAILS"}')
        PB = [r for r in rs if (r['p_rule'] == '1' or r['sample_col'] == '1') and not bg_like(r)]; bp, br = pr(PB)
        print(f'B3 rule PB precision {bp:.3f} recall {br:.3f} kept {len(PB)} (bars: precision >= {pp + 0.03:.3f}, recall >= {prc:.3f}): {"holds" if bp >= pp + 0.03 and br >= prc else "FAILS"}')
        low = [r for r in rs if int(r['n']) <= 4]; up = [r for r in low if int(r['n']) + int(r['own_alt']) >= 10]
        print(f'C1 sites with n <= 4: {len(low)}, reaching 10 carriers with the own reads {len(up)} ({len(up) / max(1, len(low)):.3f}; bar >= 0.30): {"holds" if low and len(up) >= 0.3 * len(low) else "FAILS"}; those in DNA {sh(up)}')
        print(f'   own reads: sites with any {sum(1 for r in rs if int(r["own_cov"]) > 0)}, with a carrier {sum(1 for r in rs if int(r["own_alt"]) > 0)}; in DNA when own reads cover but none carries {sh([r for r in rs if int(r["own_cov"]) >= 10 and r["own_alt"] == "0"])}, when >= 2 carry {sh([r for r in rs if int(r["own_alt"]) >= 2])}')
        PA = [r for r in rs if p_all(r)]; ap, ar = pr(PA)
        print(f'C2 rule P with all reads: precision {ap:.3f} recall {ar:.3f} kept {len(PA)} (bars: recall >= {prc + 0.05:.3f}, precision >= {pp - 0.02:.3f}): {"holds" if ar >= prc + 0.05 and ap >= pp - 0.02 else "FAILS"}')
        lost = [r for r in rs if int(r['iso_max']) < 2]
        print(f'C3 sites with < 2 carriers in every isoform: {len(lost)} ({len(lost) / max(1, len(rs)):.3f}); in DNA {sh(lost)}')


def selftest():
    assert segments([[(0, 10)], [(5, 15)], [(5, 8), (12, 15)]]) == [(5, 1), (3, 3), (2, 2), (2, 1), (3, 2)]
    assert p_two(1, 0.01) < 1e-12 and 0 < p_two(2, 0.01) < p_two(50, 0.01) < 1 and abs(p_two(2, 0.3) - sum((0.3 * b) ** 2 for b in BIAS)) < 1e-12
    f = 'q 20 2 13 + c 100 50 60 9 11 60 cs:Z::3*ga:2-t:2+cc:1'.split()      # query 2..13: 3 match, 1 mismatch (target g), 2 match, 1 deleted, 2 match, 2 inserted, 1 match
    assert walk(f, {2, 4, 5, 6, 8, 10, 11, 12}) == {2: (50, None), 4: (52, None), 5: (53, 'G'), 6: (54, None), 8: (57, None), 12: (59, None)}
    f[4] = '-'                                                               # the same cs read from the query's end: offset 12 first
    assert walk(f, {12, 9, 8, 3}) == {12: (50, None), 9: (53, 'C'), 8: (54, None)}
    f = 'q 9 0 9 + c 100 10 30 9 20 60 cs:Z::4~gt11ag:5'.split()
    assert walk(f, {3, 4}) == {3: (13, None), 4: (25, None)}
    r = dict(n='2', cov='40', bg_cov='100', bg_alt='4', sample_col='0', psv='0', own_alt='9', own_cov='60')
    assert bg_like(r) and not bg_like(dict(r, bg_alt='1')) and not bg_like(dict(r, psv='1')) and not bg_like(dict(r, bg_cov='40'))
    assert p_all(r) and not p_all(dict(r, own_alt='7')) and p_all(dict(r, own_alt='0', psv='1'))
    print('selftest ok')


if __name__ == '__main__':
    c = sys.argv[1] if len(sys.argv) > 1 else ''
    if c == 'selftest': selftest()
    elif c == 'chance': chance(sys.argv[2], sys.argv[3])
    elif c == 'report': report(sys.argv[2:])
    elif c == 'table':
        th = int(sys.argv[sys.argv.index('--threads') + 1]) if '--threads' in sys.argv else 8
        table(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], th)
    else: sys.exit(__doc__)
