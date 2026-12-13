#!/usr/bin/env python3
"""PREREG r2071 (docs/PREREG_error_background_2026-12-02.md), step 0: would a family-wide error background remove the
sequence test's false sequences? On HG002 (row 1931 run), each non-reference sequence (>= 3 reads) gets row 1931's verdict
(its reads' alleles found at the best haplotype hit / one lower place / partly / nowhere; logic copied from
r1931_hg002_sequences/explain.py). For each of its variant sites, BACKGROUND = reads of the same tied group whose sequence
does not list that site; a site is ERROR-LIKE when >= MINALT background reads and >= RATE of the background reads that span
it carry the same variant. A sequence is ERROR-EXPLAINED when every site is error-like.

  error_background_step0.py score MAT.sam PAT.sam RUN_DIR BAM
  error_background_step0.py --selftest"""
import sys, re, csv, collections
csv.field_size_limit(sys.maxsize)
MINALT, RATE = 2, 0.02

def parse_site(x):
    """'1097046SA' -> (pos1, 'S', 'A'); '1097184IAGTT' -> (pos1, 'I', 'AGTT')"""
    m = re.match(r'(\d+)([SI])([A-Z]+)$', x); return (int(m.group(1)), m.group(2), m.group(3)) if m else None

def calls(rec, sites):
    """{site: True / False if the read spans it and does / does not carry the variant, None if it does not span it}"""
    seq = rec.query_sequence; out = {x: None for x in sites}
    if seq is None: return out
    base = {}; ins = {}; last = None; run = []
    for qp, rp in rec.get_aligned_pairs():  # insertion anchored after reference base `last`
        if rp is None:
            if qp is not None: run.append(seq[qp])
            continue
        if run and last is not None: ins[last] = ''.join(run)
        run = []; last = rp; base[rp] = seq[qp] if qp is not None else None
    for x in sites:
        p, k, alt = x; p0 = p - 1
        if not (rec.reference_start <= p0 < rec.reference_end): continue
        if k == 'S': out[x] = (base[p0] == alt) if p0 in base else None
        else: out[x] = any(ins.get(a) == alt for a in (p0 - 1, p0))
    return out

def carries(rec, site): return calls(rec, [site])[site]

def hits(sam, tag):  # from r1931 explain.py, unchanged
    out = collections.defaultdict(list)
    for l in open(sam):
        if l[0] == '@': continue
        f = l.split('\t'); fl = int(f[1])
        if fl & 4 or fl & 2048: continue
        ops = re.findall(r'(\d+)([MIDNSHP=X])', f[5]); nm = int(re.search(r'\tNM:i:(\d+)', l).group(1))
        c = nm + sum(int(n) for n, o in ops if o in 'SH'); L = sum(int(n) for n, o in ops if o in 'SHI=XM'); st = {}; qp = 0
        for n, o in ops:
            n = int(n)
            if o in '=X':
                for i in range(n): q = qp + i; st[L - 1 - q if fl & 16 else q] = (o == '=')
                qp += n
            elif o in 'SHI': qp += n
        out[f[0]].append((c, tag, f[2], int(f[3]), st))
    return out

G = {}  # shared with the forked workers

def one(r):
    import pysam
    H, ex, loc, bygroup = G['H'], G['ex'], G['loc'], G['bygroup']
    if 'B' not in G: G['B'] = pysam.AlignmentFile(G['bam'])
    B = G['B']; L1 = r['read_at']
    if L1 not in ex: return None, None
    sites = {int(re.match(r'(\d+)', x).group(1)) - 1 for x in r['alleles'].split(',') if re.match(r'\d+S', x)}
    if not sites: return 'sequences without a substitution', None
    want = set(r['read_names'].split(',')); c = loc[L1]; a = min(x for x, _ in ex[L1]); b = max(y for _, y in ex[L1]); vp = {}
    for rec in B.fetch(c, a - 1, b):
        q = rec.query_name
        if q not in want or rec.is_supplementary or q in vp: continue
        L = rec.infer_read_length(); vp[q] = [L - 1 - qp if rec.is_reverse else qp for qp, rp in rec.get_aligned_pairs(matches_only=True) if rp in sites]
    best_ok = one_ok = n = 0
    for q, pos in vp.items():
        if not pos or q not in H: continue
        n += 1; hs = sorted(H[q], key=lambda h: h[0]); bc = hs[0][0]
        share = lambda h: sum(1 for p in pos if h[4].get(p) is True) / len(pos)
        if max(share(h) for h in hs if h[0] == bc) >= 0.8: best_ok += 1
        if [h for h in hs if share(h) >= 0.8]: one_ok += 1
    if not n: return 'sequences with no read on a haplotype', None
    v = ('best' if best_ok >= 0.8 * n else 'one lower' if one_ok >= 0.8 * n else 'partly' if one_ok >= 0.2 * n else 'nowhere')
    # background at each site of this sequence: one pass over the reads of the group, all sites at once
    mine = [x for x in r['alleles'].split(',') if parse_site(x)]; S = {x: parse_site(x) for x in mine}
    bg = {x: set() for x in mine}
    for o in bygroup[r['group']]:
        oa = set(o['alleles'].split(',')); names = o['read_names'].split(',')
        for x in mine:
            if x not in oa: bg[x].update(names)
    allbg = set().union(*bg.values()) if bg else set(); seen = {x: {} for x in mine}; done = set()
    if mine:
        lo = min(s[0] for s in S.values()); hi = max(s[0] for s in S.values())
        for rec in B.fetch(c, max(0, lo - 2), hi + 1):
            q = rec.query_name
            if q not in allbg or q in done or rec.is_supplementary: continue
            done.add(q); k = calls(rec, [S[x] for x in mine if q in bg[x]])
            for x in mine:
                if q in bg[x] and k.get(S[x]) is not None: seen[x][q] = k[S[x]]
    el = []
    for x in mine:
        alt = sum(seen[x].values()); span = len(seen[x])
        el.append((S[x][1], bool(alt >= MINALT and span and alt / span >= RATE), alt, span))
    allel = bool(el) and all(e[1] for e in el)
    return v, (r['group'], r['candidate'], v, len(el), sum(1 for e in el if e[1]), int(allel),
               ';'.join(f'{k}{int(e)}:{a}/{s}' for k, e, a, s in el[:12]))

def score(mat, pat, K, bam, workers=8):
    from multiprocessing import Pool
    H = hits(mat, 'M')
    for q, v in hits(pat, 'P').items(): H[q] += v
    ex = collections.defaultdict(list); loc = {}
    for l in open(K + '/g.multicopy.gtf'):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1); ex[g].append((int(f[3]), int(f[4]))); loc[g] = f[0]
    allrows = list(csv.DictReader(open(K + '/g.copies.sequences.tsv'), delimiter='\t'))
    bygroup = collections.defaultdict(list)
    for r in allrows: bygroup[r['group']].append(r)
    rows = [r for r in allrows if int(r['reads']) >= 3 and r['alleles'] != 'reference']
    G.update(H=H, ex=ex, loc=loc, bygroup=bygroup, bam=bam)
    res = collections.Counter(); out = []
    with Pool(workers) as P:
        for i, (k, o) in enumerate(P.imap(one, rows, chunksize=4)):
            if k: res[k] += 1
            if o: res['sequences'] += 1; out.append(o)
            if i % 100 == 0: print(f'{i} of {len(rows)}', file=sys.stderr, flush=True)
    print('group\tcandidate\tverdict\tsites\terror_like_sites\terror_explained\tsites_detail(first 12: type error_like:alt/span)')
    for o in out: print(*o, sep='\t')
    for k, v in res.items(): print(f'# {k}\t{v}')
    S = collections.Counter(); T = collections.Counter(); ST = collections.Counter()
    for o in out: S[o[2]] += 1; T[o[2]] += o[5]; ST[(o[2], 'sites')] += o[3]; ST[(o[2], 'el')] += o[4]
    for v in ('best', 'one lower', 'partly', 'nowhere'):
        print(f'# {v}: error-explained {T[v]} of {S[v]}; error-like sites {ST[(v, "el")]} of {ST[(v, "sites")]}')
    ok0 = (res['best'], res['one lower'], res['partly'], res['nowhere']) == (459, 58, 74, 98)
    print(f'# S0 reproduces row 1931 (459 / 58 / 74 / 98): {res["best"]} / {res["one lower"]} / {res["partly"]} / {res["nowhere"]} -> ' + ('HOLDS' if ok0 else 'FAILS'))
    fn = T['nowhere'] / max(1, S['nowhere']); fb = T['best'] / max(1, S['best'])
    print(f'# E1 nowhere error-explained {fn:.3f} (bar >= 0.10), confirmed at best hit {fb:.3f} (bar <= 0.05) -> '
          + ('GO: build the background as a registered row' if ok0 and fn >= 0.10 and fb <= 0.05 else 'CLOSED' if ok0 else 'not read (S0 fails)'))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert parse_site('1097046SA') == (1097046, 'S', 'A') and parse_site('1097184IAGTT') == (1097184, 'I', 'AGTT')
        class R:  # minimal stand-in for a pysam record
            def __init__(s, start, seq, pairs): s.reference_start, s.query_sequence, s.p = start, seq, pairs; s.reference_end = max(r for _, r in pairs if r is not None) + 1
            def get_aligned_pairs(s): return s.p
        r = R(10, 'ACGTTA', [(0, 10), (1, 11), (2, None), (3, None), (4, 12), (5, 13)])  # insertion 'GT' after ref 11
        assert carries(r, (12, 'I', 'GT')) is True and carries(r, (12, 'I', 'G')) is False
        assert carries(r, (11, 'S', 'A')) is True and carries(r, (12, 'S', 'A')) is False and carries(r, (99, 'S', 'A')) is None
        print('selftest ok')
    else: score(*a[1:5], workers=int(a[5]) if len(a) > 5 else 8)
