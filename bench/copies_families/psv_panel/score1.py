#!/usr/bin/env python3
"""row 2444 step 1:
  score1.py ties BAM OUT.tsv.gz             reads with >= 2 loci in the ms band (the planted tie table; first column = read)
  score1.py score TAG BAM ASSIGN.tsv PLANTED.tsv   methods M1-M5 x tier (PREREG.md step 1)"""
import collections, csv, gzip, os, sys
import pysam
sys.path.insert(0, '/home/hpc/v138da/v138da13/Rustle/bench/copies_families')
from near_tie_psv import loci_with_records

BAND, BIN = 10, 100_000


def reads_of(bam):
    recs = collections.OrderedDict()
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if not r.is_unmapped and not r.is_supplementary: recs.setdefault(r.query_name, []).append(r)
    return recs


def band(L):
    top = max(x['ms'] for x in L); return [i for i, x in enumerate(L) if x['ms'] >= top - BAND]


def ties(bam, out):
    n = 0
    with gzip.open(out, 'wt') as w:
        w.write('read\tlocus\tgap\tbest_ms\tprimary\n')
        for q, rs in reads_of(bam).items():
            if len(band(loci_with_records(rs))) >= 2: w.write(f'{q}\t.\t0\t0\t0\n'); n += 1
    print('planted reads with a rival in the ms band', n)


def score(tag, bam, assign, planted, extra=None):
    A = f'/anvme/workspace/v138da13-rustle/r2429_family_sites/{tag}/g.' if tag in ('kb', 'hg') else f'/anvme/workspace/v138da13-rustle/r2444_similar_copy_psvs/apes/{tag}/g.'
    P = {r['gene']: r for r in csv.DictReader(open(planted), delimiter='\t')}
    mem = collections.defaultdict(list); span = {}
    for r in csv.DictReader(open(A + 'fam.copies.tsv'), delimiter='\t'):
        c, s, e = r['chrom'], int(r['locus_start']), int(r['locus_end'])
        for b in range(s // BIN, (e - 1) // BIN + 1): mem[c, b].append((s, e, r['gene_id'], r['family_id']))
        span.setdefault(r['gene_id'], set()).update({f'{c}:{s + 1}-{e}', f'{c}:{s}-{e}'})
    ident = {}
    for l in open(A + 'fam.loci.gated.paf'):
        p = l.split('\t'); al = int(p[10])
        if al: k = frozenset((p[0], p[5])); ident[k] = max(ident.get(k, 0), int(p[9]) / al)
    def member(L):
        best, ov = None, 0
        for s, e, g, f in mem.get((L['chrom'], L['s'] // BIN), ()):
            o = min(e, L['e']) - max(s, L['s'])
            if o > ov: best, ov = (g, f), o
        return best
    def tier(a, b):
        if not a or not b or a[1] != b[1] or a[0] == b[0]: return 'no family pair'
        v = [ident[k] for x in span.get(a[0], ()) for y in span.get(b[0], ()) for k in [frozenset((x, y))] if k in ident]
        if not v: return 'no family pair'
        i = max(v)
        return 'identical' if i >= 1 else '>=0.999' if i >= .999 else '0.995-0.999' if i >= .995 else '0.99-0.995' if i >= .99 else '<0.99'
    G = {r['read']: r for r in csv.DictReader(open(assign), delimiter='\t')}
    if extra:                                   # step 5: realign.py's columns joined on the read name
        for r in csv.DictReader(open(extra), delimiter='\t'): G.setdefault(r['read'], {}).update(r)
    X = collections.defaultdict(collections.Counter); tot = collections.Counter()
    for q, rs in reads_of(bam).items():
        gene = q.split('|')[0]; d = P[gene]; tot['reads'] += 1
        L = loci_with_records(rs); cand = band(L)
        org = [i for i in cand if L[i]['chrom'] == d['chrom'] and L[i]['s'] < int(d['locus_end']) and int(d['locus_start']) < L[i]['e']]
        if len(cand) < 2: tot['no rival'] += 1; continue
        if not org: tot['origin not a candidate'] += 1; continue
        o = org[0]; rival = max((i for i in cand if i != o), key=lambda i: L[i]['ms'])
        t = tier(member(L[o]), member(L[rival])); c = X[t]; c['judged'] += 1
        pi = next((i for i, x in enumerate(L) if x['primary']), None)
        hi = max(range(len(L)), key=lambda i: L[i]['AS'])
        g = G.get(q, {})
        picks = {'M1 primary': pi, 'M2 best-AS move': hi if pi is None or L[hi]['AS'] > L[pi]['AS'] else pi}
        for m, col in (('M3 ref vote', 'ref_pick'), ('M4 pileup vote', 'pileup_pick'), ('M5 likelihood', 'lik_pick'), ('M8 realign band', 'rb_pick'), ('M9 realign family', 'rf_pick')):
            v = g.get(col, 'NA'); picks[m] = None if v in ('NA', 'None', '') else int(v)
        for m, k in picks.items():
            if k is None: continue
            c[m + ' assigned'] += 1; c[m + ' right'] += k == o
        if DUMP is not None: DUMP.append((tag, q, t, *('NA' if picks[m] is None else int(picks[m] == o) for m in PM)))
        for M, col in (('M6', 'lik_set'), ('M7', 'pair_set'), ('M8-set', 'rb_set')):
            cs = g.get(col)
            if not cs: continue
            S = set(map(int, cs.split(','))); c[M + ' judged'] += 1
            if len(S) < len(cand):
                c[M + ' assigned'] += 1; c[M + ' right'] += o in S; c[M + ' size'] += len(S); c[M + ' frac'] += len(S) / len(cand); c[M + ' single'] += len(S) == 1
        for m in ('M5 likelihood', 'M8 realign band'):
            if picks[m] is not None: c['B3 ' + m + ' wrong'] += picks[m] != o; c['B3 ' + m + ' M1 wrong'] += picks['M1 primary'] != o
    print(f"== {tag}: planted reads {tot['reads']}; no rival in the band {tot['no rival']}; origin not among candidates {tot['origin not a candidate']}")
    M = ['M1 primary', 'M2 best-AS move', 'M3 ref vote', 'M4 pileup vote', 'M5 likelihood'] + (['M8 realign band', 'M9 realign family'] if extra else [])
    print('tier\tjudged\t' + '\t'.join(f'{m} reach/acc' for m in M))
    for t in ['identical', '>=0.999', '0.995-0.999', '0.99-0.995', '<0.99', 'no family pair']:
        c = X[t]
        if not c['judged']: continue
        cell = lambda m: f"{c[m + ' assigned'] / c['judged']:.3f}/{c[m + ' right'] / c[m + ' assigned']:.3f}" if c[m + ' assigned'] else '0/-'
        print(f"{t}\t{c['judged']}\t" + '\t'.join(cell(m) for m in M))
    # bars B1-B4 on tiers with >= 50 judged reads
    for B in ['M5 likelihood'] + (['M8 realign band'] if extra else []):
        b = B.split()[0]
        for t in ['>=0.999', '0.995-0.999', '0.99-0.995']:
            c = X[t]
            if c['judged'] < 50: print(f'{t}: {c["judged"]} judged < 50, bars not judged'); continue
            a = c[B + ' assigned']; acc = c[B + ' right'] / a if a else 0
            print(f"B1 {t} {b} accuracy {acc:.3f} (>= 0.95): {'HOLDS' if a and acc >= .95 else 'FAILS'}")
            if t != '0.99-0.995':
                r = a / c['judged']; print(f"B2 {t} {b} reach {r:.3f} (>= 0.5): {'HOLDS' if r >= .5 else 'FAILS'}")
        w5 = sum(X[t]['B3 ' + B + ' wrong'] for t in X); w1 = sum(X[t]['B3 ' + B + ' M1 wrong'] for t in X)
        print(f"B3 on reads {b} assigns (all tiers): {b} wrong {w5}, M1 wrong {w1}: {'HOLDS' if w5 <= w1 else 'FAILS'}")
    for M in ('M6', 'M7', 'M8-set'):
        if any(X[t][M + ' judged'] for t in X):
            print(M + ' set-valued: tier\tjudged\treach\taccuracy (origin in set)\tmean |S|\tmean |S| / candidates\tsingletons')
            for t in ['identical', '>=0.999', '0.995-0.999', '0.99-0.995', '<0.99', 'no family pair']:
                c = X[t]; a = c[M + ' assigned']
                if not c[M + ' judged']: continue
                print(f"  {t}\t{c[M + ' judged']}\t{a / c[M + ' judged']:.3f}\t" + (f"{c[M + ' right'] / a:.3f}\t{c[M + ' size'] / a:.2f}\t{c[M + ' frac'] / a:.3f}\t{c[M + ' single'] / a:.3f}" if a else '-\t-\t-\t-'))
            for t in ['identical', '>=0.999', '0.995-0.999', '0.99-0.995']:
                c = X[t]; a = c[M + ' assigned']
                if c[M + ' judged'] < 50: print(f'  {M} C bars {t}: {c[M + " judged"]} judged < 50, not judged'); continue
                acc = c[M + ' right'] / a if a else 0
                print(f"  {M} C1 {t} accuracy {acc:.3f} (>= 0.95): {'HOLDS' if a and acc >= .95 else 'FAILS' if a else 'NOT JUDGED (none assigned)'}")
                if t in ('>=0.999', '0.995-0.999'):
                    r = a / c[M + ' judged']; f = c[M + ' frac'] / a if a else 1
                    print(f"  {M} C2 {t} reach {r:.3f} (>= 0.5): {'HOLDS' if r >= .5 else 'FAILS'}; C3 mean |S|/candidates {f:.3f} (<= 0.5): {'HOLDS' if f <= .5 else 'FAILS'}")
    c = X['identical']
    for B in ['M5 likelihood'] + (['M8 realign band'] if extra else []):
        if c['judged'] >= 50:
            r = c[B + ' assigned'] / c['judged']; print(f"B4 identical {B.split()[0]} assigns {r:.3f} (<= 0.05): {'HOLDS' if r <= .05 else 'FAILS'}")
        else: print(f'B4 identical: {c["judged"]} judged < 50, not judged')


PM = ['M1 primary', 'M5 likelihood', 'M8 realign band']
DUMP = [] if os.environ.get('SCORE1_DUMP') else None      # goal 2 step 10: per-read rows for pooling several samples


def pool(*paths):
    """per-read dumps -> reach / accuracy per tier and bars B1-B4 for M5 and the realign column (M8 / M10 / M11), pooled"""
    X = collections.defaultdict(collections.Counter)
    for p in paths:
        for l in open(p):
            f = l.rstrip('\n').split('\t'); c = X[f[2]]; c['judged'] += 1
            for m, v in zip(PM, f[3:]):
                if v != 'NA': c[m + ' n'] += 1; c[m + ' k'] += int(v)
            for m, v in zip(PM[1:], f[4:]):
                if v != 'NA': c['B3 ' + m] += 1 - int(v); c['B3 M1 ' + m] += 1 - int(f[3])
    T = ['identical', '>=0.999', '0.995-0.999', '0.99-0.995', '<0.99', 'no family pair']
    print('pooled tier\tjudged\t' + '\t'.join(f'{m} reach/acc' for m in PM))
    for t in T:
        c = X[t]
        if c['judged']: print(f"{t}\t{c['judged']}\t" + '\t'.join(f"{c[m + ' n'] / c['judged']:.3f}/{c[m + ' k'] / c[m + ' n']:.3f}" if c[m + ' n'] else '0/-' for m in PM))
    for m in PM[1:]:
        b = m.split()[0]
        for t in T[1:4]:
            c = X[t]
            if c['judged'] < 50: print(f'{t}: {c["judged"]} judged < 50, bars not judged'); continue
            a = c[m + ' n']; acc = c[m + ' k'] / a if a else 0
            print(f"B1 {t} {b} accuracy {acc:.3f} (>= 0.95): {'HOLDS' if a and acc >= .95 else 'FAILS'}")
            if t != '0.99-0.995': print(f"B2 {t} {b} reach {a / c['judged']:.3f} (>= 0.5): {'HOLDS' if a / c['judged'] >= .5 else 'FAILS'}")
        w, w1 = sum(X[t]['B3 ' + m] for t in X), sum(X[t]['B3 M1 ' + m] for t in X)
        print(f"B3 {b} wrong {w} v primary {w1} on the same reads: {'HOLDS' if w <= w1 else 'FAILS'}")
        c = X['identical']
        if c['judged'] >= 50: r = c[m + ' n'] / c['judged']; print(f"B4 identical {b} assigns {r:.3f} (<= 0.05): {'HOLDS' if r <= .05 else 'FAILS'}")


if __name__ == '__main__':
    if sys.argv[1] == 'ties': ties(*sys.argv[2:4])
    elif sys.argv[1] == 'pool': pool(*sys.argv[2:])
    else:
        score(*sys.argv[2:7])
        if DUMP is not None:
            with open(os.environ['SCORE1_DUMP'], 'w') as w: w.writelines('\t'.join(map(str, r)) + '\n' for r in DUMP)
