#!/usr/bin/env python3
"""Register 2292. Genomic neighbourhood in place of alignment strength: a relaxed protein rule for loci that lie next to
each other. It only ADDS links to a gene-family table (PREFIX.proteins.pf.union.copies.tsv); no other script is changed.

    neighbour_links.py link TABLE.tsv ASSEMBLY.gtf GENOME.fa OUT_PREFIX [DISTANCE=100000]
    neighbour_links.py dev MISSED_PAIRS.tsv DEFAULT.hits.tsv NEW.hits.tsv [NEW2.hits.tsv ...]   (the scorer's environment, as pairscore.py)
    neighbour_links.py --selftest

Locus = the assembly's same-strand transcripts joined through overlapping exons. Its protein = the longest complete
ATG-to-stop frame among its own transcripts (`transcript_proteins.open_orf`), 50 amino acids or more; a locus without
one takes no part. Its family = the family of the table row that shares most exon bases with it on its strand; a locus
on no row is a family of its own.
Rule: two loci on one chromosome, at most DISTANCE apart (gap between their spans, either strand), not in one family,
are linked when the exact Smith-Waterman alignment of their proteins (parasail, BLOSUM62, gap 11 / 1, as
protein_families.py) has similar positions (substitution score above zero) >= 40 % of its length, a length >= 0.50 of
the longer protein, and a score at or above the floor. Floor, without truth: every pair of neighbouring loci is also
aligned with the second protein REVERSED; the floor is the lowest score that at most 1 in 1,000 of those pairs reaches.
A link joins the two loci's families (single linkage); a linked locus that had no row gets one.
Control: as many pairs of loci from DIFFERENT chromosomes (not in one family, drawn with seed 2292) under the same
rule and floor. Writes OUT_PREFIX.union.copies.tsv, OUT_PREFIX.links.tsv, and one line of counts on stdout."""
import sys, os, re, csv, time, random, collections, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))
MIN_AA, SIMILAR, COVER, RATE, SEED = 50, 40.0, 0.50, 1e-3, 2292

def rule(score, similar, length, lq, ls, floor):                # the relaxed link, from one alignment
    return score >= floor and length > 0 and 100 * similar / length >= SIMILAR and length >= COVER * max(lq, ls)

def floor_of(h, rate=RATE):                                     # score histogram of the reversed pairs -> lowest score that at most `rate` of them reach
    allow = sum(h.values()) * rate; above = 0; lo = max(h) + 1
    for sc in sorted(h, reverse=True):
        if above + h[sc] > allow: break
        above += h[sc]; lo = sc
    return lo, above

def read_gtf(gtf):                                              # -> {(chrom, strand): {transcript: [(start0, end)]}}
    T = collections.defaultdict(lambda: collections.defaultdict(list))
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon' and f[6] in '+-': T[f[0], f[6]][re.search(r'transcript_id "([^"]+)"', f[8]).group(1)].append((int(f[3]) - 1, int(f[4])))
    return T

def group(T):                                                   # -> loci: same-strand transcripts joined through overlapping exons
    L = []
    for (c, st), tx in sorted(T.items()):
        up = {t: t for t in tx}
        def find(x):
            while up[x] != x: up[x] = up[up[x]]; x = up[x]
            return x
        end, last = -1, None
        for a, b, t in sorted((a, b, t) for t, ex in tx.items() for a, b in ex):
            if a < end: up[find(t)] = find(last)
            if b > end: end, last = b, t
        G = collections.defaultdict(dict)
        for t in tx: G[find(t)][t] = sorted(tx[t])
        L += [dict(c=c, st=st, a=min(e[0][0] for e in g.values()), b=max(e[-1][1] for e in g.values()), tx=g) for g in G.values()]
    return L

def blocks(ex):                                                 # exons -> merged blocks
    out = []
    for a, b in sorted(ex):
        if out and a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out

def shared(A, B):                                               # bases two sorted block lists share
    i = j = n = 0
    while i < len(A) and j < len(B):
        n += max(0, min(A[i][1], B[j][1]) - max(A[i][0], B[j][0]))
        if A[i][1] < B[j][1]: i += 1
        else: j += 1
    return n

def proteins(L, fasta):                                         # each locus gets 'aa' and 'tid' (the transcript of its longest open frame) or none
    import pysam, transcript_proteins as TP
    TP.MIN_AA = MIN_AA; fa = pysam.FastaFile(fasta); cur, seq = None, ''
    for x in sorted(L, key=lambda x: x['c']):
        if x['c'] not in fa.references: continue
        if x['c'] != cur: cur, seq = x['c'], fa.fetch(x['c']).upper()
        for t, ex in sorted(x['tx'].items()):
            s = ''.join(seq[a:b] for a, b in ex); s = s if x['st'] == '+' else s.translate(TP.COMP)[::-1]; r = TP.open_orf(s)
            if r and r[1] - r[0] > 3 * len(x.get('aa', '')) + 3: x['aa'], x['tid'] = TP.translate(s[r[0]:r[1] - 3]), t

def families(L, table):                                         # each locus gets 'fam'; -> the table's rows
    rows = [r for r in csv.DictReader(open(table), delimiter='\t')]; idx = collections.defaultdict(list)
    for r in rows:
        ex = blocks(tuple(map(int, e.split('-'))) for e in r['exons'].split(',')); ex = [[a - 1, b] for a, b in ex]; idx[r['chrom'], r['strand']].append((ex[0][0], ex[-1][1], ex, r['family_id']))
    for x in L:
        B = blocks(e for ex in x['tx'].values() for e in ex); best = max(((shared(B, ex), f) for a, b, ex, f in idx.get((x['c'], x['st']), ()) if a < x['b'] and b > x['a']), default=(0, ''))
        x['fam'] = best[1] if best[0] else f"N|{x['c']}:{x['a'] + 1}-{x['b']}{x['st']}"; x['row'] = bool(best[0])
    return rows

def pairs(P, dist):                                             # loci with a protein -> neighbouring pairs (i, j, gap)
    out = []; by = collections.defaultdict(list)
    for i, x in enumerate(P): by[x['c']].append(i)
    for c, I in by.items():
        I.sort(key=lambda i: (P[i]['a'], P[i]['b']))
        for k, i in enumerate(I):
            for j in I[k + 1:]:
                if P[j]['a'] - P[i]['b'] > dist: break
                out.append((i, j, max(0, P[j]['a'] - P[i]['b'])))
    return out

def link(table, gtf, fasta, out, dist=100000, show=True):
    import parasail
    t0 = time.time(); M, o, e = parasail.blosum62, 11, 1; L = group(read_gtf(gtf)); proteins(L, fasta); rows = families(L, table); P = [x for x in L if 'aa' in x]
    N = pairs(P, dist); h = collections.Counter(parasail.sw_striped_sat(P[i]['aa'], P[j]['aa'][::-1], o, e, M).score for i, j, _ in N)
    floor, above = floor_of(h) if h else (10 ** 9, 0); cand = [(i, j, g) for i, j, g in N if P[i]['fam'] != P[j]['fam']]
    def test(i, j):
        r = parasail.sw_stats_striped_sat(P[i]['aa'], P[j]['aa'], o, e, M); return rule(r.score, r.similar, r.length, len(P[i]['aa']), len(P[j]['aa']), floor), r
    links = [(i, j, g, r) for i, j, g in cand for ok, r in [test(i, j)] if ok]
    rnd = random.Random(SEED); ctl = tried = 0; n = 0
    while P and n < len(cand) and tried < 50 * len(cand) + 1000:   # as many pairs from different chromosomes
        i, j = rnd.randrange(len(P)), rnd.randrange(len(P)); tried += 1
        if P[i]['c'] == P[j]['c'] or P[i]['fam'] == P[j]['fam']: continue
        n += 1; ctl += test(i, j)[0]
    up = {}
    def find(x):
        while up.setdefault(x, x) != x: up[x] = up[up[x]]; x = up[x]
        return x
    for i, j, g, r in links:
        a, b = sorted((find(P[i]['fam']), find(P[j]['fam'])), key=lambda f: (f.startswith('N|'), f)); up[b] = a
    new = [dict(r, family_id=find(r['family_id'])) for r in rows]; added = {}
    for i, j, g, r in links:
        for x in (P[i], P[j]):
            if not x['row']: added[x['fam']] = dict(family_id=find(x['fam']), chrom=x['c'], strand=x['st'], exons=','.join(f'{a + 1}-{b}' for a, b in x['tx'][x['tid']]))
    with open(out + '.union.copies.tsv.tmp', 'w') as f:
        f.write('family_id\tchrom\tstrand\texons\n'); f.writelines(f"{r['family_id']}\t{r['chrom']}\t{r['strand']}\t{r['exons']}\n" for r in new + list(added.values()))
    os.replace(out + '.union.copies.tsv.tmp', out + '.union.copies.tsv')
    with open(out + '.links.tsv', 'w') as f:
        f.write('chrom\tlocus_a\tlocus_b\tstrand_a\tstrand_b\tgap\tfamily_a\tfamily_b\taa_a\taa_b\tscore\tpercent_similar\tlength\n')
        for i, j, g, r in links:
            x, y = P[i], P[j]; f.write(f"{x['c']}\t{x['a'] + 1}-{x['b']}\t{y['a'] + 1}-{y['b']}\t{x['st']}\t{y['st']}\t{g}\t{x['fam']}\t{y['fam']}\t{len(x['aa'])}\t{len(y['aa'])}\t{r.score}\t{100 * r.similar / r.length:.1f}\t{r.length}\n")
    big = lambda R: max(collections.Counter(r['family_id'] for r in R).values(), default=0)
    res = dict(loci=len(L), with_protein=len(P), with_protein_under_100=sum(len(x['aa']) < 100 for x in P), with_protein_on_no_row=sum(not x['row'] for x in P), neighbour_pairs=len(N), floor=floor, reversed_at_floor=above,
               candidate_pairs=len(cand), links=len(links), links_opposite_strands=sum(P[i]['st'] != P[j]['st'] for i, j, _, _ in links), links_with_protein_under_100=sum(min(len(P[i]['aa']), len(P[j]['aa'])) < 100 for i, j, _, _ in links),
               rows_added=len(added), families_before=len({r['family_id'] for r in rows}), families_after=len({r['family_id'] for r in new + list(added.values())}), largest_before=big(rows), largest_after=big(new + list(added.values())),
               control_pairs=n, control_links=ctl, seconds=round(time.time() - t0))
    if show: print('\t'.join(f'{k}={v}' for k, v in res.items()))
    return res

def dev(missed, default, *new):                                 # level A: the known pairs missed by the default, by distance and cause, found per table
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'denovo_eval')); import famtruth as F
    G = F.load_genes(); by = collections.defaultdict(list)
    for g in G.values(): by[g['name']].append((g['chrom'], min(a for a, _ in g['exons']), max(b for _, b in g['exons'])))
    def gap(x, y): return min((max(0, max(a, a2) - min(b, b2)) for c, a, b in by[x] for c2, a2, b2 in by[y] if c == c2), default=None)
    H = [{tuple(sorted(l.rstrip('\n').split('\t')[2:4])) for l in open(p)} for p in (default,) + new]
    R = [r for r in csv.DictReader(open(missed), delimiter='\t')]; print(f'known pairs missed at level A: {len(R)}')
    for name, lim in (('within 100 kb', 100000), ('within 1 Mb', 1000000)):
        S = [r for r in R if (d := gap(r['gene_a'], r['gene_b'])) is not None and d <= lim]; short = [r for r in S if r['cause'].startswith('no open frame')]
        print(f"{name}: {len(S)} (missed for a short protein {len(short)}); already in the default's hits {sum(tuple(sorted((r['gene_a'], r['gene_b']))) in H[0] for r in S)}")
        for p, h in zip(new, H[1:]):
            got = [r for r in S if tuple(sorted((r['gene_a'], r['gene_b']))) in h]; c = collections.Counter(r['cause'] for r in got); a = collections.Counter(r['cause'] for r in S)
            print(f'  found in {os.path.basename(p)}: {len(got)}; by cause (found / missed): ' + '; '.join(f'{k} {c[k]} / {a[k]}' for k, _ in a.most_common()))

def selftest():
    assert rule(60, 40, 100, 100, 200, 60) and not rule(59, 40, 100, 100, 200, 60) and not rule(60, 39, 100, 100, 200, 60) and not rule(60, 60, 99, 100, 200, 60) and not rule(60, 0, 0, 1, 1, 0)
    assert floor_of(collections.Counter({30: 9990, 40: 9, 50: 1})) == (40, 10) and floor_of(collections.Counter({30: 10})) == (31, 0)
    assert shared([[0, 10], [20, 30]], [[5, 25]]) == 10 and blocks([(5, 9), (0, 6), (20, 30)]) == [[0, 9], [20, 30]]
    L = group({('c', '+'): {'t1': [(0, 10), (50, 60)], 't2': [(55, 70)], 't3': [(100, 120)]}, ('c', '-'): {'t4': [(0, 10)]}}); assert sorted((x['a'], x['b'], x['st'], len(x['tx'])) for x in L) == [(0, 10, '-', 1), (0, 70, '+', 2), (100, 120, '+', 1)]
    import pysam, transcript_proteins as TP; rnd = random.Random(1); aa = 'ACDEFGHIKLMNPQRSTVWY'; cod = {}
    for k, v in TP.AAS.items(): cod.setdefault(v, k)
    P1 = ''.join(rnd.choice(aa) for _ in range(120)); mut = lambda p, r: ''.join(rnd.choice(aa) if rnd.random() < r else x for x in p); gene = lambda p: 'ATG' + ''.join(cod[x] for x in p) + 'TAA'
    dna = lambda n: ''.join(rnd.choice('ACGT') for _ in range(n)); g1, g2, g3, g4, g5 = gene(P1), gene(mut(P1, 0.4)), gene(mut(P1, 0.4)), gene(mut(P1, 0.4)), gene(''.join(rnd.choice(aa) for _ in range(120)))
    c1 = dna(1000) + g1 + dna(30000) + g2 + dna(250000) + g3 + dna(20000) + g5 + dna(1000); c2 = dna(500) + g4 + dna(500)
    at = lambda s, g: (s.index(g), s.index(g) + len(g))
    with tempfile.TemporaryDirectory() as w:
        open(w + '/g.fa', 'w').write(f'>c1\n{c1}\n>c2\n{c2}\n'); pysam.faidx(w + '/g.fa')
        ex = {'a': ('c1', at(c1, g1)), 'b': ('c1', at(c1, g2)), 'c': ('c1', at(c1, g3)), 'e': ('c1', at(c1, g5)), 'd': ('c2', at(c2, g4))}
        open(w + '/x.gtf', 'w').write(''.join(f'{c}\tr\texon\t{a + 1}\t{b}\t.\t+\t.\ttranscript_id "{t}";\n' for t, (c, (a, b)) in ex.items()))
        open(w + '/t.tsv', 'w').write('family_id\tchrom\tstrand\texons\n' + f"U0\tc1\t+\t{ex['a'][1][0] + 1}-{ex['a'][1][1]}\nU1\tc2\t+\t{ex['d'][1][0] + 1}-{ex['d'][1][1]}\n")
        r = link(w + '/t.tsv', w + '/x.gtf', w + '/g.fa', w + '/o', 100000, show=False)
        assert (r['with_protein'], r['with_protein_on_no_row'], r['neighbour_pairs'], r['links'], r['rows_added'], r['largest_before'], r['largest_after'], r['links_opposite_strands']) == (5, 3, 2, 1, 1, 1, 2, 0), r
        T = [l.split('\t')[:2] for l in open(w + '/o.union.copies.tsv')][1:]; assert T == [['U0', 'c1'], ['U1', 'c2'], ['U0', 'c1']] and len(open(w + '/o.links.tsv').readlines()) == 2, T
        r = link(w + '/t.tsv', w + '/x.gtf', w + '/g.fa', w + '/copies', 1000000, show=False); assert r['links'] == 3 and r['largest_after'] == 3 and r['neighbour_pairs'] == 6, r   # a-b, a-c, b-c; the unrelated e stays out
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif len(a) in (5, 6) and a[0] == 'link': link(*a[1:5], *(int(x) for x in a[5:]))
    elif len(a) >= 4 and a[0] == 'dev': dev(*a[1:])
    else: sys.exit(__doc__)
