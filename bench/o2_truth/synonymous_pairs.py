#!/usr/bin/env python3
"""Synonymous difference of two loci linked by shared exons: an AGE for the graph-to-graph comparison (step 0, 2026-12-05).

    synonymous_pairs.py EXON_FAMILIES_PREFIX FAMILIES.gtf GENOME.fa PAIRS.tsv OUT    (env as pairscore.py; python with pysam)
    synonymous_pairs.py --selftest

EXON_FAMILIES_PREFIX.{loci.tsv,fa,paf,edges.tsv} are row 2035's (one sequence per locus = its exons joined in genome order);
PAIRS.tsv is graph_pair_similarity.py's table (class same / older / unrelated, ID, Clocus) for the same edges, or
EXON_FAMILIES_PREFIX.edges.tsv itself (no truth classes: only OUT.syn.tsv is of use then).
Frame of a locus, no annotation: the longest stop-free window (>= MIN_CODONS codons) over its isoforms. For a linked pair the
codons of that frame are read on the exon alignment: a codon counts when its three bases are aligned to three bases of the
other locus (no N). Through the genetic code: identical, synonymous (same amino acid, other codon), nonsynonymous. Both
loci's frames are used when both have one; the counts are pooled.
  SYN = synonymous / (identical + synonymous)        the share of amino-acid-preserving codons that changed: neutral age
  NON = nonsynonymous / codons
Rows 2036 / 2037 found that no pairwise score separates a family from its older relatives except the intron-inclusive
locus coverage, which loses members whose introns are not covered. SYN needs exons only.
shortcut: the longest open window stands for the reading frame; a locus without one (non-coding, short) gives no SYN.
shortcut: counts are not corrected for multiple hits or codon degeneracy (not a dS); saturates for old pairs."""
import sys, os, re, collections

MIN_CODONS = 100
COMP = str.maketrans('ACGTN', 'TGCAN')
AAS = dict(zip((a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'), 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))

def open_window(s):                                             # longest stop-free window of the three frames -> (start, end)
    best = (0, 0)
    for f in range(3):
        a = f
        for i in list(range(f, len(s) - 2, 3)) + [None]:
            if i is None or AAS.get(s[i:i + 3], 'X') == '*':
                e = a + (len(s) - a) // 3 * 3 if i is None else i
                if e - a > best[1] - best[0]: best = (a, e)
                if i is not None: a = i + 3
    return best

def partners(cg, strand, qs, qe, ts, qseq, tseq):               # one alignment -> {query pos: target base as on the query's forward
    q2t, t2q = {}, {}                                           # strand}, {target pos: query base as on the target's forward strand}
    L = len(qseq); q = qs if strand == '+' else L - qe; t = ts; rc = qseq.translate(COMP)[::-1] if strand == '-' else qseq
    for n, o in re.findall(r'(\d+)([MIDN=X])', cg):
        n = int(n)
        if o in 'M=X':
            for k in range(n):
                qb, tb = rc[q + k], tseq[t + k]; t2q[t + k] = qb
                if strand == '+': q2t[q + k] = tb
                else: q2t[L - 1 - (q + k)] = tb.translate(COMP)
            q += n; t += n
        elif o == 'I': q += n
        else: t += n
    return q2t, t2q

def count(codons, seq, strand, other):                          # codons: joined positions of each codon in coding order
    c = collections.Counter()
    for p in codons:
        a = ''.join(seq[x] for x in p); b = ''.join(other.get(x, '-') for x in p)
        if strand == '-': a, b = a.translate(COMP), b.translate(COMP)
        if 'N' in a or 'N' in b or '-' in b: continue
        c['identical' if a == b else 'synonymous' if AAS[a] == AAS[b] else 'nonsynonymous'] += 1
    return c

def auc(pos, neg):
    v = sorted([(s, 1) for s in pos] + [(s, 0) for s in neg]); r = 0.0; i = 0
    while i < len(v):
        j = i
        while j < len(v) and v[j][0] == v[i][0]: j += 1
        r += sum(x[1] for x in v[i:j]) * ((i + j + 1) / 2); i = j
    return (r - len(pos) * (len(pos) + 1) / 2) / max(1, len(pos) * len(neg))

def selftest():
    s = 'TAGATGGCTGAAAAGTAATGACCGTTAGC'; a, b = open_window(s)   # against a brute force over every in-frame stretch
    free = lambda x, y: all(AAS[s[i:i + 3]] != '*' for i in range(x, y, 3))
    assert free(a, b) and b - a == max(y - x for x in range(len(s)) for y in range(x, len(s) + 1, 3) if free(x, y)), (a, b)
    q = 'ATGGCTGAAAAG'; t = 'ATGGCCGAAAGG'                       # GCT>GCC synonymous, AAG>AGG nonsynonymous
    q2t, t2q = partners('12M', '+', 0, 12, 0, q, t); cod = [(i, i + 1, i + 2) for i in range(0, 12, 3)]
    assert count(cod, q, '+', q2t) == {'identical': 2, 'synonymous': 1, 'nonsynonymous': 1}
    assert count(cod, t, '+', t2q) == {'identical': 2, 'synonymous': 1, 'nonsynonymous': 1}
    rq = q.translate(COMP)[::-1]                                 # the query on the other strand: same counts from both sides
    q2t, t2q = partners('12M', '-', 0, 12, 0, rq, t)
    assert count(cod, t, '+', t2q) == {'identical': 2, 'synonymous': 1, 'nonsynonymous': 1}
    rcod = [(11 - i, 10 - i, 9 - i) for i in range(0, 12, 3)]   # a minus-strand locus: coding order runs down the joined sequence
    assert count(rcod, rq, '-', q2t) == {'identical': 2, 'synonymous': 1, 'nonsynonymous': 1}, count(rcod, rq, '-', q2t)
    assert abs(auc([3, 2], [1, 2]) - 0.875) < 1e-9
    print('selftest ok')

def main(pre, gtf, genome, pairs, out):
    import pysam
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'denovo_eval')); import famtruth as F
    L = {}
    for l in open(pre + '.loci.tsv'):
        g, c, st, rd, e = l.rstrip('\n').split('\t'); L[g] = (c, st, [tuple(map(int, x.split('-'))) for x in e.split(',')])
    P = [l.rstrip('\n').split('\t') for l in open(pairs)]; hdr = P[0]; P = P[1:]; col = {h: i for i, h in enumerate(hdr)}
    if 'class' not in col:                                       # exon_families.py's edges table (no truth: gorilla, register 2142)
        k = col['kind']; P = [[r[0], r[1], '0', '0', 'None', 'None', 'unjudged'] for r in P if r[k].strip() == 'spliced']
        hdr = ['a', 'b', 'ID', 'Clocus', 'gene_a', 'gene_b', 'class']; col = {h: i for i, h in enumerate(hdr)}
    need = {x for r in P for x in r[:2]}
    seq, k = {}, None
    for l in open(pre + '.fa'):
        if l[0] == '>': k = l[1:].strip(); seq[k] = [] if k in need else None
        elif seq[k] is not None: seq[k].append(l.strip())
    seq = {g: ''.join(v) for g, v in seq.items() if v is not None}
    tx = collections.defaultdict(lambda: collections.defaultdict(list))
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
            if g in need: tx[g][re.search(r'transcript_id "([^"]+)"', f[8]).group(1)].append((int(f[3]) - 1, int(f[4])))
    fa = pysam.FastaFile(genome); codons = {}
    for g in need:
        c, st, ex = L[g]; off, x = {}, 0                        # genome position -> joined position
        for a, b in ex: off[a] = x; x += b - a
        starts = [a for a, _ in ex]
        def joined(p):
            import bisect
            i = bisect.bisect_right(starts, p) - 1; return off[starts[i]] + p - starts[i]
        best = None
        for t, e in tx[g].items():
            e.sort(); s = ''.join(fa.fetch(c, a, b) for a, b in e).upper(); gp = [p for a, b in e for p in range(a, b)]
            if st == '-': s = s.translate(COMP)[::-1]; gp = gp[::-1]
            a, b = open_window(s)
            if (b - a) // 3 >= MIN_CODONS and (best is None or b - a > len(best)): best = gp[a:b]
        if best: codons[g] = [tuple(joined(p) for p in best[i:i + 3]) for i in range(0, len(best), 3)]
    want = {(r[0], r[1]) for r in P}; part = collections.defaultdict(lambda: ({}, {}))
    for l in open(pre + '.paf'):
        f = l.rstrip('\n').split('\t'); a, b = f[0], f[5]
        if (a, b) in want: key, flip = (a, b), False
        elif (b, a) in want: key, flip = (b, a), True
        else: continue
        q2t, t2q = partners(re.search(r'cg:Z:(\S+)', l).group(1), f[4], int(f[2]), int(f[3]), int(f[7]), seq[a], seq[b])
        da, db = part[key]
        for k, v in (t2q if flip else q2t).items(): da.setdefault(k, v)
        for k, v in (q2t if flip else t2q).items(): db.setdefault(k, v)
    G = F.load_genes('human'); sym = lambda x: G[x]['name'] if x in G else None
    rows = []
    with open(out + '.syn.tsv', 'w') as w:
        w.write('\t'.join(hdr) + '\tcodons\tidentical\tsynonymous\tnonsynonymous\tSYN\tNON\tsame_symbol\n')
        for r in P:
            a, b = r[0], r[1]; da, db = part[(a, b)]; c = collections.Counter()
            if a in codons: c += count(codons[a], seq[a], L[a][1], da)
            if b in codons: c += count(codons[b], seq[b], L[b][1], db)
            n = sum(c.values()); keep = c['identical'] + c['synonymous']
            syn = c['synonymous'] / keep if keep >= 30 else None; non = c['nonsynonymous'] / n if n >= 30 else None
            ss = int(sym(r[col['gene_a']]) is not None and sym(r[col['gene_a']]) == sym(r[col['gene_b']]))
            w.write('\t'.join(r) + f'\t{n}\t{c["identical"]}\t{c["synonymous"]}\t{c["nonsynonymous"]}\t{"NA" if syn is None else f"{syn:.4f}"}\t{"NA" if non is None else f"{non:.4f}"}\t{ss}\n')
            rows.append((r[col['class']], ss, float(r[col['ID']]), float(r[col['Clocus']]), syn, non))
    J = [x for x in rows if x[0] in ('same', 'older') and not x[1]]; S = [x for x in J if x[4] is not None]
    print(f'linked pairs {len(rows)}; judged same / older (same-symbol pairs set aside): {sum(x[0] == "same" for x in J)} / {sum(x[0] == "older" for x in J)}; of them with SYN: {sum(x[0] == "same" for x in S)} / {sum(x[0] == "older" for x in S)}')
    med = lambda v: sorted(v)[len(v) // 2] if v else float('nan')
    for name, i, sign in (('ID identity', 2, 1), ('Clocus coverage with introns', 3, 1), ('SYN synonymous difference', 4, -1), ('NON nonsynonymous difference', 5, -1)):
        for label, R in (('all judged', J), ('pairs with SYN', S)):
            R2 = [x for x in R if x[i] is not None]; p = [sign * x[i] for x in R2 if x[0] == 'same']; n = [sign * x[i] for x in R2 if x[0] == 'older']
            print(f'  {name:30s} {label:15s} AUC same v older {auc(p, n):.3f}   median same {sign * med(p):.3f}  older {sign * med(n):.3f}   (n {len(p)} / {len(n)})')
    lo = [x for x in S if x[3] < 0.30]                           # the pairs the coverage gate of row 2067 drops
    p = [-x[4] for x in lo if x[0] == 'same']; n = [-x[4] for x in lo if x[0] == 'older']
    print(f'  pairs under 0.30 locus coverage (the gate of row 2067 drops them): same {len(p)}, older {len(n)}; SYN AUC {auc(p, n):.3f}, median same {-med(p):.3f} older {-med(n):.3f}')
    for t in (0.05, 0.10, 0.15, 0.20, 0.30):
        print(f'    SYN <= {t:.2f}: keeps {sum(-x <= t for x in p)} of {len(p)} same, {sum(-x <= t for x in n)} of {len(n)} older')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    else: main(*sys.argv[1:])
