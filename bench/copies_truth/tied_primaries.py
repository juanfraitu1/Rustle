#!/usr/bin/env python3
"""Genes whose primaries are all tied with another locus, and the split of primaries between exactly tied gene pairs (register 2558).

    tied_primaries.py run BAM SCORE_TABLE OUT_PREFIX --annot gorilla|human [--threads N]   > report   (writes OUT.genes.tsv, OUT.pairs.tsv)
    tied_primaries.py --selftest

A record lies on a gene with >= 50 aligned bases on its exons, else on the locus chrom:10-kb bin. A primary is tied when the read has
a secondary at another locus within WINDOW ms of the read's best, or is itself more than WINDOW below it. Must run from the repo
(imports ../denovo_eval/famtruth.py)."""
import sys, os, collections, multiprocessing
WINDOW = 3; G = {}

def classify(recs):
    """recs of one read: [(locus, is_primary, gap)] -> (primary locus, tied?, partner loci, exact-tie pair or None)"""
    p = [r for r in recs if r[1]]
    if len(p) != 1: return None
    p = p[0]; other = {r[0] for r in recs if not r[1] and r[2] <= WINDOW and r[0] != p[0]}
    zero = [r for r in recs if r[2] <= 0]
    pair = tuple(sorted(r[0] for r in zero)) if len(zero) == 2 and p[2] <= 0 and zero[0][0] != zero[1][0] else None
    return p[0], bool(other) or p[2] > WINDOW, other, pair

def work(c):
    import pysam, numpy as np
    B = pysam.AlignmentFile(G['bam']); L = B.get_reference_length(c); ga = np.zeros(L, np.int32); genes = G['genes'].get(c, [])
    for k, (gid, ex) in enumerate(genes):
        for a, b in ex: ga[a:b] = k + 1
    prim = collections.Counter(); out = []; best = G['best']
    for r in B.fetch(c):
        if r.flag & 0x804: continue
        sec = bool(r.flag & 0x100); bm = best.get(r.query_name)
        if sec and (bm is None or bm - r.get_tag('ms') > WINDOW): continue
        u, n = np.unique(np.concatenate([ga[a:b] for a, b in r.get_blocks()] or [ga[:0]]), return_counts=True)
        k = max(((m, g) for g, m in zip(u, n) if g and m >= 50), default=(0, 0))[1]
        loc = genes[k - 1][0] if k else f'{c}:{r.reference_start // 10000}'
        if not sec and k: prim[loc] += 1
        if bm is not None: out.append((r.query_name, loc, not sec, bm - r.get_tag('ms')))
    return prim, out

def run(argv):
    import pysam, math
    bam, tab, out = argv[:3]; a = argv[3:]; opt = {}
    while a: k = a.pop(0); opt[k[2:]] = a.pop(0)
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'denovo_eval')); import famtruth as F
    A = F.load_ggo(F.load_cat()) if opt['annot'] == 'gorilla' else F.load_cat()
    genes = collections.defaultdict(list); name = {}
    for gid, d in A.items(): genes[d['chrom']].append((gid, sorted(d['exons']))); name[gid] = d.get('name', gid)
    best = {}
    for l in open(tab):
        f = l.split('\t', 8)
        if l[0] != '#' and f[3] != '1': best[f[0]] = int(f[6])
    B = pysam.AlignmentFile(bam); G.update(bam=bam, best=best, genes=genes)
    prim = collections.Counter(); reads = collections.defaultdict(list)
    with multiprocessing.get_context('fork').Pool(int(opt.get('threads', 24))) as pool:
        for p, o in pool.imap_unordered(work, sorted(B.references, key=lambda c: -B.get_reference_length(c))):
            prim.update(p)
            for q, loc, isp, gap in o: reads[q].append((loc, isp, gap))
    tied = collections.Counter(); partners = collections.defaultdict(collections.Counter); pairs = collections.defaultdict(collections.Counter)
    for recs in reads.values():
        r = classify(recs)
        if r is None: continue
        loc, t, other, pair = r
        if t and loc in prim: tied[loc] += 1; partners[loc].update(other)
        if pair and pair[0] in name and pair[1] in name: pairs[pair][loc] += 1
    ex = [g for g in prim if prim[g] >= 3]; kl = lambda g: 'tied_only' if prim[g] == tied[g] else 'in_between' if prim[g] - tied[g] < 3 else 'supported'
    n = collections.Counter(kl(g) for g in ex); to = [g for g in ex if kl(g) == 'tied_only']
    grp = sum(any(prim.get(p, 0) >= 3 for p in partners[g]) for g in to); grp_s = sum(any(p in prim and prim[p] - tied[p] >= 3 for p in partners[g]) for g in to)
    with open(out + '.genes.tsv', 'w') as w:
        w.write('gene\tname\tprimaries\tdecided\tclass\tpartners\n')
        for g in sorted(ex, key=lambda g: (kl(g), -prim[g])):
            w.write(f'{g}\t{name[g]}\t{prim[g]}\t{prim[g] - tied[g]}\t{kl(g)}\t' + ','.join(f'{name.get(p, p)}:{v}' for p, v in partners[g].most_common(5)) + '\n')
    big = {k: v for k, v in pairs.items() if sum(v.values()) >= 10}; both = 0; lo = tot = 0; one = 0; exp = 0.0
    with open(out + '.pairs.tsv', 'w') as w:
        w.write('gene_a\tgene_b\tname_a\tname_b\ttied_reads\tprimaries_a\tprimaries_b\n')
        for (x, y), v in sorted(big.items(), key=lambda kv: -sum(kv[1].values())):
            m = sum(v.values()); w.write(f'{x}\t{y}\t{name[x]}\t{name[y]}\t{m}\t{v[x]}\t{v[y]}\n')
            both += min(v[x], v[y]) > 0; one += min(v[x], v[y]) == 0; lo += min(v[x], v[y]); tot += m; exp += 2 * 0.5 ** m
    sh = lambda x, y: f'{x} of {y} = {x / y:.3f}' if y else f'{x} of 0'
    print(f'## {bam}'); print('genes with >= 3 primaries\t' + str(len(ex)))
    for k in ('supported', 'in_between', 'tied_only'): print(f'{k}\t' + sh(n[k], len(ex)))
    print('tied-only genes with a tie partner gene holding >= 3 primaries\t' + sh(grp, len(to)))
    print('tied-only genes with a tie partner gene holding >= 3 decided primaries\t' + sh(grp_s, len(to)))
    print('tied-only genes, most primaries\t' + '; '.join(f'{name[g]} {prim[g]}' for g in sorted(to, key=lambda g: -prim[g])[:15]))
    print('coin-test pairs (>= 10 exactly tied reads)\t' + str(len(big))); print('primaries on both sides\t' + sh(both, len(big)))
    print('pooled share of the side with fewer primaries\t' + sh(lo, tot)); print(f'pairs with every primary on one side\t{one} (fair coin expects {exp:.2f})')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert classify([('A', True, 0), ('B', False, 0)]) == ('A', True, {'B'}, ('A', 'B'))
        assert classify([('A', True, 0), ('A', False, 0)]) == ('A', False, set(), None)          # same locus: not tied
        assert classify([('A', True, 0), ('B', False, 3), ('C', False, 9)]) == ('A', True, {'B'}, None)
        assert classify([('A', True, 5), ('B', False, 0)])[1] and classify([('A', True, 0)]) == ('A', False, set(), None) and classify([('B', False, 0)]) is None
        print('tied_primaries selftest ok')
    else: run(sys.argv[2:])
