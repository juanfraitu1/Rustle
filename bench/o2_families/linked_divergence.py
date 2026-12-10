#!/usr/bin/env python3
"""Does a cluster's LINKED divergence mark a copy the reference lacks better than the count of sequences? (register 2010)

    linked_divergence.py HIDDEN.tsv MOVED_ORIG.bam DET_MASKED.tsv DUMP_MASKED.tsv [--rule K,M,S] [--tag NAME]

Inputs = a removal part of register 2004 (missing_real.py score). The detector's dump lists, per locus and isoform, the
sequences IsoCon's test keeps, each with the non-reference alleles its reads carry TOGETHER (linked sites: the correlation
Strainy clusters on) and its reads. Per sequence: linked sites (all, and substitutions only), per kb of the span of the
sites it covers, and its share of the isoform's reads. A sequence is OWN when >= 80% of its reads belong to one removed
copy (origin as in missing_real.py), OTHER when none does. Groups: POSITIVE with >= 10 removed-copy primaries, NULL with
none and >= 20 primaries. Prints the AUC own v other, and per rule (>= K linked substitutions per kb, >= M reads, >= S of
the isoform's reads) the share of positive and of null groups holding such a sequence, null groups also by depth; with
--rule only that rule and a COUNTS line; --merged judges merged clusters (below) in place of single sequences. Also what a tolerant clustering could reach: sequences of one locus sharing >=
half of the smaller one's linked sites are merged (merge), and the merged cluster's share of a removed copy's reads.
--selftest runs the pure part."""
import sys, os, csv, argparse, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
csv.field_size_limit(1 << 40)
GRID = [(k, m, s) for m in (5, 10) for s in (0.0, 0.05) for k in (1, 2, 3, 5, 8, 12)]

def features(alleles, covered):
    """dump fields -> (linked sites, linked substitutions, span in bases of the covered sites)"""
    pos = lambda t: int(t[:next(i for i, c in enumerate(t) if not c.isdigit())])
    kind = lambda t: t[next(i for i, c in enumerate(t) if not c.isdigit())]
    al = [] if alleles == 'reference' else alleles.split(','); cv = [] if covered == '.' else [pos(t) for t in covered.split(',')]
    return len(al), sum(kind(t) == 'S' for t in al), (max(cv) - min(cv) + 1 if cv else 1)

def merge(seqs):
    """seqs [(set of linked sites, set of reads)] of one locus -> [(sites, reads)] after joining sequences that share >= half of
    the smaller one's linked sites (sequences with no linked site stay apart)"""
    p = list(range(len(seqs)))
    def find(x):
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for i in range(len(seqs)):
        for j in range(i):
            a, b = seqs[i][0], seqs[j][0]
            if a and b and 2 * len(a & b) >= min(len(a), len(b)): p[find(i)] = find(j)
    out = collections.defaultdict(lambda: (set(), set()))
    for i, (s, r) in enumerate(seqs): out[find(i)][0].update(s); out[find(i)][1].update(r)
    return list(out.values())

def hit(rows, k, m, s): return any(r['reads'] >= m and r['subkb'] >= k and r['share'] >= s for r in rows)

def third(rows, m):
    """register 2181: some locus holds >= 3 haplotypes = merged clusters of linked sites with >= m reads, plus one for the
    reads without a linked site when they are >= m"""
    n = collections.Counter(); plain = collections.Counter()
    for r in rows:
        if r['sites']: n[r['locus']] += r['reads'] >= m
        else: plain[r['locus']] += r['reads']
    return any(n[l] + (plain[l] >= m) >= 3 for l in set(n) | set(plain))

def main():
    if sys.argv[1:] == ['--selftest']:
        assert features('1501ST,1583SG,1600D1', '1001ST,1501ST,2000SA') == (3, 2, 1000) and features('reference', '.') == (0, 0, 1)
        m = merge([({1, 2, 3, 4}, {'a'}), ({1, 2}, {'b'}), ({9}, {'c'}), (set(), {'d'}), (set(), {'e'})]); assert sorted(len(r) for _, r in m) == [1, 1, 1, 2], m
        R = lambda l, n, st: dict(locus=l, reads=n, sites=st); assert third([R('a', 20, {1}), R('a', 25, {2}), R('a', 12, set()), R('a', 9, set())], 20) and not third([R('a', 20, {1}), R('a', 25, {2}), R('a', 19, set()), R('b', 30, {3})], 20)
        assert hit([dict(reads=6, subkb=3.0, share=0.1)], 3, 5, 0.05) and not hit([dict(reads=4, subkb=9.0, share=0.5)], 3, 5, 0.0)
        print('linked_divergence selftest ok'); return
    ap = argparse.ArgumentParser(); [ap.add_argument(x) for x in ('hidden', 'orig', 'det', 'dump')]; ap.add_argument('--rule'); ap.add_argument('--third', type=int, help='register 2181: with --merged --rule, also the third-haplotype rule at this depth'); ap.add_argument('--calls', help='with --merged --rule: write the calling clusters (group, kind, locus, reads, linked sites, read names, names of the reads of the locus in sequences with no linked site)'); ap.add_argument('--merged', action='store_true', help='judge merged clusters, not single sequences'); ap.add_argument('--tag', default='')
    a = ap.parse_args(); import pysam; from missing_real import owner; from tag_census import auc
    spans = collections.defaultdict(list)
    for r in csv.DictReader(open(a.hidden), delimiter='\t'): spans[r['chrom']].append((int(r['start']) - 1, int(r['end']), r['copy']))
    origin = {}
    for r in pysam.AlignmentFile(a.orig):
        if r.is_unmapped or r.is_supplementary or r.is_secondary: continue
        c = owner(r.get_blocks(), spans.get(r.reference_name, ()))
        if c: origin[r.query_name] = c
    G = {}; of = {}
    for r in csv.DictReader(open(a.det), delimiter='\t'):
        ns = r['primary_names'].split(',') if r['primary_names'] else []; n = sum(q in origin for q in ns)
        G[r['group']] = dict(kind='pos' if n >= 10 else 'null' if n == 0 and len(ns) >= 20 else '', prim=len(ns), flag=int(r['flag']), rows=[])
        for l in r['loci'].split(','): of[l] = r['group']
    per = collections.defaultdict(list)
    for r in csv.DictReader(open(a.dump), delimiter='\t'):
        S = r['read_names'].split(','); c = collections.Counter(origin[q] for q in S if q in origin); n, sub, span = features(r['alleles'], r['sites_covered']); span = int(r['span']) if r.get('span') else span          # row 2251: a dump in graph coordinates carries its own span
        top, k = c.most_common(1)[0] if c else (None, 0)
        row = dict(reads=len(S), sites=n, subkb=1000 * sub / span, allkb=1000 * n / span, share=len(S) / max(1, int(r['isoform_reads'])), own=top if k >= 0.8 * len(S) else None, part=bool(c))
        if r['locus'] in of: G[of[r['locus']]]['rows'].append(row)
        per[r['locus']].append((set(r['alleles'].split(',')) - {'reference'}, set(S), row))
    for l, v in per.items():            # merged clusters as rows: reads of the union, divergence of the largest member
        if l not in of: continue
        for st, S in merge([x[:2] for x in v]):
            big = max((x for x in v if x[1] <= S and (x[0] <= st)), key=lambda x: len(x[1]))[2]
            G[of[l]].setdefault('mrows', []).append(dict(reads=len(S), subkb=big['subkb'], share=1.0, locus=l, names=S, sites=st, plain={q for x in v if not x[0] for q in x[1]}))
    if a.merged:
        for g in G.values(): g['rows'] = g.get('mrows', [])
    pos = [g for g in G.values() if g['kind'] == 'pos']; nul = [g for g in G.values() if g['kind'] == 'null']
    if a.third:
        assert a.merged and a.rule, '--third needs --merged --rule'
        k, m, s_ = a.rule.split(','); L = lambda g: hit(g['rows'], float(k), int(m), float(s_)); T = lambda g: third(g['rows'], a.third)
        print(f"THIRD {a.tag} M={a.third} pos={len(pos)} pos_L={sum(map(L, pos))} pos_T={sum(map(T, pos))} pos_LT={sum(L(g) and T(g) for g in pos)} "
              f"null={len(nul)} null_L={sum(map(L, nul))} null_T={sum(map(T, nul))} null_LT={sum(L(g) and T(g) for g in nul)}"); return
    if a.rule:
        k, m, s = a.rule.split(','); k, m, s = float(k), int(m), float(s); B = lambda g: 0 if g['prim'] < 100 else 1 if g['prim'] < 500 else 2
        ph = sum(hit(g['rows'], k, m, s) for g in pos); nh = [sum(hit(g['rows'], k, m, s) for g in nul if B(g) == b) for b in range(3)]; nn = [sum(B(g) == b for g in nul) for b in range(3)]
        print(f"rule >= {k} linked substitutions per kb, >= {m} reads, >= {s} of the isoform: positive groups {ph} of {len(pos)}; null groups {sum(nh)} of {len(nul)}; null by primaries 20-99 {nh[0]}/{nn[0]}, 100-499 {nh[1]}/{nn[1]}, 500+ {nh[2]}/{nn[2]}; the count's flag: positive {sum(g['flag'] for g in pos)}, null {sum(g['flag'] for g in nul)}")
        if a.calls:
            with open(a.calls, 'w') as w:
                w.write('group\tkind\tprimaries\tlocus\treads\tsubkb\tsites\tread_names\tplain_names\n')
                for n, g in G.items():
                    for r in g['rows'] if g['kind'] else ():
                        if hit([r], k, m, s): w.write(f"{n}\t{g['kind']}\t{g['prim']}\t{r['locus']}\t{r['reads']}\t{r['subkb']:.2f}\t{','.join(sorted(r['sites']))}\t{','.join(sorted(r['names']))}\t{','.join(sorted(r['plain']))}\n")
        print(f"COUNTS {a.tag} pos={len(pos)} pos_hit={ph} null={len(nul)} null_hit={sum(nh)} " + ' '.join(f'null{b}={nn[b]} null{b}_hit={nh[b]}' for b in range(3))); return
    if a.merged: print('MERGED clusters'); [print(f"{k}\t{m}\t{sum(hit(g['rows'], k, m, 0) for g in pos)}\t{sum(hit(g['rows'], k, m, 0) for g in nul)}") for m in (5, 10, 20, 30) for k in (1, 2, 3, 5, 8)]; return
    rows = [r for g in G.values() for r in g['rows'] if r['reads'] >= 5]; own = [r for r in rows if r['own']]; oth = [r for r in rows if not r['part']]
    print(f"sequences with >= 5 reads: own {len(own)}, other {len(oth)}, mixed {len(rows) - len(own) - len(oth)}")
    for f, t in (('subkb', 'linked substitutions per kb'), ('allkb', 'linked sites per kb'), ('sites', 'linked sites'), ('share', "share of the isoform's reads"), ('reads', 'reads')):
        q = lambda v: ' / '.join(f'{sorted(v)[int(p * (len(v) - 1))]:.3g}' for p in (0.1, 0.5, 0.9)) if v else 'NA'
        print(f"  {t}: AUC own v other {auc([r[f] for r in own], [r[f] for r in oth]):.3f}; 10% / median / 90%: own {q([r[f] for r in own])}; other {q([r[f] for r in oth])}")
    print(f"positive groups holding an own sequence of >= 5 reads: {sum(any(r['own'] and r['reads'] >= 5 for r in g['rows']) for g in pos)} of {len(pos)}")
    print(f"groups: positive {len(pos)} (the count flags {sum(g['flag'] for g in pos)}), null {len(nul)} (the count flags {sum(g['flag'] for g in nul)})")
    print('K per kb\tmin reads\tmin share\tpositive groups with one\tnull groups with one')
    for k, m, s in GRID: print(f"{k}\t{m}\t{s}\t{sum(hit(g['rows'], k, m, s) for g in pos)}\t{sum(hit(g['rows'], k, m, s) for g in nul)}")
    # what a tolerant (correlational) clustering could add: the removed copy's reads in its best exact sequence v its best merged cluster
    tot = collections.Counter(origin[q] for l in per for _, S, _ in per[l] for q in S if q in origin); best = collections.Counter(); bm = collections.Counter(); pur = {}
    for l, v in per.items():
        for src, tgt in (([x[:2] for x in v], best), (merge([x[:2] for x in v]), bm)):
            for _, S in src:
                c = collections.Counter(origin[q] for q in S if q in origin)
                for h, k in c.items():
                    if len(S) >= 5 and k >= 0.8 * len(S) and k > tgt[h]:
                        tgt[h] = k
                        if tgt is bm: pur[h] = k / len(S)
    cs = sorted(h for h in tot if tot[h] >= 20); med = lambda v: sorted(v)[len(v) // 2] if v else float('nan')
    print(f"removed copies with >= 20 reads in dumped sequences: {len(cs)}; with a pure sequence {sum(best[h] > 0 for h in cs)}, median share of those reads {med([best[h] / tot[h] for h in cs]):.3f}; "
          f"with a pure merged cluster {sum(bm[h] > 0 for h in cs)}, median share {med([bm[h] / tot[h] for h in cs]):.3f}")

if __name__ == '__main__': main()
