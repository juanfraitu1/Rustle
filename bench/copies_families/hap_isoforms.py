#!/usr/bin/env python3
"""Row 2212 (step 0): haplotype clusters of single-copy loci from linked sites, and isoform use per haplotype.
    hap_isoforms.py names DUMP.tsv DET.tsv > read names of loci alone in their tie group
    hap_isoforms.py judge DUMP.tsv DET.tsv MAT.tsv PAT.tsv      MAT / PAT = read <TAB> differences on that haplotype
    hap_isoforms.py --selftest"""
import sys, os, csv, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
csv.field_size_limit(1 << 40)
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))   # shared with the pipeline's own scripts
from linked_divergence import merge


def clusters(rows, m=5):
    """rows [(isoform, alleles field, read names)] of one locus -> [(set of reads, {isoform: reads})] with >= m reads"""
    ref = [r for r in rows if r[1] == 'reference']; oth = [r for r in rows if r[1] != 'reference']
    cl = [reads for _, reads in merge([(set(a.split(',')), set(n)) for _, a, n in oth])]
    if ref: cl.append(set().union(*(set(n) for _, _, n in ref)))
    iso = {q: i for i, _, n in rows for q in n}
    return [(c, collections.Counter(iso[q] for q in c)) for c in cl if len(c) >= m]


def load(dump, det):
    single = {r['loci'] for r in csv.DictReader(open(det), delimiter='\t') if r['n_loci'] == '1'}
    per = collections.defaultdict(list)
    for r in csv.DictReader(open(dump), delimiter='\t'):
        if r['locus'] in single: per[r['locus']].append((r['isoform'], r['alleles'], r['read_names'].split(',')))
    return per


def table_p(tab):
    """chi-square p of a {group: Counter(isoform)} table over isoforms with >= 5 reads; None when not testable"""
    from scipy.stats import chi2_contingency
    isos = [i for i in set().union(*tab) if sum(t[i] for t in tab) >= 5]
    m = [[t[i] for i in isos] for t in tab]
    if len(isos) < 2 or any(sum(r) < 5 for r in m): return None
    return chi2_contingency(m)[1]


def main():
    if sys.argv[1:] == ['--selftest']:
        a, b = [f'a{i}' for i in range(6)], [f'b{i}' for i in range(6)]
        cl = clusters([('1', '5SA,9SC', a[:3]), ('2', '5SA', a[3:]), ('1', 'reference', b[:3]), ('2', 'reference', b[3:]), ('1', '77SG', ['x', 'y', 'z'])])
        assert sorted(len(c) for c, _ in cl) == [6, 6] and cl[0][1] == {'1': 3, '2': 3}
        assert table_p([collections.Counter({'1': 30, '2': 2}), collections.Counter({'1': 3, '2': 30})]) < 1e-6
        print('hap_isoforms selftest ok'); return
    per = load(sys.argv[2], sys.argv[3])
    if sys.argv[1] == 'names':
        print('\n'.join(sorted({q for v in per.values() for _, _, n in v for q in n}))); return
    d = [dict(l.rstrip('\n').split('\t') for l in open(p)) for p in sys.argv[4:6]]
    lab = lambda q: None if q not in d[0] or q not in d[1] or d[0][q] == d[1][q] else ('M' if int(d[0][q]) < int(d[1][q]) else 'P')
    n = collections.Counter(); maj = tot = 0; tests = []
    for g, rows in per.items():
        reads = {q for _, _, nm in rows for q in nm}
        if len(reads) < 20: continue
        n['loci >= 20 reads'] += 1; cl = clusters(rows); L = collections.Counter(lab(q) for q in reads); both = L['M'] >= 5 and L['P'] >= 5; n['truth shows both haplotypes'] += both
        n[f'clusters {min(len(cl), 3)}'] += 1
        if len(cl) != 2: continue
        n['two clusters'] += 1; n['truth both and two clusters'] += both
        cnt = [collections.Counter(lab(q) for q in c) for c, _ in cl]; mj = [max('MP', key=lambda h: c[h]) for c in cnt]
        if any(c['M'] + c['P'] == 0 for c in cnt): n['two clusters, a cluster with no decided read'] += 1; continue
        n['two clusters, judged'] += 1; maj += sum(c[h] for c, h in zip(cnt, mj)); tot += sum(c['M'] + c['P'] for c in cnt); n['opposite majorities'] += mj[0] != mj[1]
        p = table_p([i for _, i in cl])
        if p is None: continue
        iso = {q: i for i, _, nm in rows for q in nm}
        pt = table_p([collections.Counter(iso[q] for q in reads if lab(q) == h) for h in 'MP']) if both else None
        tests.append((p, pt, g, [dict(i) for _, i in cl]))
    for k in sorted(n): print(k, n[k])
    r = lambda a, b: f'{n[a]} of {n[b]} = {n[a] / max(1, n[b]):.3f}'
    print('S1 two clusters:', r('two clusters', 'loci >= 20 reads')); print(f'S2 pooled purity: {maj} of {tot} = {maj / max(1, tot):.3f}; opposite majorities:', r('opposite majorities', 'two clusters, judged'))
    print('recall of the clustering:', r('truth both and two clusters', 'truth shows both haplotypes'))
    bar = 0.05 / max(1, len(tests)); sig = [t for t in tests if t[0] < bar]
    print(f'S3 tested {len(tests)} significant {len(sig)} = {len(sig) / max(1, len(tests)):.3f}; of them significant by the truth {sum(t[1] is not None and t[1] < bar for t in sig)}')
    for p, pt, g, t in sorted(sig)[:15]: print('  ', g, f'p {p:.2g} truth p {pt if pt is None else format(pt, ".2g")}', t)


if __name__ == '__main__': main()
