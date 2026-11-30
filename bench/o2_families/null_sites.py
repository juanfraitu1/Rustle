#!/usr/bin/env python3
"""The linked substitutions of the clusters linked_divergence.py calls: are they in the individual's DNA? (register 2010, post hoc)

    null_sites.py OUT.tsv PART:CALLS.tsv:CLASSES.tsv:REFERENCE.bam:REFERENCE.fa:MAT.sam:PAT.sam [...]

Per calling cluster (null_calls.py; a null locus is read once across parts) and linked substitution site: the reads of
the cluster that carry the base (REFERENCE.bam primaries, up to 30 reads), and whether that read base is a MATCH in
the read's cheapest alignment to each haplotype (--eqx). A site is in the DNA when most of the reads reaching it on a
haplotype match there. Sites not in the DNA: substitution on the transcript strand (reads are transcript-strand, -uf:
A>G is the mark of RNA editing) and whether the reference has a run of >= 4 equal bases at or next to the site (the
usual place of a recurring sequencing error). Prints the table by class of cluster; for clusters landing at a separate
place, where they and the plain reads land. --selftest runs the pure part."""
import sys, re, csv, collections
csv.field_size_limit(1 << 40)
COMP = str.maketrans('ACGT', 'TGCA')

def klass(r, mito):
    ref = float(r['cost_reference']); hap = min(float(r['cost_mat']), float(r['cost_pat'])); sub = float(r['subkb'])
    if r['group'] in mito: return 'mitochondrial'
    if sub >= 999: return 'one-site span'
    if ref - hap < sub / 2: return 'differences stay'
    if r['lands_with_plain'] == 'NA': return 'fits, no plain reads'
    return 'allele of the locus' if float(r['lands_with_plain']) >= 0.5 else 'separate place'

def states(cig, rev):
    """cigar [(op, n)] with = / X -> {read position in the read's own orientation: True on a match}"""
    L = sum(n for o, n in cig if o in (0, 1, 4, 5, 7, 8)); out = {}; q = 0
    for o, n in cig:
        if o in (7, 8):
            for i in range(n): out[L - 1 - (q + i) if rev else q + i] = o == 7
        if o in (0, 1, 4, 5, 7, 8): q += n
    return out

def run(seq, i):
    """longest run of equal bases in seq that covers position i or touches it"""
    best = 1
    for j in (i - 1, i, i + 1):
        if 0 <= j < len(seq):
            a = b = j
            while a > 0 and seq[a - 1] == seq[j]: a -= 1
            while b + 1 < len(seq) and seq[b + 1] == seq[j]: b += 1
            best = max(best, b - a + 1)
    return best

def hap(path, want):
    import pysam
    best = {}
    for r in pysam.AlignmentFile(path, check_sq=False):
        if r.is_unmapped or r.is_supplementary or r.query_name not in want: continue
        ct = r.cigartuples; c = r.get_tag('NM') + sum(n for o, n in ct if o in (4, 5))
        if r.query_name not in best or c < best[r.query_name][0]: best[r.query_name] = (c, states(ct, r.is_reverse), r.reference_name, r.reference_start, r.reference_end)
    return best

def main():
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert states([(4, 2), (7, 2), (8, 1)], False) == {2: True, 3: True, 4: False} and states([(5, 2), (7, 2), (8, 1)], True) == {2: True, 1: True, 0: False}
        assert run('ACGGGGT', 1) == 4 and run('ACGT', 1) == 1
        print('null_sites selftest ok'); return
    import pysam
    seen = set(); tab = collections.defaultdict(collections.Counter); spec = collections.defaultdict(collections.Counter); w = open(a[0], 'w')
    w.write('part\tkind\tclass\tgroup\tlocus\tsite\tcarriers\tmat\tpat\tin_dna\tchange\trun\n')
    for spec_ in a[1:]:
        part, calls, classes, bam, fa, mat, pat = spec_.split(':'); C = list(csv.DictReader(open(classes), delimiter='\t'))
        mito = {r['group'] for r in C if 'NC_011120.1' in r['locus'] or 'NC_011120.1' in r['group']}; cl = {(r['group'], r['locus'], r['reads']): r for r in C}
        todo = []
        for r in csv.DictReader(open(calls), delimiter='\t'):
            key = (r['kind'], r['locus']) if r['kind'] == 'null' else (r['kind'], part, r['locus'], r['reads'])
            if key in seen or (r['group'], r['locus'], r['reads']) not in cl: continue
            seen.add(key); S = sorted(r['read_names'].split(','))[:30]; P = sorted(x for x in r['plain_names'].split(',') if x)[:30]
            sites = {int(m.group(1)) - 1: m.group(2) for m in (re.match(r'(\d+)S([ACGT])$', x) for x in r['sites'].split(',')) if m}
            todo.append((r, klass(cl[(r['group'], r['locus'], r['reads'])], mito), S, P, sites))
        want = {q for t in todo for q in t[2] + t[3]}; rd = {}
        for x in pysam.AlignmentFile(bam, threads=8):
            if x.query_name in want and not (x.is_unmapped or x.is_secondary or x.is_supplementary):
                L = x.infer_read_length(); rd[x.query_name] = (x.reference_name, x.is_reverse, {rp: (L - 1 - qp if x.is_reverse else qp, x.query_sequence[qp]) for qp, rp in x.get_aligned_pairs(matches_only=True)})
        H = {'mat': hap(mat, want), 'pat': hap(pat, want)}; F = pysam.FastaFile(fa)
        for r, k, S, P, sites in todo:
            for pos, base in sorted(sites.items()):
                car = [q for q in S if q in rd and rd[q][2].get(pos, (0, ''))[1] == base]
                if not car: continue
                chrom, rev = rd[car[0]][0], rd[car[0]][1]; st = {}
                for h in H:
                    v = [H[h][q][1].get(rd[q][2][pos][0]) for q in car if q in H[h]]; v = [x for x in v if x is not None]
                    st[h] = 'NA' if not v else 'match' if 2 * sum(v) > len(v) else 'differs'
                dna = 'yes' if 'match' in st.values() else 'no' if 'differs' in st.values() else 'not aligned'
                ctx = F.fetch(chrom, max(0, pos - 10), pos + 11).upper(); i = min(10, pos); rb = ctx[i]
                ch = f'{rb.translate(COMP)}>{base.translate(COMP)}' if rev else f'{rb}>{base}'
                w.write(f"{part}\t{r['kind']}\t{k}\t{r['group']}\t{r['locus']}\t{pos + 1}\t{len(car)}\t{st['mat']}\t{st['pat']}\t{dna}\t{ch}\t{run(ctx, i)}\n")
                tab[(r['kind'], k)][dna] += 1
                if dna == 'no': spec[(r['kind'], k)][ch] += 1; spec[(r['kind'], k)]['in a run >= 4'] += run(ctx, i) >= 4
            if k == 'separate place':
                h = min(H, key=lambda h: sum(H[h][q][0] for q in S if q in H[h]) if any(q in H[h] for q in S) else 1e18)
                place = lambda Q: '; '.join(f'{c} {min(s for s, _ in v)}-{max(e for _, e in v)} ({len(v)} reads)' for c, v in sorted(collections.defaultdict(list, {c: [(H[h][q][3], H[h][q][4]) for q in Q if q in H[h] and H[h][q][2] == c] for c in {H[h][q][2] for q in Q if q in H[h]}}).items(), key=lambda z: -len(z[1]))[:2])
                ref = collections.Counter(rd[q][0] for q in S if q in rd).most_common(1)
                print(f"separate place, {r['kind']} group {r['group']} locus {r['locus']} ({r['reads']} reads, reference {ref[0][0] if ref else '?'}): on {h} the cluster lands at {place(S)}; the plain reads at {place(P)}")
    w.close()
    print('kind\tclass\tlinked substitutions\tin the DNA\tnot in the DNA\tnot aligned\tof those not in the DNA: changes on the transcript strand')
    for (kind, k), c in sorted(tab.items()):
        s = spec[(kind, k)]; print(f"{kind}\t{k}\t{sum(c.values())}\t{c['yes']}\t{c['no']}\t{c['not aligned']}\t" + ', '.join(f'{x} {n}' for x, n in s.most_common(6)))

if __name__ == '__main__': main()
