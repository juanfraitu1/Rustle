#!/usr/bin/env python3
"""Row 1999: what are the places a near-tied read ties between? (reviewer's reading: tied alignments = copies of one gene family)

    tied_places.py SAMPLE TIES.tsv.gz ASSEMBLY.gtf ANNOT(.tsv CAT table | .gff RefSeq) COPIES.tsv [COPIES.tsv ...]

TIES = PREFIX.copies.ties.tsv.gz (tools/tie_table.py: read, locus, ms gap; only reads with a rival within 10 ms).
COPIES = tables with columns family_id, gene_id (PREFIX.copies.copies.tsv, PREFIX.fam.copies.tsv): the run's own families.
Per read, by its set of tied places:
  one locus   every tied alignment falls on the same assembled locus (not two copies)
  outside     a tied alignment falls on no assembled locus
  loci        two or more assembled loci; then: all in ONE family of the run / not, and the annotation of each locus
              (annotated gene with the largest overlap / union of spans, any strand).
Printed for the band within 10 ms and for exact ties (gap 0 rows only; reads left with one row are not counted there)."""
import sys, gzip, re, bisect, collections

GROUP = {'protein_coding': 'coding', 'lncRNA': 'lncRNA', 'pseudogene': 'pseudogene', 'transcribed_pseudogene': 'pseudogene'}
def group(bt):
    if bt in GROUP: return GROUP[bt]
    if 'unprocessed' in bt or 'unitary' in bt or 'polymorphic' in bt: return 'unprocessed pseudogene'
    if 'processed_pseudogene' in bt: return 'processed pseudogene'
    if 'pseudogene' in bt: return 'pseudogene'
    return 'other RNA gene'

def klass(loci, fam):
    """-> 'one locus' | 'outside' | 'one family' | 'loci, not one family'"""
    real = loci - {'outside'}
    if 'outside' in loci: return 'outside'
    if len(real) == 1: return 'one locus'
    f = {fam.get(x) for x in real}
    return 'one family' if len(f) == 1 and None not in f else 'loci, not one family'

assert klass({'A'}, {}) == 'one locus' and klass({'A', 'outside'}, {}) == 'outside'
assert klass({'A', 'B'}, {'A': 1, 'B': 1}) == 'one family' and klass({'A', 'B'}, {'A': 1}) == 'loci, not one family' and klass({'A', 'B'}, {'A': 1, 'B': 2}) == 'loci, not one family'

def main():
    sample, ties, gtf, annot, *copies = sys.argv[1:]
    fam = {}
    for p in copies:
        with open(p) as f:
            h = f.readline().rstrip('\n').split('\t'); a, b = h.index('family_id'), h.index('gene_id')
            for l in f:
                x = l.rstrip('\n').split('\t'); fam.setdefault(x[b], x[a])
    span = {}
    for l in open(gtf):
        x = l.split('\t')
        if len(x) > 8 and x[2] == 'transcript':
            g = re.search(r'gene_id "([^"]+)"', x[8]).group(1); s = span.get(g)
            span[g] = (x[0], min(int(x[3]) - 1, s[1]) if s else int(x[3]) - 1, max(int(x[4]), s[2]) if s else int(x[4]))
    genes = collections.defaultdict(list)
    for l in open(annot):
        x = l.rstrip('\n').split('\t')
        if annot.endswith('.tsv'):
            if x[0] != 'gene_id': genes[x[4]].append((int(x[5]), int(x[6]), group(x[2])))
        elif len(x) > 8 and x[2] in ('gene', 'pseudogene'):
            m = re.search(r'gene_biotype=([^;]+)', x[8]); genes[x[0]].append((int(x[3]) - 1, int(x[4]), group(m.group(1) if m else 'other')))
    idx = {}
    for c, v in genes.items():
        v.sort(); idx[c] = ([g[0] for g in v], v, max(g[1] - g[0] for g in v))
    def annot_of(locus):
        c, a, b = span[locus]
        if c not in idx: return 'no annotated gene'
        st, v, mx = idx[c]; best = (0, 'no annotated gene')
        for k in range(bisect.bisect_left(st, a - mx), bisect.bisect_left(st, b)):
            ga, gb, g = v[k]; ov = min(b, gb) - max(a, ga)
            if ov > 0: best = max(best, (ov / (max(b, gb) - min(a, ga)), g))
        return best[1]
    rows = collections.defaultdict(dict)                     # read -> locus -> smallest gap (rows of a read are not adjacent)
    for l in gzip.open(ties, 'rt'):
        if l[0] == '#' or l.startswith('read\t'): continue
        r, loc, gap = l.split('\t')[:3]; rows[r][loc] = min(int(gap), rows[r].get(loc, 99))
    missing = {x for d in rows.values() for x in d if x != 'outside' and x not in span}
    assert not missing, f'{len(missing)} tied loci are not in {gtf}'
    acache = {}
    for band, keep in (('within 10 ms', 10), ('exact ties (gap 0)', 0)):
        C, A, n = collections.Counter(), collections.Counter(), 0
        for r, d in rows.items():
            loci = {x for x, g in d.items() if g <= keep}
            if keep == 0 and len(loci) < 2: continue           # one row left: not a tie between places at gap 0
            n += 1; k = klass(loci, fam); C[k] += 1
            if k in ('one family', 'loci, not one family'):
                gs = sorted({acache.setdefault(x, annot_of(x)) for x in loci})
                A[' + '.join(gs)] += 1
                A['~ALL' if gs == ['coding'] else '~PSEUDO' if any('pseudogene' in g for g in gs) else '~UNANNOT' if 'no annotated gene' in gs else '~REST'] += 1
        multi = C['one family'] + C['loci, not one family']
        print(f'\n## {sample}, {band}: {n} reads')
        for k in ('one locus', 'outside', 'one family', 'loci, not one family'):
            print(f'{k}\t{C[k]}\t{100 * C[k] / max(n, 1):.1f}%')
        print(f'of the {multi} reads tied between two or more loci: one family {100 * C["one family"] / max(multi, 1):.1f}%; '
              f'all loci on coding genes {100 * A["~ALL"] / max(multi, 1):.1f}%, a pseudogene among them {100 * A["~PSEUDO"] / max(multi, 1):.1f}%, '
              f'an unannotated locus (no pseudogene) {100 * A["~UNANNOT"] / max(multi, 1):.1f}%, other {100 * A["~REST"] / max(multi, 1):.1f}%')
        for k, v in sorted(((k, v) for k, v in A.items() if k[0] != '~'), key=lambda t: -t[1])[:10]:
            print(f'   {v}\t{100 * v / max(multi, 1):.1f}%\t{k}')

if __name__ == '__main__':
    main()
