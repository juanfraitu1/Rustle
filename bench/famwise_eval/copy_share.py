#!/usr/bin/env python3
"""Copy share between groups of libraries, with replicate variance (register 2314; row 2254 had none).

    copy_share.py table OUT.tsv NAME=eq.loci.tsv ... [--drop-one-exon FAMILIES.gtf]   locus x library table of placed_w (all from eq_classes.py on ONE set of gene models)
    copy_share.py calls SATURN.tsv [--gtf FAMILIES.gtf]  tests and calls of a satuRn result on that table
    copy_share.py --selftest

The table has the columns of `utilities sample-counts` (transcript_id = locus, gene_id = family), so
`bench/dtu/usage_test.py prep` and `bench/dtu/saturn_run.R` read it as they read transcripts of a gene.
Family = loci in one wide group in any library (as copy_usage.py). Call = regular_FDR <= 0.05 and a share
difference >= 0.20; a family is called when one of its loci is."""
import sys, csv, collections, re
from copy_usage import families

FDR, SHIFT = 0.05, 0.20

def table(out, pairs, drop=()):
    names = [p.split('=', 1)[0] for p in pairs]
    tabs = [{r['locus']: r for r in csv.DictReader(open(p.split('=', 1)[1]), delimiter='\t')} for p in pairs]
    with open(out, 'w') as w:
        w.write('transcript_id\tgene_id\t' + '\t'.join(names) + '\n')
        for f in sorted(families(tabs)):
            name = f[0]
            for l in f:
                if l in drop: continue   # row 2319: one-exon loci left out, the family keeps its name
                w.write(f'{l}\t{name}\t' + '\t'.join(t[l]['placed_w'] if l in t else '0' for t in tabs) + '\n')

def one_exon_loci(gtf):
    n = collections.Counter(re.search(r'gene_id "([^"]+)"', l).group(1) for l in open(gtf) if '\texon\t' in l)
    return {g for g, k in n.items() if k == 1}

def calls(path, gtf=None):
    """-> {family: (tested loci, called by regular FDR, called by empirical FDR)}"""
    fam = collections.defaultdict(lambda: [[], False, False])
    for r in csv.DictReader(open(path), delimiter='\t'):
        big = abs(float(r['usage_diff'])) >= SHIFT
        f = fam[r['gene_id']]; f[0].append(r['transcript_id'])
        for i, col in ((1, 'regular_FDR'), (2, 'empirical_FDR')):
            if r.get(col, 'NA') not in ('NA', '') and float(r[col]) <= FDR and big: f[i] = True
    return fam

def report(path, gtf=None):
    fam = calls(path); n = len(fam); c = sum(f[1] for f in fam.values())
    print(f'{path}: families tested {n}, calls {c} = {c / max(1, n):.3f}; by empirical FDR {sum(f[2] for f in fam.values())}')
    if gtf:
        one = one_exon_loci(gtf)
        for tag, sel in (('with a one-exon locus', True), ('spliced loci only', False)):
            s = [f for f in fam.values() if any(l in one for l in f[0]) == sel]
            print(f'    {tag}: tested {len(s)}, calls {sum(f[1] for f in s)}')

def selftest():
    import tempfile, os
    d = tempfile.mkdtemp(); p = os.path.join(d, 's.tsv')
    open(p, 'w').write('transcript_id\tgene_id\tregular_FDR\tempirical_FDR\tusage_diff\n'
                       'a\tF1\t0.01\tNA\t0.30\nb\tF1\t0.01\tNA\t-0.30\nc\tF2\t0.01\t0.01\t0.10\nd\tF2\t0.9\t0.9\t0.5\n')
    f = calls(p)
    assert (f['F1'][1], f['F1'][2], f['F2'][1]) == (True, False, False) and len(f) == 2
    g = os.path.join(d, 'g.gtf'); open(g, 'w').write('c\tr\texon\t1\t2\t.\t+\t.\tgene_id "a";\nc\tr\texon\t1\t2\t.\t+\t.\tgene_id "b";\nc\tr\texon\t5\t6\t.\t+\t.\tgene_id "b";\n')
    assert one_exon_loci(g) == {'a'}
    e = os.path.join(d, 'e.tsv'); open(e, 'w').write('locus\tgroup_w\tplaced_w\na\tG1\t7\nb\tG1\t9\nc\tG1\t4\n')
    o = os.path.join(d, 'o.tsv'); table(o, ['s=' + e], {'a'})
    assert open(o).read().split('\n')[1:3] == ['b\ta\t9', 'c\ta\t4']
    print('copy_share selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a[0] == 'table':
        d = one_exon_loci(a.pop(a.index('--drop-one-exon') + 1)) if '--drop-one-exon' in a else ()
        table(a[1], [x for x in a[2:] if x != '--drop-one-exon'], d)
    elif a[0] == 'calls': report(a[1], a[a.index('--gtf') + 1] if '--gtf' in a else None)
    else: sys.exit(__doc__)
