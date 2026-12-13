#!/usr/bin/env python3
"""PREREG r2068 (docs/PREREG_ape_extra_expression_2026-12-02.md): inputs for extra_expression_fixed.py on an ape individual,
reference = its own pri haplotype, second haplotype = alt.
  panel PRI.paf ALT.paf OUT.tsv      row 2058-like table (family, -, pri, pri, alt, extra, sexchr); extra = alt loci > pri loci,
                                     families with a pri locus on chrX / chrY get extra 0 and sexchr 1 (listed, not read)
  reads BAM PRI_RAW.paf PANEL OUT.jsonl   family reads = any alignment of the BAM overlapping a pri locus of a panel family;
                                     written as row 2056-like dump lines {family, copies: {all: {pile: [...]}}}
  ape_extra_prep.py --selftest
PAF contig names must already be chromosome names (chrN_PRI / chrN_ALT) for panel; reads uses the BAM's own names."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from assembly_copies import hits, nloci
from extra_expression_1to1 import merge

def panel(pri, alt, out):
    P, A = hits(pri), hits(alt)
    with open(out, 'w') as w:
        w.write('family\tannotated\tchm13_loci\tmat_loci\tpat_loci\textra\tsexchr\n')
        for f in sorted(set(P) | set(A)):
            p, a = nloci(P[f]), nloci(A[f]); sx = int(any(c.split('_')[0] in ('chrX', 'chrY') for c, _, _ in P[f]))
            w.write(f'{f}\t-\t{p}\t{p}\t{a}\t{int(a > p and not sx)}\t{sx}\n')

def reads(bam, pri_raw, pnl, out):
    import pysam
    fams = {f[0] for f in (l.rstrip('\n').split('\t') for l in list(open(pnl))[1:]) if f[5] == '1'}
    H = hits(pri_raw); B = pysam.AlignmentFile(bam)
    with open(out, 'w') as w:
        for f in sorted(fams):
            names = {r.query_name for c, s, e in merge(H[f]) for r in B.fetch(c, s, e) if not r.is_unmapped}
            w.write(json.dumps({'family': f, 'copies': {'all': {'pile': sorted(names)}}}) + '\n')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        import tempfile
        d = tempfile.mkdtemp(); row = lambda q, c, s: f'{q}\t100\t0\t100\t+\t{c}\t1000000\t{s}\t{s + 100}\t99\t100\t60\n'
        open(f'{d}/p', 'w').write(row('F1|a', 'chr1_PRI', 0) + row('F2|b', 'chrX_PRI', 0))
        open(f'{d}/a', 'w').write(row('F1|a', 'chr1_ALT', 0) + row('F1|a', 'chr1_ALT', 500) + row('F2|b', 'chrX_ALT', 0) + row('F2|b', 'chrX_ALT', 900))
        panel(f'{d}/p', f'{d}/a', f'{d}/o'); t = [l.split('\t') for l in open(f'{d}/o')][1:]
        assert [(x[0], x[5], x[6].strip()) for x in t] == [('F1', '1', '0'), ('F2', '0', '1')], t
        print('selftest ok')
    elif a[0] == 'panel': panel(*a[1:4])
    elif a[0] == 'reads': reads(*a[1:5])
