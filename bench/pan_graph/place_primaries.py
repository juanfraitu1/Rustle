#!/usr/bin/env python3
"""Row 2103 follow-up: the reads on a candidate place: where are their primary alignments, and how much better there?

    place_primaries.py BAM CONTIG:START-END AGE TAG OUT_PREFIX      (samtools on PATH; python with pysam)

Every alignment in the window; then every record of those reads in the whole BAM (one pass by read name). Per read the
record here against its primary: difference of edit distance (NM) and of alignment score (AS), both taken over the
record as minimap2 reports them (the two records may cover different parts of the read: `q_here` / `q_primary`).
Primaries are grouped in 100 kb bins and named by the RefSeq gene whose span holds them (AGE = copy_age.py output).
Writes OUT_PREFIX.reads.tsv and prints the counts."""
import sys, os, pickle, subprocess, collections, statistics
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graph_places import Index, gene_index

def main(bam, region, age, tag, out):
    import pysam
    ctg, r = region.rsplit(':', 1); a, b = (int(x) for x in r.split('-'))
    names = {x.query_name for x in pysam.AlignmentFile(bam).fetch(ctg, a, b)}
    open(out + '.names', 'w').write('\n'.join(sorted(names)) + '\n')
    subprocess.run(['samtools', 'view', '-@', '8', '-b', '-N', out + '.names', '-o', out + '.reads.bam', bam], check=True)
    A = pickle.load(open(os.path.join(age, 'genes.pkl'), 'rb'))[tag]; _, _, span = gene_index(A)
    spans = Index([(c, s, e, g) for g, (c, s, e) in span.items()])
    def gene(c, s, e):
        o = spans.cover(c, [(s, e)]); g = max(o, key=o.get) if o else None
        return (A[g]['symbol'] if not A[g]['symbol'].startswith('LOC') else f"{A[g]['symbol']} {A[g]['desc']}") if g else '.'
    R = collections.defaultdict(list)
    for x in pysam.AlignmentFile(out + '.reads.bam'):
        if not x.is_unmapped: R[x.query_name].append(x)
    here = lambda x: x.reference_name == ctg and x.reference_start < b and x.reference_end > a
    C, loci, dn, da = collections.Counter(), collections.Counter(), [], []
    with open(out + '.reads.tsv', 'w') as w:
        w.write('read\there\tprimary_contig\tprimary_start\tprimary_end\tprimary_gene\tNM_here\tNM_primary\tAS_here\tAS_primary\tq_here\tq_primary\tMAPQ_primary\n')
        for n, v in R.items():
            h = max((x for x in v if here(x)), key=lambda x: x.get_tag('AS')); p = next((x for x in v if not x.is_secondary and not x.is_supplementary), None)
            if p is None: C['no primary record'] += 1; continue
            kind = 'primary here' if here(p) else 'secondary here'; C[kind] += 1
            if kind == 'secondary here':
                loci[p.reference_name, p.reference_start // 100000 * 100000, gene(p.reference_name, p.reference_start, p.reference_end)] += 1
                dn.append(h.get_tag('NM') - p.get_tag('NM')); da.append(p.get_tag('AS') - h.get_tag('AS'))
            w.write('\t'.join(map(str, [n, kind, p.reference_name, p.reference_start, p.reference_end, gene(p.reference_name, p.reference_start, p.reference_end), h.get_tag('NM'), p.get_tag('NM'),
                                        h.get_tag('AS'), p.get_tag('AS'), h.query_alignment_length, p.query_alignment_length, p.mapping_quality])) + '\n')
    print(region, dict(C))
    if dn:
        q = lambda v: statistics.quantiles(v, n=4)
        print(f'reads with their primary elsewhere {len(dn)}: extra edits here, quartiles {q(dn)}; equal or fewer edits here {sum(x <= 0 for x in dn)}; score lost here, quartiles {q(da)}; equal score {sum(x == 0 for x in da)}')
    for (c, s, g), k in loci.most_common(8): print(f'  primaries at {c}:{s}-{s + 100000}  {k}  {g}')

if __name__ == '__main__': main(*sys.argv[1:6])
