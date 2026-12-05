#!/usr/bin/env python3
"""Row 2148: do a gene's multimapping reads follow its duplicated segment?

    segment_ties.py CASES.tsv OUT.tsv SAMPLE=BAM ...        (python with pysam; BAM indexed, secondaries with ms tags)
    segment_ties.py --selftest

CASES.tsv (no header): sample, gene, chrom, pieces a-b,.. (the part of the gene's locus that aligns to its family),
gene exons a-b,.., family member loci chr:a-b;.., identity of the best joining alignment.
Reads = primary alignments on the gene. ON = >= 100 aligned bases in the pieces and at least as many as on the gene's
exons outside them; OFF = none in the pieces and >= 100 on those exons; the rest is `mixed`.
reach = the read has a secondary alignment inside a family member locus; near = one with ms >= primary ms - 10."""
import sys, collections

def inside(blocks, ivs): return sum(max(0, min(b, y) - max(a, x)) for a, b in blocks for x, y in ivs)

def minus(ivs, cut):                                             # ivs with cut removed
    out = []
    for a, b in ivs:
        for x, y in sorted(cut):
            if x >= b or y <= a: continue
            if x > a: out.append((a, x))
            a = max(a, y)
        if a < b: out.append((a, b))
    return out

def kind(p, e): return 'on' if p >= 100 and p >= e else 'off' if p == 0 and e >= 100 else 'mixed'

def main(cases, out, *bams):
    import pysam
    B = {k: pysam.AlignmentFile(v) for k, v in (b.split('=', 1) for b in bams)}; iv = lambda s: [tuple(map(int, x.split('-'))) for x in s.split(',') if x]
    with open(out, 'w') as w:
        w.write('sample\tgene\tidentity\ton_reads\ton_reach\ton_near\toff_reads\toff_reach\toff_near\tmixed_reads\n')
        for l in open(cases):
            s, gene, c, pieces, exons, members, ident = l.rstrip('\n').split('\t'); pieces = iv(pieces); rest = minus(iv(exons), pieces); bam = B[s]
            lo = min(a for a, _ in pieces + rest); hi = max(b for _, b in pieces + rest); R = {}
            for r in bam.fetch(c, lo, hi):
                if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
                k = kind(inside(r.get_blocks(), pieces), inside(r.get_blocks(), rest))
                R[r.query_name] = [k, r.get_tag('ms') if r.has_tag('ms') else None, False, False]
            for m in members.split(';'):
                mc, se = m.split(':'); a, b = map(int, se.split('-'))
                for r in bam.fetch(mc, a - 1, b):
                    q = R.get(r.query_name)
                    if q and r.is_secondary:
                        q[2] = True
                        if q[1] is not None and r.has_tag('ms') and r.get_tag('ms') >= q[1] - 10: q[3] = True
            n = collections.Counter(); 
            for k, _, reach, near in R.values(): n[k] += 1; n[k, 'reach'] += reach; n[k, 'near'] += near
            w.write(f"{s}\t{gene}\t{ident}\t{n['on']}\t{n['on', 'reach']}\t{n['on', 'near']}\t{n['off']}\t{n['off', 'reach']}\t{n['off', 'near']}\t{n['mixed']}\n")
    print(open(out).read())

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert minus([(0, 100), (200, 300)], [(50, 250)]) == [(0, 50), (250, 300)] and inside([(0, 10), (20, 30)], [(5, 25)]) == 10
        assert kind(150, 100) == 'on' and kind(0, 100) == 'off' and kind(50, 500) == 'mixed' and kind(0, 50) == 'mixed'
        print('selftest ok')
    else: main(*sys.argv[1:])
