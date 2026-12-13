#!/usr/bin/env python3
"""Linked substitutions of a sample's sequences against its own haplotype assemblies: which are RNA editing? (register 2011)

    editing_truth.py names DUMP.tsv OUT.names                         up to 30 reads of each sequence with a substitution
    editing_truth.py sites DUMP.tsv BAM GENOME.fa MAT.sam PAT.sam OUT.tsv      MAT.sam = - : no haplotypes, in_dna NA
    editing_truth.py summary SITES.tsv [SKIP_LOCUS_REGEX]             the editing class against the control classes

DUMP.tsv = locus_sequences.py --dump (every sequence IsoCon's test keeps at a locus and isoform). Per sequence and
linked substitution (a non-reference base its reads carry together): the change on the transcript strand (reads are
transcript-strand, -uf), whether the read base is a match in the reads' cheapest alignment to either haplotype
(in_dna yes / no; null_sites.py), and what a detector may use without the DNA: reads of the sequence, level (reads of
the locus's sequences carrying the base / reads of those covering the site), linked substitutions of the sequence and
how many are A>G, distance to the nearest other A>G of the sequence, the neighbours on the transcript strand, whether
the reference base is soft-masked (a repeat), the longest run of equal bases at the site."""
import sys, os, re, csv, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import null_sites as N
csv.field_size_limit(1 << 40)
SUB = re.compile(r'(\d+)S([ACGT])$')

def subs(field): return {int(m.group(1)) - 1: m.group(2) for m in map(SUB.match, field.split(',')) if m}

def summary(path, skip):
    """sequences whose linked substitutions are all one change, >= 2 sites: the editing class (A>G) against the others"""
    seq = collections.defaultdict(list)
    for r in csv.DictReader(open(path), delimiter='\t'):
        if not re.search(skip, r['locus']): seq[(r['locus'], r['isoform'], r['seq_reads'], r['seq_subs'], r['seq_ag'])].append(r)
    c = collections.defaultdict(lambda: [0, 0, 0, 0]); one = [0, 0, 0]
    for v in seq.values():
        t = {r['change'] for r in v}
        if len(t) == 1 and len(v) >= 2: x = c[t.pop()]; x[0] += 1; x[1] += len(v); x[2] += sum(r['in_dna'] == 'no' for r in v); x[3] += sum(r['in_dna'] == 'yes' for r in v)
        if len(v) == 1 and v[0]['change'] == 'A>G': one[0] += 1; one[1] += v[0]['in_dna'] == 'no'; one[2] += v[0]['in_dna'] == 'yes'
    print(f'sequences with a linked substitution {len(seq)}; all of one change with >= 2 sites: change, sequences, sites, not in the DNA, in the DNA')
    for k, v in sorted(c.items(), key=lambda z: -z[1][0]): print(f'  {k}\t' + '\t'.join(map(str, v)))
    print(f'  one A>G site alone: sequences {one[0]}, not in the DNA {one[1]}, in the DNA {one[2]}')
    ctl = max((c[k][0] for k in ('T>C', 'G>A', 'C>T')), default=0); print(f"COUNTS sequences={len(seq)} ag={c['A>G'][0]} ag_sites={c['A>G'][1]} ag_not_dna={c['A>G'][2]} ag_dna={c['A>G'][3]} largest_control={ctl}")

def main():
    a = sys.argv[1:]
    if a[0] == 'summary': return summary(a[1], a[2] if len(a) > 2 else r'NC_011120\.1|chrM')
    rows = list(csv.DictReader(open(a[1]), delimiter='\t')); rows = [r for r in rows if subs(r['alleles'])]
    pick = lambda r: sorted(r['read_names'].split(','))[:30]
    if a[0] == 'names': open(a[2], 'w').write('\n'.join(sorted({q for r in rows for q in pick(r)})) + '\n'); return
    bam, fa, mat, pat, out = a[2:7]; import pysam
    want = {q for r in rows for q in pick(r)}; rd = {}
    for x in pysam.AlignmentFile(bam, threads=8):
        if x.query_name in want and not (x.is_unmapped or x.is_secondary or x.is_supplementary):
            L = x.infer_read_length(); rd[x.query_name] = (x.reference_name, x.is_reverse, {rp: (L - 1 - qp if x.is_reverse else qp, x.query_sequence[qp]) for qp, rp in x.get_aligned_pairs(matches_only=True)})
    H = {} if mat == '-' else {'mat': N.hap(mat, want), 'pat': N.hap(pat, want)}; F = pysam.FastaFile(fa)
    carry = collections.Counter(); cover = collections.Counter()          # per (locus, site key): reads of the dumped sequences
    for r in csv.DictReader(open(a[1]), delimiter='\t'):
        n = int(r['reads'])
        for k in r['sites_covered'].split(','): cover[(r['locus'], k)] += n
        for k in r['alleles'].split(','): carry[(r['locus'], k)] += n
    with open(out, 'w') as w:
        w.write('locus\tisoform\tseq_reads\tisoform_reads\tseq_subs\tseq_ag\tsite\tchange\tin_dna\tmat\tpat\tcarriers\tlevel\tnearest_ag\tup\tdown\tmasked\trun\n')
        for i, r in enumerate(rows):
            S = pick(r); sites = subs(r['alleles']); got = []
            for pos, base in sorted(sites.items()):
                car = [q for q in S if q in rd and rd[q][2].get(pos, (0, ''))[1] == base]
                if not car: continue
                chrom, rev = rd[car[0]][0], rd[car[0]][1]; st = {}
                for h in H:
                    v = [H[h][q][1].get(rd[q][2][pos][0]) for q in car if q in H[h]]; v = [x for x in v if x is not None]
                    st[h] = 'NA' if not v else 'match' if 2 * sum(v) > len(v) else 'differs'
                raw = F.fetch(chrom, max(0, pos - 10), pos + 11); i0 = min(10, pos); ctx = raw.upper(); rb = ctx[i0]
                up, down = (ctx[i0 - 1:i0], ctx[i0 + 1:i0 + 2]) if not rev else (ctx[i0 + 1:i0 + 2].translate(N.COMP), ctx[i0 - 1:i0].translate(N.COMP))
                ch = f'{rb.translate(N.COMP)}>{base.translate(N.COMP)}' if rev else f'{rb}>{base}'; k = f'{pos + 1}S{base}'
                got.append([pos, ch, 'yes' if 'match' in st.values() else 'no' if 'differs' in st.values() else 'NA', st.get('mat', 'NA'), st.get('pat', 'NA'), len(car),
                            carry[(r['locus'], k)] / max(1, cover[(r['locus'], k)]), up, down, int(raw[i0].islower()), N.run(ctx, i0)])
            ag = sorted(g[0] for g in got if g[1] == 'A>G')
            for g in got:
                near = min((abs(g[0] - p) for p in ag if p != g[0]), default=-1)
                w.write(f"{r['locus']}\t{r['isoform']}\t{r['reads']}\t{r['isoform_reads']}\t{len(got)}\t{len(ag)}\t{g[0] + 1}\t{g[1]}\t{g[2]}\t{g[3]}\t{g[4]}\t{g[5]}\t{g[6]:.3f}\t{near}\t{g[7]}\t{g[8]}\t{g[9]}\t{g[10]}\n")

if __name__ == '__main__': main()
