#!/usr/bin/env python3
"""What are the clusters that linked_divergence.py calls in groups with no removed copy? (register 2010, post hoc)

    null_calls.py names CALLS.tsv [CALLS.tsv ...] OUT.names         up to 30 reads per cluster and 30 plain reads of its locus
    null_calls.py classify CALLS.tsv REFERENCE.bam MAT.sam PAT.sam OUT.tsv

CALLS.tsv = linked_divergence.py --calls. The reads are aligned to the individual's two haplotype assemblies (MAT.sam,
PAT.sam: all reads of OUT.names). Cost of a read at a place = differences (NM) plus clipped bases, per kb of the read.
Per calling cluster: the median cost on the reference (REFERENCE.bam primaries), on each haplotype, and on the better
haplotype whether its reads land where the PLAIN reads of the locus land (reads in sequences with no linked site).
Class, by the better haplotype h:
  in neither haplotype      its cost is more than half the reference cost (the differences stay)
  allele of the locus       the differences go away on h, and >= half of the reads land where the plain reads land on h
  separate place            they go away on h, and the reads land apart from the plain reads on h
  no plain reads            they go away on h, the locus has no plain read to compare with
--selftest runs the pure part."""
import sys, csv, statistics, collections
csv.field_size_limit(1 << 40)

def klass(ref, hap, same, plain):
    """ref / hap = median cost per kb on the reference and on the better haplotype; same = share of reads landing with the
    plain reads there (None without plain reads)"""
    if hap > ref / 2: return 'in neither haplotype'
    if not plain: return 'no plain reads'
    return 'allele of the locus' if same >= 0.5 else 'separate place'

def best(path):
    """{read: (cost per kb, contig, start, end)} of the cheapest record per read"""
    import pysam
    out = {}
    for r in pysam.AlignmentFile(path, check_sq=False):
        if r.is_unmapped or r.is_supplementary: continue
        ct = r.cigartuples; L = r.infer_read_length(); c = 1000 * (r.get_tag('NM') + sum(n for o, n in ct if o in (4, 5))) / max(1, L)
        if r.query_name not in out or c < out[r.query_name][0]: out[r.query_name] = (c, r.reference_name, r.reference_start, r.reference_end)
    return out

def main():
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert klass(10, 6, 1.0, True) == 'in neither haplotype' and klass(10, 1, 0.9, True) == 'allele of the locus' and klass(10, 1, 0.1, True) == 'separate place' and klass(10, 0, None, False) == 'no plain reads'
        print('null_calls selftest ok'); return
    if a[0] == 'names':
        names = set()
        for p in a[1:-1]:
            for r in csv.DictReader(open(p), delimiter='\t'):
                for k in ('read_names', 'plain_names'): names.update(sorted(x for x in r[k].split(',') if x)[:30])
        open(a[-1], 'w').write('\n'.join(sorted(names)) + '\n'); return
    calls, ref, mat, pat, out = a[1:6]; rows = list(csv.DictReader(open(calls), delimiter='\t'))
    want = {q for r in rows for k in ('read_names', 'plain_names') for q in sorted(x for x in r[k].split(',') if x)[:30]}
    import pysam
    R = {}
    for r in pysam.AlignmentFile(ref, threads=8):
        if r.query_name in want and not (r.is_unmapped or r.is_secondary or r.is_supplementary):
            R[r.query_name] = 1000 * (r.get_tag('NM') + sum(n for o, n in r.cigartuples if o in (4, 5))) / max(1, r.infer_read_length())
    H = {'mat': best(mat), 'pat': best(pat)}; med = lambda v: statistics.median(v) if v else float('inf'); cn = collections.Counter(); cr = collections.Counter()
    with open(out, 'w') as w:
        w.write('group\tkind\tprimaries\tlocus\treads\tsubkb\tcost_reference\tcost_mat\tcost_pat\tbetter\tplain_reads\tplain_cost_better\tlands_with_plain\tclass\n')
        for r in rows:
            S = sorted(r['read_names'].split(','))[:30]; P = sorted(x for x in r['plain_names'].split(',') if x)[:30]
            cost = {h: med([H[h][q][0] for q in S if q in H[h]]) for h in H}; h = min(cost, key=lambda k: (cost[k], k)); cref = med([R[q] for q in S if q in R])
            pl = collections.defaultdict(list); [pl[H[h][q][1]].append(H[h][q][2:]) for q in P if q in H[h]]; got = [q for q in S if q in H[h]]
            same = sum(any(s < H[h][q][3] and H[h][q][2] < e for s, e in pl.get(H[h][q][1], ())) for q in got) / max(1, len(got)) if pl else None
            k = klass(cref, cost[h], same, bool(pl)); cn[(r['kind'], k)] += 1; cr[r['kind']] += 1
            w.write(f"{r['group']}\t{r['kind']}\t{r['primaries']}\t{r['locus']}\t{r['reads']}\t{r['subkb']}\t{cref:.2f}\t{cost['mat']:.2f}\t{cost['pat']:.2f}\t{h}\t{len(P)}\t{med([H[h][q][0] for q in P if q in H[h]]):.2f}\t{'NA' if same is None else format(same, '.2f')}\t{k}\n")
    for kind in sorted(cr):
        print(f'{kind}: calling clusters {cr[kind]}: ' + '; '.join(f'{k} {n}' for (kk, k), n in sorted(cn.items()) if kk == kind))

if __name__ == '__main__': main()
