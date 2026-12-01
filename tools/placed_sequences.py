#!/usr/bin/env python3
"""Sequences the reference lacks, placed and re-assigned (registers 2010, 2018; O3, opt-in).

    placed_sequences.py calls DET.tsv DUMP.tsv OUT.calls.tsv [--min-subkb 1] [--min-reads 20] [--min-primaries 20]
    placed_sequences.py reps  CALLS.tsv ASSEMBLY.gtf BAM OUT_PREFIX [--consensus GENOME.fa]   -> OUT_PREFIX.fa, .tsv, .names
    placed_sequences.py table CALLS.tsv ASSEMBLY.gtf BAM OUT_PREFIX.tsv NEW.bam OUT [--max-pull 0.01]

DET.tsv / DUMP.tsv = bench/o2_families/locus_sequences.py OUT --names --count conflicts --dump DUMP on the loci to search.
calls: the sequences of a locus that share at least half of the smaller one's linked sites are merged into a cluster; a
  cluster is called when it has >= --min-reads reads and its largest sequence carries >= --min-subkb linked substitutions
  per kb, in a group with >= --min-primaries primary reads (the rule of register 2010, without its truth inputs).
reps: per called cluster the read of median length becomes a contig PLACED_i; OUT_PREFIX.names = the reads with a primary
  on a called locus. The caller aligns those reads again to reference + contigs (same minimap2 command) -> NEW.bam.
table: OUT.placed.tsv, one row per contig: cluster reads, how many now have their primary on the contig, how many of
  those lead every other alignment by > 10 ms, the locus's other reads and how many of them the contig takes (`pull`), and
  `call`: `apart` when pull < --max-pull (register 2018: 41 of 47 removed copies v 24 of 103 clusters where nothing was
  removed, gorilla KB3781; the others take reads of the locus itself, as a second allele does), else `pulls_locus`.
  `alone` when the locus has fewer than --min-other other reads: every read of the locus differs from the reference
  there, which on an individual that is not the reference is an ordinary difference between genomes; not judged.
  OUT.placed.reads.tsv.gz: read, contig, ms lead, for every read whose primary is on a contig.
A contig is a sequence the reference lacks at that locus: a copy or an allele. `apart` is not a proof of a copy.
--selftest runs the pure parts."""
import sys, os, csv, gzip, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'o2_families'))
csv.field_size_limit(1 << 40)

def call_clusters(det, dump, min_subkb, min_reads, min_prim):
    """det rows (group, loci, primary_names), dump rows (locus, alleles, sites_covered, read_names) -> called clusters"""
    from linked_divergence import features, merge
    prim = {}; of = {}
    for r in det:
        n = len(r['primary_names'].split(',')) if r['primary_names'] else 0
        for l in r['loci'].split(','): of[l] = r['group']; prim[l] = n
    per = collections.defaultdict(list)
    for r in dump:
        n, sub, span = features(r['alleles'], r['sites_covered'])
        per[r['locus']].append((set(r['alleles'].split(',')) - {'reference'}, set(r['read_names'].split(',')), 1000 * sub / span))
    out = []
    for l in sorted(per):
        if prim.get(l, 0) < min_prim: continue
        v = per[l]; plain = {q for x in v if not x[0] for q in x[1]}
        for st, S in merge([x[:2] for x in v]):
            big = max((x for x in v if x[1] <= S and x[0] <= st), key=lambda x: len(x[1]))
            if len(S) >= min_reads and big[2] >= min_subkb:
                out.append(dict(group=of[l], kind='.', primaries=prim[l], locus=l, reads=len(S), subkb=f'{big[2]:.2f}', sites=','.join(sorted(st)), read_names=','.join(sorted(S)), plain_names=','.join(sorted(plain))))
    return out

def summarise(cluster, others, prim, best_other, contig, rep, max_pull, min_other=20):
    """reads of the cluster / other reads of its locus; prim {read: (contig, ms)}; best_other {read: best ms elsewhere}"""
    there = lambda q: prim[q][0] == contig and prim[q][1] > best_other.get(q, -1)      # a tie with another place is not a move (register 2020)
    S = [q for q in cluster if q != rep and q in prim]; on = [q for q in S if there(q)]
    oth = [q for q in others if q in prim]; took = sum(there(q) for q in oth); pull = took / len(oth) if oth else 0.0
    return dict(cluster_reads=len(S), on_contig=len(on), lead_gt10=sum(prim[q][1] - best_other.get(q, -1) > 10 for q in on),
                locus_other_reads=len(oth), other_on_contig=took, pull=f'{pull:.4f}', call='alone' if len(oth) < min_other else 'apart' if pull < max_pull else 'pulls_locus')

def selftest():
    det = [dict(group='G', loci='L', primary_names=','.join(f'p{i}' for i in range(30)))]
    dump = [dict(locus='L', alleles='100SA,200SC', sites_covered='100SA,200SC,900ST', read_names=','.join(f'a{i}' for i in range(15))),
            dict(locus='L', alleles='100SA,200SC,900ST', sites_covered='100SA,200SC,900ST', read_names=','.join(f'b{i}' for i in range(8))),
            dict(locus='L', alleles='reference', sites_covered='100SA,200SC,900ST', read_names=','.join(f'r{i}' for i in range(40)))]
    c = call_clusters(det, dump, 1, 20, 20); assert len(c) == 1 and c[0]['reads'] == 23 and c[0]['plain_names'].count('r') == 40, c
    assert call_clusters(det, dump, 1, 30, 20) == [] and call_clusters(det, dump, 1, 20, 31) == []
    prim = {'a1': ('K', 100), 'a2': ('K', 100), 'a3': ('chr1', 90), 'r1': ('chr1', 50), 'r2': ('K', 50)}
    s = summarise(['a0', 'a1', 'a2', 'a3'], ['r1', 'r2', 'r9'], prim, {'a1': 80, 'a2': 95}, 'K', 'a0', 0.01, 2)
    assert summarise(['a0', 'a1'], [], {'a1': ('K', 9)}, {'a1': 9}, 'K', 'a0', 0.01)['on_contig'] == 0          # a tie is not a move
    assert (s['cluster_reads'], s['on_contig'], s['lead_gt10'], s['locus_other_reads'], s['other_on_contig'], s['call']) == (3, 2, 1, 2, 1, 'pulls_locus'), s
    assert summarise(['a0', 'a1'], ['r1', 'r2'], prim, {}, 'K', 'a0', 0.01)['call'] == 'alone' and summarise(['a0', 'a1'], ['r1'], {'a1': ('K', 9), 'r1': ('chr1', 5)}, {}, 'K', 'a0', 0.01, 1)['call'] == 'apart'
    print('placed_sequences selftest ok')

def main():
    if sys.argv[1:] == ['--selftest']: return selftest()
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument('mode', choices=('calls', 'reps', 'table')); ap.add_argument('args', nargs='+')
    ap.add_argument('--min-subkb', type=float, default=1.0); ap.add_argument('--min-reads', type=int, default=20); ap.add_argument('--min-primaries', type=int, default=20); ap.add_argument('--max-pull', type=float, default=0.01); ap.add_argument('--min-other', type=int, default=20); ap.add_argument('--consensus', metavar='GENOME.fa', help='reps: the contig is the locus with the linked sites of the cluster written in (register 2020), not a read')
    a = ap.parse_args(); cols = ('group', 'kind', 'primaries', 'locus', 'reads', 'subkb', 'sites', 'read_names', 'plain_names')
    if a.mode == 'calls':
        det, dump, out = a.args
        C = call_clusters(csv.DictReader(open(det), delimiter='\t'), csv.DictReader(open(dump), delimiter='\t'), a.min_subkb, a.min_reads, a.min_primaries)
        with open(out + '.tmp', 'w') as w: w.write('\t'.join(cols) + '\n'); w.writelines('\t'.join(str(r[k]) for k in cols) + '\n' for r in C)
        os.replace(out + '.tmp', out); print(f'placed_sequences: {len(C)} clusters called at {len({r["locus"] for r in C})} loci -> {out}'); return
    if a.mode == 'reps':
        calls, gtf, bam, out = a.args
        sys.argv = ['place_reassign.py', 'reps', calls, gtf, bam, os.devnull, out] + ([a.consensus] if a.consensus else []); import place_reassign; place_reassign.main(); return
    import pysam, place_reassign as P
    calls, gtf, bam, reps, new, out = a.args
    C = list(csv.DictReader(open(calls), delimiter='\t')); sp = P.loci_spans(gtf, {r['locus'] for r in C}); LR = P.locus_reads(bam, sp)
    prim, best_other = {}, {}
    for r in pysam.AlignmentFile(new):
        if r.is_unmapped or r.is_supplementary: continue
        if r.is_secondary: best_other[r.query_name] = max(best_other.get(r.query_name, -1), r.get_tag('ms'))
        else: prim[r.query_name] = (r.reference_name, r.get_tag('ms'))
    R = {r['contig']: r for r in csv.DictReader(open(reps), delimiter='\t')}; head = ('contig', 'group', 'locus', 'representative', 'length', 'linked_sites', 'subkb', 'cluster_reads', 'on_contig', 'lead_gt10', 'locus_other_reads', 'other_on_contig', 'pull', 'call')
    with open(out + '.placed.tsv.tmp', 'w') as w:
        w.write('\t'.join(head) + '\n')
        for i, r in enumerate(C):
            k = f'PLACED_{i}'
            if k not in R: continue
            names = set(r['read_names'].split(',')); s = summarise(sorted(names), [q for q in LR[r['locus']] if q not in names], prim, best_other, k, R[k]['read'], a.max_pull, a.min_other)
            w.write('\t'.join(str(x) for x in (k, r['group'], r['locus'], R[k]['read'], R[k]['length'], r['sites'].count(',') + 1 if r['sites'] else 0, r['subkb'], *(s[c] for c in head[7:]))) + '\n')
    os.replace(out + '.placed.tsv.tmp', out + '.placed.tsv')
    with gzip.open(out + '.placed.reads.tsv.gz', 'wt') as w:
        w.write('read\tcontig\tms_lead\n'); w.writelines(f'{q}\t{c}\t{m - best_other.get(q, -1) if q in best_other else "NA"}\n' for q, (c, m) in sorted(prim.items()) if c.startswith('PLACED_'))
    print(f'placed_sequences: {len(R)} contigs -> {out}.placed.tsv')

if __name__ == '__main__': main()
