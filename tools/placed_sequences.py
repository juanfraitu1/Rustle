#!/usr/bin/env python3
"""Sequences the reference lacks, placed and re-assigned (registers 2010, 2018; missing, opt-in).

    placed_sequences.py calls DET.tsv DUMP.tsv OUT.calls.tsv [--min-subkb 1] [--min-reads 20] [--min-primaries 20]
    placed_sequences.py reps  CALLS.tsv ASSEMBLY.gtf BAM OUT_PREFIX GENOME.fa | --read     -> OUT_PREFIX.fa, .tsv, .names
    placed_sequences.py table CALLS.tsv ASSEMBLY.gtf BAM OUT_PREFIX.tsv NEW.bam OUT [ORIG.bam] [--max-pull 0.01]

DET.tsv / DUMP.tsv = tools/locus_sequences.py LOCI.gtf BAM AS_TABLE GENOME.fa OUT --names --count conflicts --dump DUMP
with the sample's WHOLE alignment file and its own score table: no collection of the loci's reads first (HG002: 11 min
with 32 threads against 2 h for collecting, a new table and the serial detector; the collected file had also missed 8% of
the loci's primaries, those outside the regions it was cut from).
calls: the sequences of a locus that share at least half of the smaller one's linked sites are merged into a cluster; a
  cluster is called when it has >= --min-reads reads and its largest sequence carries >= --min-subkb linked substitutions
  per kb, in a group with >= --min-primaries primary reads (the rule of register 2010, without its truth inputs).
reps: per called cluster a contig PLACED_i = the genome over the cluster's linked sites and the span of its reads' alignments
  (5th to 95th percentile, + 500 bases), with the sites of its largest member sequence written in (register 2020: on HG002 with copies removed from its own assembly 0.89
  of a removed copy's reads go to such a contig, 0.79 to a read of the cluster). --read = the old form, the cluster's read
  of median length (no genome needed). OUT_PREFIX.names = the reads with a primary on a called locus, OUT_PREFIX.bed = those
  loci. The caller aligns those reads again to reference + contigs (same minimap2 command) -> NEW.bam; fetched by region,
  not by a scan for names: samtools view -b -F 0x900 -M -L OUT_PREFIX.bed BAM | samtools view -b -N OUT_PREFIX.names - | samtools fastq -
table: OUT.placed.tsv, one row per contig: cluster reads, how many now have their primary on the contig, how many of
  those lead every other alignment by > 10 ms, the locus's other reads and how many of them the contig takes (`pull`), and
  `call`: `apart` when pull < --max-pull (0.01, fixed on gorilla KB3781 in register 2018; judged part of register 2020,
  HG002: 38 of 45 removed copies v 24 of 184 clusters where nothing was removed; the others take reads of the locus itself,
  as a second allele does), else `pulls_locus`. A read is on a contig when its ms there is ahead of everything that is no
  contig of that locus and no sibling contig fits it better.
  `alone` when the locus has fewer than --min-other other reads: every read of the locus differs from the reference
  there, which on an individual that is not the reference is an ordinary difference between genomes; not judged.
  OUT.placed.reads.tsv.gz: read, contig, ms lead, for every read whose primary is on a contig.
  Hallmarks (registers 2471, 2475, 2478), read from ORIG.bam = every record of the called loci's reads in the run's own BAM
  (NEW.bam drops the read's place at its relative once a contig fits it, row 2478): equidistance, clip_excess,
  junction_novelty, hallmarks = how many of rule C's three signs, rule_c = yes when >= 2. See docs/FAMILIES.md, chapter "Missing copies: stage `placed`".
A contig is a sequence the reference lacks at that locus: a copy or an allele. `apart` is not a proof of a copy.
--selftest runs the pure parts."""
import sys, os, csv, gzip, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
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
        n, sub, span = features(r['alleles'], r['sites_covered']); span = int(r['span']) if r.get('span') else span          # row 2251: a dump in graph coordinates carries its own span
        per[r['locus']].append((set(r['alleles'].split(',')) - {'reference'}, set(r['read_names'].split(',')), 1000 * sub / span))
    out = []
    for l in sorted(per):
        if prim.get(l, 0) < min_prim: continue
        v = per[l]; plain = {q for x in v if not x[0] for q in x[1]}
        for st, S in merge([x[:2] for x in v]):
            big = max((x for x in v if x[1] <= S and x[0] <= st), key=lambda x: len(x[1]))
            if len(S) >= min_reads and big[2] >= min_subkb:
                out.append(dict(group=of[l], kind='.', primaries=prim[l], locus=l, reads=len(S), subkb=f'{big[2]:.2f}', sites=','.join(sorted(st)), read_names=','.join(sorted(S)), plain_names=','.join(sorted(plain)), rep_sites=','.join(sorted(big[0]))))
    return out

def summarise(cluster, others, MS, contig, sib, rep, max_pull, min_other=20):
    """reads of the cluster / other reads of its locus; MS {read: {reference: ms}}; sib = the contigs of the locus"""
    from place_reassign import lead_on
    lead = lambda q: lead_on(MS[q], contig, sib)
    S = [q for q in cluster if q != rep and q in MS]; on = [q for q in S if (lead(q) or 0) > 0]
    oth = [q for q in others if q in MS]; took = sum((lead(q) or 0) > 0 for q in oth); pull = took / len(oth) if oth else 0.0
    return dict(cluster_reads=len(S), on_contig=len(on), lead_gt10=sum(lead(q) > 10 for q in on),
                locus_other_reads=len(oth), other_on_contig=took, pull=f'{pull:.4f}', call='alone' if len(oth) < min_other else 'apart' if pull < max_pull else 'pulls_locus')

# Hallmarks (registers 2471, 2475): read from NEW.bam with the extra contigs left out, i.e. the reads as they sit when the copy
# is absent. equidistance = median NM here / NM at the read's best place outside the locus (0 when it has none); clip =
# median soft-clipped share of the cluster's reads minus that of the locus's other reads; junction novelty = share of
# cluster reads with a junction under 2 % of the other reads (needs >= 10 of them). Rule C (2471, frozen on KB3781
# development): rule L (every call here) and >= 2 of clip >= 0.00127, junction novelty >= 1, equidistance >= 0.562.
RULE_C = (('clip', 0.00127), ('jnovel', 1.0), ('equi', 0.562))

def rec_feats(r):
    """pysam record -> (clipped share, junctions, NM)"""
    cl = sum(n for op, n in r.cigartuples if op in (4, 5)); ql = sum(n for op, n in r.cigartuples if op in (0, 1, 4, 5, 7, 8))
    j = []; p = r.reference_start
    for op, n in r.cigartuples:
        if op == 3: j.append((p, p + n))
        if op in (0, 2, 3, 7, 8): p += n
    return cl / max(1, ql), tuple(j), r.get_tag('NM')

def cluster_feats(C, R):
    """C, R = [(at, other_NM)] of the cluster's / the locus's other reads; at = rec_feats at the locus or None"""
    import statistics; med = statistics.median
    c = [x for x in C if x[0]]; r = [x[0] for x in R if x[0]]
    if not c: return dict(equi=None, clip=None, jnovel=None)
    o = dict(clip=med(x[0][0] for x in c) - (med(x[0] for x in r) if r else 0.0), jnovel=None)
    if len(r) >= 10:
        use = collections.Counter(j for x in r for j in set(x[1]))
        o['jnovel'] = sum(any(use[j] < 0.02 * len(r) for j in x[0][1]) for x in c) / len(c)
    o['equi'] = med(x[0][2] / max(1, x[1]) if x[1] is not None else 0.0 for x in c)
    return o

def hallmark_reads(new, span, want, extra):
    """NEW.bam -> {read: (at, other_NM)} for the reads `want` {read: locus}; contigs in `extra` are left out"""
    import pysam
    out = {}
    for r in pysam.AlignmentFile(new):
        g = want.get(r.query_name)
        if g is None or r.is_unmapped or r.is_supplementary or r.reference_name in extra: continue
        c, a, b = span[g]; at, oth = out.get(r.query_name, (None, None)); x = (r.get_tag('ms'), not r.is_secondary)
        if r.reference_name == c and r.reference_start < b and a < r.reference_end:
            if at is None or x > at[0]: at = (x, rec_feats(r))
        elif oth is None or x[0] > oth[0]: oth = (x[0], r.get_tag('NM'))
        out[r.query_name] = (at, oth)
    return {q: (at[1] if at else None, oth[1] if oth else None) for q, (at, oth) in out.items()}

def rule_c(o):
    k = sum(o[f] is not None and o[f] >= c for f, c in RULE_C); return k, 'yes' if k >= 2 else 'no'

def selftest():
    det = [dict(group='G', loci='L', primary_names=','.join(f'p{i}' for i in range(30)))]
    dump = [dict(locus='L', alleles='100SA,200SC', sites_covered='100SA,200SC,900ST', read_names=','.join(f'a{i}' for i in range(15))),
            dict(locus='L', alleles='100SA,200SC,900ST', sites_covered='100SA,200SC,900ST', read_names=','.join(f'b{i}' for i in range(8))),
            dict(locus='L', alleles='reference', sites_covered='100SA,200SC,900ST', read_names=','.join(f'r{i}' for i in range(40)))]
    c = call_clusters(det, dump, 1, 20, 20); assert len(c) == 1 and c[0]['reads'] == 23 and c[0]['plain_names'].count('r') == 40, c
    assert call_clusters(det, dump, 1, 30, 20) == [] and call_clusters(det, dump, 1, 20, 31) == []
    MS = {'a1': {'K': 100, 'chr1': 80}, 'a2': {'K': 100, 'chr1': 95}, 'a3': {'chr1': 90}, 'r1': {'chr1': 50}, 'r2': {'K': 50, 'chr1': 40}}
    s = summarise(['a0', 'a1', 'a2', 'a3'], ['r1', 'r2', 'r9'], MS, 'K', {'K'}, 'a0', 0.01, 2)
    assert (s['cluster_reads'], s['on_contig'], s['lead_gt10'], s['locus_other_reads'], s['other_on_contig'], s['call']) == (3, 2, 1, 2, 1, 'pulls_locus'), s
    assert summarise(['a0', 'a1'], [], {'a1': {'K': 9, 'chr1': 9}}, 'K', {'K'}, 'a0', 0.01)['on_contig'] == 0          # a tie is not a move
    assert summarise(['a0', 'a1'], ['r1', 'r2'], MS, 'K', {'K'}, 'a0', 0.01)['call'] == 'alone' and summarise(['a0', 'a1'], ['r1'], MS, 'K', {'K'}, 'a0', 0.01, 1)['call'] == 'apart'
    rest = [((0.0, ((200, 300),), 1), None) for _ in range(20)]
    o = cluster_feats([((0.3, ((200, 300), (400, 500)), 10), 20)] * 5, rest)
    assert abs(o['clip'] - 0.3) < 1e-9 and o['jnovel'] == 1.0 and o['equi'] == 0.5 and rule_c(o) == (2, 'yes'), o
    o = cluster_feats(rest[:5], rest); assert (o['clip'], o['jnovel'], o['equi']) == (0, 0, 0) and rule_c(o) == (0, 'no'), o
    assert cluster_feats(rest[:5], rest[:3])['jnovel'] is None and cluster_feats([(None, 3)], rest)['equi'] is None
    print('placed_sequences selftest ok')

def main():
    if sys.argv[1:] == ['--selftest']: return selftest()
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument('mode', choices=('calls', 'reps', 'table')); ap.add_argument('args', nargs='+')
    ap.add_argument('--min-subkb', type=float, default=1.0); ap.add_argument('--min-reads', type=int, default=20); ap.add_argument('--min-primaries', type=int, default=20); ap.add_argument('--max-pull', type=float, default=0.01); ap.add_argument('--min-other', type=int, default=20); ap.add_argument('--read', action='store_true', help='reps: the contig is the read of median length of the cluster (register 2018), not the genome with the linked sites written in')
    a = ap.parse_args(); cols = ('group', 'kind', 'primaries', 'locus', 'reads', 'subkb', 'sites', 'read_names', 'plain_names', 'rep_sites')
    if a.mode == 'calls':
        det, dump, out = a.args
        C = call_clusters(csv.DictReader(open(det), delimiter='\t'), csv.DictReader(open(dump), delimiter='\t'), a.min_subkb, a.min_reads, a.min_primaries)
        with open(out + '.tmp', 'w') as w: w.write('\t'.join(cols) + '\n'); w.writelines('\t'.join(str(r[k]) for k in cols) + '\n' for r in C)
        os.replace(out + '.tmp', out); print(f'placed_sequences: {len(C)} clusters called at {len({r["locus"] for r in C})} loci -> {out}'); return
    if a.mode == 'reps':
        if a.read and len(a.args) == 4: (calls, gtf, bam, out), genome = a.args, []
        elif not a.read and len(a.args) == 5: calls, gtf, bam, out = a.args[:4]; genome = [a.args[4]]
        else: sys.exit('placed_sequences reps: CALLS.tsv ASSEMBLY.gtf BAM OUT_PREFIX GENOME.fa, or the first four with --read')
        sys.argv = ['place_reassign.py', 'reps', calls, gtf, bam, os.devnull, out] + genome; import place_reassign; place_reassign.main(); return
    import pysam, place_reassign as P
    calls, gtf, bam, reps, new, out = a.args[:6]; orig = a.args[6] if len(a.args) > 6 else new        # ORIG.bam: the reads' records in the run's BAM (hallmarks)
    C = list(csv.DictReader(open(calls), delimiter='\t')); sp = P.loci_spans(gtf, {r['locus'] for r in C}); LR = P.locus_reads(bam, sp, names=True)
    R = {r['contig']: r for r in csv.DictReader(open(reps), delimiter='\t')}; MS, prim = P.read_places(new); sibs = collections.defaultdict(set)
    for k, r in R.items(): sibs[r['locus']].add(k)
    head = ('contig', 'group', 'locus', 'representative', 'length', 'linked_sites', 'subkb', 'cluster_reads', 'on_contig', 'lead_gt10', 'locus_other_reads', 'other_on_contig', 'pull', 'call', 'equidistance', 'clip_excess', 'junction_novelty', 'hallmarks', 'rule_c')
    want = {q: r['locus'] for r in C for q in LR[r['locus']]}; want.update((q, r['locus']) for r in C for q in r['read_names'].split(','))
    H = hallmark_reads(orig, sp, want, set(R)); f4 = lambda v: '.' if v is None else f'{v:.4g}'
    with open(out + '.placed.tsv.tmp', 'w') as w:
        w.write('\t'.join(head) + '\n')
        for i, r in enumerate(C):
            k = f'PLACED_{i}'
            if k not in R: continue
            names = set(r['read_names'].split(',')); s = summarise(sorted(names), [q for q in LR[r['locus']] if q not in names], MS, k, sibs[r['locus']], R[k]['read'], a.max_pull, a.min_other)
            o = cluster_feats([H[q] for q in names if q in H], [H[q] for q in LR[r['locus']] if q not in names and q in H]); n, rc = rule_c(o)
            w.write('\t'.join(str(x) for x in (k, r['group'], r['locus'], R[k]['read'], R[k]['length'], r['sites'].count(',') + 1 if r['sites'] else 0, r['subkb'], *(s[c] for c in head[7:14]), f4(o['equi']), f4(o['clip']), f4(o['jnovel']), n, rc)) + '\n')
    with gzip.open(out + '.placed.reads.tsv.gz.tmp', 'wt') as w:
        w.write('read\tcontig\tms_lead\n')
        for q, c in sorted(prim.items()):
            if c in R: w.write(f'{q}\t{c}\t{P.lead_on(MS[q], c, sibs[R[c]["locus"]])}\n')
    # the reads table first, the contig table last: a stopped run leaves no new placed.tsv beside a truncated reads table
    os.replace(out + '.placed.reads.tsv.gz.tmp', out + '.placed.reads.tsv.gz')
    os.replace(out + '.placed.tsv.tmp', out + '.placed.tsv')
    print(f'placed_sequences: {len(R)} contigs -> {out}.placed.tsv')

if __name__ == '__main__': main()
