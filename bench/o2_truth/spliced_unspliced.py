#!/usr/bin/env python3
"""Reads tied between a spliced and an unspliced family member, with their true origin (register 1995).

    spliced_unspliced.py READS.tsv MM.sel.bam        (truth table and its alignments, see the PREREG)"""
import sys, csv, collections, pysam
BAND, MIN_INTRON = 10, 50

def clips(r):
    c = r.cigartuples; return (c[0][1] if c[0][0] in (4, 5) else 0) + (c[-1][1] if c[-1][0] in (4, 5) else 0)

def main(tsv, bam, out=None):
    T = {}; iv = collections.defaultdict(list)
    for r in csv.DictReader(open(tsv), delimiter='\t'):
        L = []
        for x in r['loci'].split(';'):
            i, c, se = x.split(':')[:3]; a, b = map(int, se.split('-')); L.append((c, a, b)); iv[c].append((a, b))
        T[r['read']] = (r['status'], {int(i) for i in r['origin_loci'].split(',')} if r['origin_loci'] else set(), L)
    glob = {}                                      # (contig, a, b) of a read -> one locus id for all reads (overlapping intervals joined)
    for c, v in iv.items():
        v = sorted(set(v)); cur = None; end = -1
        for a, b in v:
            if a > end: cur = (c, a)
            end = max(end, b); glob[(c, a, b)] = cur
    recs = collections.defaultdict(list)
    for r in pysam.AlignmentFile(bam):
        if r.is_unmapped or r.is_supplementary or r.query_name not in T: continue
        L = T[r.query_name][2]; k = next((i for i, (c, a, b) in enumerate(L) if c == r.reference_name and a <= r.reference_end and r.reference_start <= b), None)
        if k is None: continue
        recs[r.query_name].append((r.get_tag('ms'), k, any(o == 3 and n >= MIN_INTRON for o, n in r.cigartuples), clips(r), r.get_tag('NM'), not r.is_secondary))
    alone = collections.Counter(); units = []
    for q, v in recs.items():
        st, org, L = T[q]; best = max(x[0] for x in v); byloc = {}
        for x in v:
            if x[1] not in byloc or x[0] > byloc[x[1]][0]: byloc[x[1]] = x
        near = [x for x in byloc.values() if x[0] >= best - BAND]
        if len(near) == 1: alone[glob[L[near[0][1]]]] += 1; continue
        if st != 'decidable' or not org: continue
        sp = [x for x in near if x[2]]; un = [x for x in near if not x[2]]
        if sp and un: units.append((q, org, L, max(sp), max(un), near))
    n = len(units); C = collections.Counter()
    if out:        # one line per unit, for evidence from the whole library (placed-alone counts of the label stage)
        with open(out, 'w') as o:
            o.write('read\torigin\tprimary\tspliced_locus\tunspliced_locus\n')
            for q, org, L, sp, un, near in units:
                pr = next((x for x in near if x[5]), None); f = lambda x: '%s:%d-%d' % L[x[1]]
                o.write(f"{q}\t{'spliced' if sp[1] in org else 'unspliced' if un[1] in org else 'other'}\t{'spliced' if pr and pr[1] == sp[1] else 'unspliced' if pr and pr[1] == un[1] else 'other'}\t{f(sp)}\t{f(un)}\n")
    for q, org, L, s, u, near in units:
        o = 'spliced' if s[1] in org else 'unspliced' if u[1] in org else 'another locus'; C['origin ' + o] += 1
        prim = next((x for x in near if x[5]), None); C['primary at the origin'] += prim is not None and prim[1] in org
        C['default spliced right'] += s[1] in org
        ev = abs(s[3] - u[3]) >= 10 or abs(s[4] - u[4]) >= 2; C['per-read evidence (clip >= 10 or NM >= 2)'] += ev
        if ev:
            pick = (s if (s[3], s[4]) < (u[3], u[4]) else u); C['  it points to the origin'] += pick[1] in org
        C['ms differs'] += s[0] != u[0]
        if s[0] != u[0]: C['  the higher ms is the origin'] += (s if s[0] > u[0] else u)[1] in org
        a_s, a_u = alone[glob[L[s[1]]]], alone[glob[L[u[1]]]]; C['placed-alone counts differ'] += a_s != a_u
        pick = s if a_s > a_u else u if a_u > a_s else (prim or s); C['more placed-alone reads: right'] += pick[1] in org
        if a_s != a_u: C['  where the counts differ: right'] += (s if a_s > a_u else u)[1] in org
        C['spliced member has placed-alone reads, unspliced none'] += a_s > 0 and a_u == 0; C['unspliced member has placed-alone reads, spliced none'] += a_u > 0 and a_s == 0
    print(f'reads placed alone (one locus within {BAND} ms): {sum(alone.values())}; units (decidable, tied spliced v unspliced): {n}')
    for k, v in C.items(): print(f'{k}\t{v}\t{v / max(1, n):.3f}')

if __name__ == '__main__': main(*sys.argv[1:])
