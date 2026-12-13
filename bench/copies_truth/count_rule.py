#!/usr/bin/env python3
"""PREREG r2056 (docs/PREREG_count_rule_2026-12-02.md): the counting rule for putative new copies, from transcripts alone.
A family is OVER COUNT when the port has more real groups (merged haplotypes, >= 6 reads, fate not duplicate / chimera) than
2 x its expressed copies (piles >= 6 reads): one individual holds at most two versions of a copy. Putative calls are kept only
in over-count families. Truth = HG002's own assemblies: a family has an EXTRA copy when mat or pat has more expressed loci
(reads with MAPQ >= 10, spans merged within 20 kb, >= 6 reads) than CHM13 has annotated copies of the family.

  count_rule.py score DUMP.jsonl COPIES.tsv MAT.tsv PAT.tsv        (*.tsv from samtools view: read, contig, start, end, mapq)
  count_rule.py --selftest"""
import sys, json, collections
MIN, MAPQ, GAP = 6, 10, 20000

def loci(spans):
    """spans [(contig, s, e)] -> number of merged loci with >= MIN reads"""
    by = collections.defaultdict(list)
    for c, s, e in spans: by[c].append((s, e))
    n = 0
    for c, v in by.items():
        v.sort(); k = 0; end = None
        for s, e in v:
            if end is not None and s <= end + GAP: k += 1; end = max(end, e)
            else:
                n += k >= MIN; k = 1; end = e
        n += k >= MIN
    return n

def over_count(d):
    groups = sum(1 for m in d['merged'] if len(m['reads']) >= MIN and m['fate'] not in ('duplicate', 'chimera'))
    expressed = sum(1 for v in d['copies'].values() if len(v['pile']) >= MIN)
    return groups, expressed, groups > 2 * expressed

def score(dump, copies, mat, pat):
    ncopy = collections.Counter(l.split('\t')[0] for l in list(open(copies))[1:])
    H = {}
    for h, p in (('mat', mat), ('pat', pat)):
        H[h] = {}
        for l in open(p):
            q, c, s, e, mq = l.rstrip('\n').split('\t')
            if int(mq) >= MAPQ: H[h][q] = (c, int(s), int(e))
    K = collections.Counter(); rows = []
    for l in open(dump):
        d = json.loads(l); f = d['family']
        reads = {q for v in d['copies'].values() for q in v['pile']}
        lm = loci([H['mat'][q] for q in reads if q in H['mat']]); lp = loci([H['pat'][q] for q in reads if q in H['pat']])
        extra = max(lm, lp) > ncopy[f]
        g, x, oc = over_count(d); put = sum(1 for m in d['merged'] if m.get('putative'))
        rows.append((f, ncopy[f], x, g, lm, lp, int(extra), int(oc), put))
        K['families'] += 1; K['truth extra'] += extra; K['over count'] += oc; K['both'] += extra and oc
        K[f'putative in {"extra" if extra else "no-extra"} families'] += put
        K[f'putative kept in {"extra" if extra else "no-extra"} families'] += put if oc else 0
    print('family\tannotated_copies\texpressed_copies\tport_groups\tmat_loci\tpat_loci\ttruth_extra\tover_count\tputative')
    for r in rows: print(*r, sep='\t')
    for k, v in K.items(): print(f'# {k}\t{v}')
    pn, kn = K['putative in no-extra families'], K['putative kept in no-extra families']
    pe, ke = K['putative in extra families'], K['putative kept in extra families']
    drop = 1 - kn / pn if pn else float('nan'); keep = ke / pe if pe else float('nan')
    print(f'# family level: precision {K["both"] / max(1, K["over count"]):.3f} recall {K["both"] / max(1, K["truth extra"]):.3f}')
    ok_drop = pn > 0 and drop >= 0.80; ok_keep = pe >= 5 and keep >= 0.50
    print(f'# K1 drop {drop:.3f} of {pn} putative in no-extra families (bar 0.80); keep {keep:.3f} of {pe} in extra families (bar 0.50, needs >= 5) -> '
          + ('HOLDS' if ok_drop and ok_keep else 'FAILS' if pe >= 5 or not ok_drop else 'keep NOT TESTABLE (fewer than 5), drop ' + ('holds' if ok_drop else 'fails')))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        sp = [('c', i * 10, i * 10 + 5) for i in range(6)] + [('c', 10 ** 6, 10 ** 6 + 5)] * 5 + [('d', 0, 5)] * 6
        assert loci(sp) == 2
        d = {'merged': [{'reads': list(range(6)), 'fate': 'unexplained'}] * 5 + [{'reads': list(range(9)), 'fate': 'chimera'}],
             'copies': {'a': {'pile': list(range(7))}, 'b': {'pile': [1]}}}
        assert over_count(d) == (5, 1, True)
        print('selftest ok')
    else: score(*a[1:5])
