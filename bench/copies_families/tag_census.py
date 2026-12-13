#!/usr/bin/env python3
"""Which BAM tags and CIGAR features tell a foreign read from a resident one at a planted locus (register 1988).

    tag_census.py PLANT_DIR SCENARIO HIDDEN.tsv BAM OUT.tsv

A primary lands on the planted copy holding most of its aligned bases (as missing_copy_census.py). Its label:
`resident` (its own copy), `hidden` (a copy the reference lacks), `present` (another copy that is in the reference).
Per feature: AUC of hidden vs resident and of present vs resident, raw and after subtracting the locus median over
every read landing there (what a rule without truth can do). OUT.tsv: one row per read; stdout: the AUC table."""
import sys, collections, csv, statistics

FEATS = ['nm_kb', 'de', 'as_per_base', 'ms_minus_as', 's1_per_base', 'cm_per_base', 's2_over_s1', 'rl_share', 'clip_max', 'clip_sum',
         'indels_kb', 'max_del', 'max_ins', 'mismatch_kb', 'mapq', 'has_sa', 'secondaries', 'as_gap_best_secondary', 'introns']

def feats(r, nsec, best_sec):
    ct = r.cigartuples; q = max(1, r.query_length); ref = max(1, sum(n for o, n in ct if o in (0, 2, 7, 8)))
    t = dict(r.get_tags()); s1 = t.get('s1', 0); AS = t.get('AS', 0)
    clips = [ct[0][1] if ct[0][0] == 4 else 0, ct[-1][1] if ct[-1][0] == 4 else 0]
    return dict(nm_kb=1000 * t.get('NM', 0) / ref, de=t.get('de', 0.0), as_per_base=AS / q, ms_minus_as=t.get('ms', AS) - AS, s1_per_base=s1 / q,
                cm_per_base=t.get('cm', 0) / q, s2_over_s1=t.get('s2', 0) / max(1, s1), rl_share=t.get('rl', 0) / q, clip_max=max(clips), clip_sum=sum(clips),
                indels_kb=1000 * sum(1 for o, n in ct if o in (1, 2)) / ref, max_del=max([n for o, n in ct if o == 2] or [0]), max_ins=max([n for o, n in ct if o == 1] or [0]),
                mismatch_kb=1000 * sum(n for o, n in ct if o == 8) / ref, mapq=r.mapping_quality, has_sa=int('SA' in t), secondaries=nsec,
                as_gap_best_secondary=AS - best_sec if nsec else AS, introns=sum(1 for o, n in ct if o == 3))

def auc(pos, neg):
    """P(a positive value > a negative one), ties half; nan when a side is empty"""
    if not pos or not neg: return float('nan')
    v = sorted([(x, 1) for x in pos] + [(x, 0) for x in neg]); rank_sum = 0.0; i = 0
    while i < len(v):
        j = i
        while j < len(v) and v[j][0] == v[i][0]: j += 1
        rank_sum += sum(k for _, k in v[i:j]) * (i + j + 1) / 2; i = j
    return (rank_sum - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))

def main(P, sc, hid, bam, out):
    import pysam
    U = [l.rstrip('\n').split('\t') for l in open(f'{P}/units.tsv')][1:]; H = {r['copy'] for r in csv.DictReader(open(hid), delimiter='\t')}
    spans = collections.defaultdict(list)
    for f in U:
        if f[1] not in H: spans[f[5]].append((int(f[6]) - 1, int(f[7]), f[1]))
    origin = {l.split('\t')[0]: l.split('\t')[1] for l in open(f'{P}/{sc}.truth.tsv')}
    nsec = collections.Counter(); best = {}; prim = []
    for r in pysam.AlignmentFile(bam):
        if r.is_unmapped or r.is_supplementary: continue
        if r.is_secondary: nsec[r.query_name] += 1; best[r.query_name] = max(best.get(r.query_name, -1 << 30), r.get_tag('AS'))
        else: prim.append(r)
    rows = []
    for r in prim:
        ov = collections.Counter()
        for a, b in r.get_blocks():
            for s, e, c in spans.get(r.reference_name, ()):
                if s < b and a < e: ov[c] += min(b, e) - max(a, s)
        if not ov: continue
        where = max(ov, key=lambda k: (ov[k], k)); g = origin[r.query_name]
        rows.append((where, 'resident' if g == where else 'hidden' if g in H else 'present', r.query_name, feats(r, nsec[r.query_name], best.get(r.query_name, 0))))
    locus_med = {}
    for f in FEATS:
        by = collections.defaultdict(list)
        for w, _, _, x in rows: by[w].append(x[f])
        locus_med[f] = {w: statistics.median(v) for w, v in by.items()}
    with open(out, 'w') as o:
        o.write('locus\tlabel\tread\t' + '\t'.join(FEATS) + '\n')
        for w, lab, n, x in rows: o.write(f'{w}\t{lab}\t{n}\t' + '\t'.join(f'{x[f]:.4g}' for f in FEATS) + '\n')
    n = collections.Counter(lab for _, lab, _, _ in rows); print('reads', dict(n))
    print('feature\thidden_raw\thidden_vs_locus\tpresent_raw\tpresent_vs_locus\tmedian_resident\tmedian_hidden\tmedian_present')
    for f in FEATS:
        v = {lab: [x[f] for _, l, _, x in rows if l == lab] for lab in n}; c = {lab: [x[f] - locus_med[f][w] for w, l, _, x in rows if l == lab] for lab in n}
        g = lambda d, k: d.get(k, [])
        print(f"{f}\t{auc(g(v, 'hidden'), g(v, 'resident')):.3f}\t{auc(g(c, 'hidden'), g(c, 'resident')):.3f}\t{auc(g(v, 'present'), g(v, 'resident')):.3f}\t{auc(g(c, 'present'), g(c, 'resident')):.3f}"
              + ''.join(f"\t{statistics.median(g(v, k)):.4g}" if g(v, k) else '\tnan' for k in ('resident', 'hidden', 'present')))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert auc([2, 3], [0, 1]) == 1.0 and auc([0, 1], [2, 3]) == 0.0 and auc([1], [1]) == 0.5 and auc([1, 2], [1, 2]) == 0.5
        print('ok'); sys.exit()
    main(*sys.argv[1:6])
