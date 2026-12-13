#!/usr/bin/env python3
"""Is minimap2's primary at the planted copy, by its ms lead over the best other place? (register row 2298)

    planted_primary_truth.py OUT.tsv LABEL=SET_DIR/SCENARIO ...     e.g. s2243.E=/.../s2243/E

SET_DIR holds plant/{SC.truth.tsv,units.tsv} (bench/copies_families/plant.py) and SC/x.bam (minimap2 --secondary=yes, ms tags).
Per read: primary P; rival = its best-ms other record that is not P's place (other contig, or start > 5 kb away);
lead = ms(P) - ms(rival). P is right at the copy level when it overlaps the planted copy's span, at the unit level when
it overlaps any copy of the planted copy's unit (reference-identical copies share a unit: no read separates them).
Writes one row per label and lead band, and prints the pooled table. --selftest runs the pure parts."""
import sys, collections

BANDS = ['no rival', '< 0', '0', '1-3', '4-5', '6-10', '11-15', '16-20', '21-50', '> 50']

def band(lead):
    if lead is None: return 'no rival'
    if lead < 0: return '< 0'
    if lead == 0: return '0'
    for hi, name in ((3, '1-3'), (5, '4-5'), (10, '6-10'), (15, '11-15'), (20, '16-20'), (50, '21-50')):
        if lead <= hi: return name
    return '> 50'

def judge(recs, spans_copy, spans_unit):
    """recs [(ms, chrom, start, end, is_primary)] of one read; spans [(chrom, start, end)] 0-based half-open.
    -> (lead or None, right at copy, right at unit), or None without a primary."""
    P = next((r for r in recs if r[4]), None)
    if P is None: return None
    hit = lambda spans: any(c == P[1] and s < P[3] and P[2] < e for c, s, e in spans)
    riv = [r[0] for r in recs if r is not P and not (r[1] == P[1] and abs(r[2] - P[2]) <= 5000)]
    return (P[0] - max(riv) if riv else None), hit(spans_copy), hit(spans_unit)

def run(label, path):
    import pysam
    d, sc = path.rstrip('/').rsplit('/', 1)
    span, unit, members = {}, {}, collections.defaultdict(list)
    for l in list(open(d + '/plant/units.tsv'))[1:]:
        f = l.rstrip('\n').split('\t')
        span[f[1]] = (f[5], int(f[6]) - 1, int(f[7])); unit[f[1]] = f[3]; members[f[3]].append(f[1])
    truth = dict(l.split('\t')[:2] for l in open(f'{d}/plant/{sc}.truth.tsv'))
    R = collections.defaultdict(list)
    for r in pysam.AlignmentFile(f'{path}/x.bam'):
        if r.is_unmapped or r.is_supplementary: continue
        R[r.query_name].append((r.get_tag('ms'), r.reference_name, r.reference_start, r.reference_end, not r.is_secondary))
    C = collections.defaultdict(lambda: [0, 0, 0]); worst = None
    for q, cp in truth.items():
        j = judge(R.get(q, []), [span[cp]], [span[m] for m in members[unit[cp]]]) if cp in span else None
        if j is None: C['unmapped'][0] += 1; continue
        c = C[band(j[0])]; c[0] += 1; c[1] += j[1]; c[2] += j[2]
        if not j[2] and j[0] is not None and (worst is None or j[0] > worst): worst = j[0]
    return C, worst

def selftest():
    assert [band(x) for x in (None, -2, 0, 3, 4, 10, 11, 20, 21, 51)] == BANDS
    sp = [('c', 100, 200)]
    assert judge([(50, 'c', 120, 180, True), (45, 'd', 0, 90, False)], sp, sp) == (5, True, True)
    assert judge([(50, 'd', 0, 90, True), (52, 'c', 120, 180, False)], sp, sp + [('d', 0, 100)]) == (-2, False, True)
    assert judge([(50, 'c', 120, 180, True), (50, 'c', 130, 180, False)], sp, sp) == (None, True, True)   # same place: no rival
    assert judge([(50, 'c', 120, 180, False)], sp, sp) is None
    print('selftest ok')

if __name__ == '__main__':
    if '--selftest' in sys.argv: selftest(); sys.exit(0)
    out, sets = sys.argv[1], [a.split('=', 1) for a in sys.argv[2:]]
    pool = collections.defaultdict(lambda: [0, 0, 0]); rows = []; worst_all = None
    for label, path in sets:
        C, worst = run(label, path)
        if worst is not None and (worst_all is None or worst > worst_all): worst_all = worst
        for b in BANDS + ['unmapped']:
            n, c, u = C[b]; rows.append((label, b, n, c, u, '' if worst is None else worst))
            p = pool[b]; p[0] += n; p[1] += c; p[2] += u
    with open(out + '.tmp', 'w') as fh:
        fh.write('set\tms_lead\treads\tprimary_at_copy\tprimary_at_unit\tlargest_lead_with_wrong_unit_in_set\n')
        fh.writelines('\t'.join(map(str, r)) + '\n' for r in rows)
    import os; os.replace(out + '.tmp', out)
    print(f'pooled over {len(sets)} sets\nms lead\treads\tat copy\tat unit\tshare at unit\twrong at unit')
    for b in BANDS + ['unmapped']:
        n, c, u = pool[b]; print(f'{b}\t{n}\t{c}\t{u}\t{u / n:.4f}\t{n - u}' if n else f'{b}\t0')
    print('largest lead with a primary outside the true unit:', worst_all)
