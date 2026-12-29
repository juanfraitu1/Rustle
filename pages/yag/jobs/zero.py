from q import *
import pysam
# reads placed uniquely at copies whose annotated exons are identical to another place: what tells them apart?
for sp, n in [*PAIR.items(), ('HSA', 'HSA_A119c'), ('HSA', 'HSA_A014a')]:
    y, GG = genes(sp); R = load(n); s = seen(R); Z = [r for r in R if r['u'] and G[sp][r['g']]['twin_distance'] == '0']; one = {}
    for r in Z: one.setdefault(r['m'], r)
    q = {r['q'] for r in one.values()}; tag = {}
    for r in pysam.AlignmentFile(BAM[n]).fetch(y):
        if r.query_name in q and not r.flag & 0x900: tag[r.query_name] = (r.mapping_quality, r.get_tag('ms'), r.get_tag('s1'), r.get_tag('s2') if r.has_tag('s2') else None)
    sec = collections.defaultdict(int)
    for r in pysam.AlignmentFile(BAM[n]):
        if r.flag & 0x100 and r.query_name in q: sec[r.query_name] = max(sec[r.query_name], r.get_tag('ms'))
    C = collections.defaultdict(list)
    for r in one.values():
        out = sum(b - a for a, b in r['b']) - sum(max(0, min(b, d) - max(a, c)) for a, b in r['b'] for c, d in GG[r['g']]['ex'])
        C[r['g']].append((tag[r['q']][0], out, tag[r['q']][1] - sec[r['q']] if sec[r['q']] else None))
    print('##', n, 'molecules', len(one), 'copies seen', sum(g in s for g in C))
    for g, v in sorted(C.items(), key=lambda k: -len(k[1])):
        if len(v) >= 5: d = [x[2] for x in v if x[2] is not None]; print('  ', g, G[sp][g]['group'], G[sp][g]['biotype'], len(v), 'mol; MAPQ median', st.median(x[0] for x in v), '; >=20 b outside annotated exons', sum(x[1] >= 20 for x in v), '; ms lead <=2:', sum(x <= 2 for x in d), '3-20:', sum(2 < x <= 20 for x in d), '>20:', sum(x > 20 for x in d), 'no secondary', len(v) - len(d))
