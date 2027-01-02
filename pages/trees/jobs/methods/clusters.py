"""Which TBC1D3 copies of each ape lie at the place of human clusters 1 and 2: nearest gene models (lifted from human) on both sides come from chr17:36.0-40.5 Mb.
usage: clusters.py RUN B/189.fa -> tip, species, place, nearest human positions"""
import sys, re, collections, bisect
run, fa = sys.argv[1:3]; TID = re.compile('transcript_id "([^"]+)"')
hum = {}
for l in open(run + '/chosen.gtf'):
    if '\ttranscript\t' in l: c = l.split('\t'); hum[TID.search(l).group(1)] = (c[0], int(c[3]))
tips = [l[1:].strip() for l in open(fa) if l[0] == '>']
for sp in ['CHM13', 'PTR', 'PPA', 'GGO', 'PPY', 'PAB', 'SSY', 'MFA']:
    pos = collections.defaultdict(list)
    if sp == 'CHM13':
        for t, (c, p) in hum.items(): pos[c].append((p, c, p))
    else:
        for l in open(f"{run}/{'to_' if sp in ('SSY', 'MFA') else 'union_to_'}{sp}/x.lifted.gtf"):
            if '\ttranscript\t' in l:
                c = l.split('\t'); t = TID.search(l).group(1)
                if t in hum: pos[c[0]].append((int(c[3]), *hum[t]))
    for v in pos.values(): v.sort()
    for t in tips:
        if not t.startswith(sp + '_'): continue
        m = re.match(r'[A-Z0-9]+_h1_(.+)_(\d+)-(\d+)$', t); c, s, e = m.group(1), int(m.group(2)), int(m.group(3)); v = pos[c]; i = bisect.bisect(v, (s, '', 0))
        # five models on each side, copies of the family itself (chr17 cluster models within the query) do not matter: the side votes
        side = [v[max(0, i - 5):i], v[i:i + 5]]
        vote = [sum(h == 'chr17' and 36.0e6 < p < 40.5e6 for _, h, p in x) for x in side]
        near = [collections.Counter(f'{h}:{p/1e6:.0f}' for _, h, p in x).most_common(1)[0][0] if x else '-' for x in side]
        print(t, sp, 'cluster' if max(vote) >= 3 else 'elsewhere', *vote, *near, sep='\t')
