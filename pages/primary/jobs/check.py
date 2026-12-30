"""predictions.tsv v the primaries unmodified minimap2 2.30 wrote; -> primary.json, the table of the page."""
import json, re, collections, subprocess
def prim(f, it=None):
    P = {}
    for l in it or open(f):
        if l[0] == '@': continue
        c = l.split('\t', 5)
        if int(c[1]) & 0x900 == 0: P[c[0]] = f'{c[2]}:{c[3]}'
    return P
R = json.load(open('reads.json')); n = 100
obs = {'default': prim('default.sam'), 'rename': prim('rename.sam'), 'nohash': prim('nohash.sam'), **{f'seed{s}': prim(f'seed{s}.sam') for s in range(1, 21)}}
bam = prim(0, subprocess.run(['samtools', 'view', 'all.bam'], capture_output=True, text=True).stdout.splitlines(True))
print(len(bam), 'reads,', len(R), 'with 2+ alignments; equal best scores:', collections.Counter(r['ties'] for r in R))
print('printing build = unmodified:', prim('print.sam') == obs['default'], '| same primary in the BAM of 29 Dec:', sum(bam[k] == v for k, v in obs['default'].items()))
T = collections.defaultdict(lambda: [0, 0]); idx = {r['name']: i for i, r in enumerate(R)}; bad = []
for l in open('predictions.tsv'):
    w, name, nm, t, p = l.rstrip('\n').split('\t'); k = 'tied' if int(t) > 1 else 'single'
    got = {obs['nohash'][f'read{idx[name]:04d}_{j:02d}'] for j in range(n)} if w == 'nohash' else {obs[w][nm]}
    g = 'seed' if w[:4] == 'seed' else w; T[f'{g}_{k}'][0] += got == {p}; T[f'{g}_{k}'][1] += 1
    if got != {p}: bad.append((w, name, nm, t, p, sorted(got)))
print(dict(T)); print('wrong predictions', len(bad), bad[:20])
tags = collections.defaultdict(dict); cig = collections.defaultdict(dict)
for l in open('default.sam'):
    if l[0] != '@': f = l.rstrip('\n').split('\t'); d = {x[:2]: x[5:] for x in f[11:]}; tags[f[0]][f'{f[2]}:{f[3]}'] = [int(d['NM']), int(d['ms']), f[5].count('N'), int(f[4])]; cig[f[0]][f'{f[2]}:{f[3]}'] = f[5]
moved = lambda k, tied: sum(len({obs[k][f'read{i:04d}_{j:02d}'] for j in range(n)}) > 1 for i, r in enumerate(R) if (r['ties'] > 1) == tied)
M = dict(name_tied=moved('rename', True), noname_tied=moved('nohash', True), name_single=moved('rename', False)); print('reads whose primary changes with the name', M)
seq = {}; fq = open('reads.fq').read().split('\n')
for i in range(0, len(fq) - 3, 4): seq[fq[i][1:]] = fq[i+1]
def copy(h):   # 0 = PRY (minus strand), 1 = PRY2 (plus strand); alignments on the other strand are not of the gene
    if h['chrom'] != 'chrY': return None
    return 0 if h['end'] >= 22907275 and h['start'] < 22931519 and h['rev'] else 1 if h['end'] >= 23326036 and h['start'] < 23350287 and not h['rev'] else None
at = lambda h: f"{h['chrom']}:{h['start']+1}"
def bases(r, start):   # the read without its unaligned ends (poly-A tail)
    c = cig[r['name']][f'chrY:{start}']; L, E = re.match(r'(\d+)S', c), re.search(r'(\d+)S$', c); L, E = (int(x[1]) if x else 0 for x in (E, L))   # PRY is on the minus strand: ends swapped
    s = seq[r['name']]; return s[L:len(s) - E]
out = []; G = collections.defaultdict(list)
for i, r in enumerate(R):       # the page draws spliced reads whose best places are PRY and PRY2 and nothing else
    t = r['hits'][:max(2, r['ties'])]
    if len(t) != 2 or {copy(h) for h in t} != {0, 1}: continue
    t.sort(key=copy); g = [tags[r['name']].get(at(h)) for h in t]
    if not all(x and x[2] for x in g): continue
    w = {at(h): c for c, h in enumerate(t)}; ob = lambda k, nm: str(w[obs[k][nm]])
    out.append([r['name'], r['len'], ob('default', r['name']), ''.join(ob('rename', f'read{i:04d}_{j:02d}') for j in range(n)), ''.join(ob(f'seed{s}', r['name']) for s in range(1, 21)), i, 0,
                [[h['start'] + 1, h['score'], h['hash'], h['x'], h['y'], h['cnt'], x[0], x[2]] for h, x in zip(t, g)]])
    if g[0][0] == g[1][0] == 0 and t[0]['score'] == t[1]['score']: G[bases(r, t[0]['start'] + 1), t[0]['start'], t[1]['start']].append(out[-1])
b, V = max(G.items(), key=lambda x: len(x[1]))
for o in V: o[6] = 1
print('drawn', len(out), '| same aligned bases, no mismatch at either copy:', len(V), 'reads,', len(b[0]), 'bases, at PRY', sum(o[2] == '0' for o in V))
json.dump(dict(reads=len(bam), tied=sum(r['ties'] > 1 for r in R), ties=collections.Counter(r['ties'] for r in R), counts=T, moved=M, same=len(b[0]), pairs=out), open('primary.json', 'w'), separators=(',', ':'))
