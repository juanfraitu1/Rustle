"""both.py pick BASE OUT | score OUT : do the two read groups of a gene come from the two parents?  (between the two steps: 5_both.sbatch)
Rustle's `haplotypes` stage splits the reads of a gene in two (x.hap.reads.tsv.gz); it is never given the parents. Up to 10 reads per group (seed 3050; genes with 3 or more in each) are aligned to the mother's and to the
father's assembly. A read fits the parent with the higher best alignment score; equal = undecided. Rules set before the run (2026-12-29):
 a gene counts when both groups have 3 or more decided reads; a group's parent = the one that more than half of its decided reads fit;
 both = the two groups have different parents; same = one parent twice; unclear = a tie in a group. Control: the same reads, labels shuffled within each gene.
Added after the first run, because a random split also gives `both` in half of the genes: clear = both, and 9 in 10 or more of the decided reads of each group fit its parent; reads that fit their own group's parent, over all judged genes; the same two for the control."""
import collections, gzip, json, random, re, sys
def pick(base, out):
    G = collections.defaultdict(lambda: ([], []))
    with gzip.open(base + '/x.hap.reads.tsv.gz', 'rt') as f:
        next(f)
        for l in f: g, r, h = l.rstrip('\n').split('\t'); G[g][int(h)].append(r)
    R = random.Random(3050); n = 0
    with open(out + '/picked.tsv', 'w') as o, open(out + '/names', 'w') as q:
        names = set()
        for g in sorted(G):
            if min(map(len, G[g])) < 3: continue
            n += 1
            for h in (0, 1):
                for r in R.sample(sorted(G[g][h]), min(10, len(G[g][h]))): o.write(f'{g}\t{r}\t{h}\n'); names.add(r)
        q.writelines(r + '\n' for r in sorted(names))
    print('genes with two groups', len(G), '; with 3 or more reads in each', n, '; reads', len(names))
def best(path):
    b = {}
    for l in open(path):
        f = l.split('\t'); s = int(re.search(r'AS:i:(-?\d+)', l)[1]); b[f[0]] = max(s, b.get(f[0], -10**9))
    return b
def judge(v):        # [(group, 'm' | 'f' | None)] -> verdict, share of reads that fit the mother in each group
    n = [[sum(1 for h, p in v if h == g and p == w) for w in 'mf'] for g in (0, 1)]
    if min(map(sum, n)) < 3: return None, None
    s = [a / (a + b) for a, b in n]
    if .5 in s: return 'unclear', s
    return ('both' if (s[0] > .5) != (s[1] > .5) else 'same'), s
def tally(c, v):
    k, s = judge(v); c[str(k)] += 1
    if k:
        c['judged'] += 1; c['clear'] += k == 'both' and all(max(x, 1 - x) >= .9 for x in s); d = [(h, p) for h, p in v if p]
        c['reads'] += len(d); c['reads fit'] += sum((p == 'm') == (s[h] > .5) for h, p in d)
    return k
def score(out):
    m, f = best(out + '/mat.paf'), best(out + '/pat.paf'); G = collections.defaultdict(list); n = collections.Counter()
    for l in open(out + '/picked.tsv'):
        g, r, h = l.split(); p = None if r not in m and r not in f or m.get(r, -10**9) == f.get(r, -10**9) else 'm' if m.get(r, -10**9) > f.get(r, -10**9) else 'f'; G[g].append((int(h), p)); n[p] += 1
    R = random.Random(3051); res, con = collections.Counter(), collections.Counter(); per = {}
    for g in sorted(G):
        lab = [h for h, _ in G[g]]; R.shuffle(lab); per[g] = tally(res, G[g]); tally(con, [(h, p) for h, (_, p) in zip(lab, G[g])])
    o = dict(genes=len(G), reads=sum(n.values()), decided=n['m'] + n['f'], result=res, control=con); json.dump(o, open(out + '/both.json', 'w')); json.dump(per, open(out + '/both.genes.json', 'w'))
    print(o)
def selftest():
    v = [(0, 'm')] * 3 + [(1, 'f')] * 3; assert judge(v) == ('both', [1, 0]); assert judge([(0, 'm')] * 3 + [(1, 'm')] * 3)[0] == 'same'; assert judge(v[:5])[0] is None; assert judge([(0, 'm'), (0, 'f')] * 2 + [(1, 'f')] * 3)[0] == 'unclear'; c = collections.Counter(); tally(c, v); assert c['clear'] == 1 and c['reads fit'] == c['reads'] == 6; print('ok')
if __name__ == '__main__': {'pick': pick, 'score': score, 'selftest': selftest}[sys.argv[1]](*sys.argv[2:])
