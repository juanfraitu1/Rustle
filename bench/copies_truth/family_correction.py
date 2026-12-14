#!/usr/bin/env python3
"""Register 2040: correcting read errors inside a tied group, by a family pileup with REFERENCE family columns (P), by
correlation clustering (C), or both (PC), against today's rule (A0). The arms use the reads and the reference only; the
haplotypes judge.

    family_correction.py prep  RUN_DIR OUT           OUT/exons.fa (exons of every locus read at), OUT/reads.txt (tied reads)
    family_correction.py score RUN_DIR BAM OUT [--arms all|A0,C,P:5:0.1,...] [--threads N]
        reads OUT/ref.paf (minimap2 -c --cs of exons.fa on the reference), OUT/{mat,pat}.sam (tied reads on the haplotypes)
    family_correction.py exons MULTICOPY.gtf GENOME.fa OUT.fa   every locus's exons, named as `prep` names them: the input of
        minimap2 -c --cs -x asm20 -s 40 -m 20 -N 2000 -p 0.01 --secondary=yes GENOME.fa OUT.fa > REF.paf  (recurrence_test.py --family-paf REF.paf)
    family_correction.py selftest
RUN_DIR holds the pipeline's g.multicopy.gtf and g.copies.sequences.cache (the sequence test's collection)."""
import sys, os, re, math, collections, pickle, multiprocessing
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, '..', 'copies_families')); sys.path.insert(0, H)
import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
from recurrence_test import decide, by_isoform
from family_columns import columns

# moved here from recurrence_test.py on 2026-12-05 with its --cluster cc option removed there (register 1932: stopped)
def site_err(err, length, x, mult):
    """probability that a read shows (or hides) the variant x by error; IsoCon's per-variant rates with |D| = 1"""
    ins, de, sub = err; u = mult.get(x, 1)
    return min(0.25, (max(sub, 1) / length / 3.0) * u if x[1] == 'S' else (max(ins, 1) / length / 4.0) * u if x[1] == 'I' else (max(de, 1) / length) * u)

def correlation_clusters(pat, err, length, mult, sites, rounds=10):
    """Correlation clustering of the reads (register 1932). Nodes = reads with the same covered sites and alleles. Two nodes
    are scored by the log-likelihood ratio of 'one sequence' against 'two sequences' over the sites both cover (agree: the
    chance two different sequences agree there, from the allele frequency; disagree: the chance of an error in either).
    Greedy merging of the pair of clusters with the largest positive total, then single-node moves. Reads covering no site
    join the cluster when there is exactly one, else they are ambiguous. -> [[reads]], ambiguous reads"""
    by = collections.defaultdict(list)
    for q, p in pat.items(): by[(frozenset(p), tuple(sorted(p.items())))].append(q)
    blank = [q for k, qs in by.items() if not k[0] for q in qs]
    keys = sorted((k for k in by if k[0]), key=lambda k: (-len(by[k]), k[1]))
    if not keys: return ([blank] if blank else []), []
    cov = collections.Counter(); alt = collections.Counter()
    for q, p in pat.items():
        for x, a in p.items(): cov[x] += 1; alt[x] += a
    f = {x: min(1 - 1e-6, max(1e-6, alt[x] / cov[x])) for x in cov}
    n = len(keys); size = [len(by[k]) for k in keys]; P = [dict(k[1]) for k in keys]
    E = [{x: sum(site_err(err[q], length[q], x, mult) for q in by[k]) / len(by[k]) for x in k[0]} for k in keys]
    w = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            t = 0.0
            for x in P[i].keys() & P[j].keys():
                e = min(0.49, E[i][x] + E[j][x])
                t += math.log((1 - e) / (f[x] ** 2 + (1 - f[x]) ** 2)) if P[i][x] == P[j][x] else math.log(e / (2 * f[x] * (1 - f[x])))
            w[i][j] = w[j][i] = t * size[i] * size[j]
    cl = {i: [i] for i in range(n)}; W = {i: {j: w[i][j] for j in range(n) if j != i and w[i][j] != 0.0} for i in range(n)}   # cluster-to-cluster totals, kept up to date
    while len(cl) > 1:
        best = max(((v, a, b) for a, d in W.items() for b, v in d.items() if a < b), key=lambda z: z[0], default=(0, 0, 0))
        if best[0] <= 0: break
        _, a, b = best; cl[a] += cl.pop(b)
        for c, v in W.pop(b).items():
            if c == a: continue
            W[a][c] = W[a].get(c, 0.0) + v; W[c][a] = W[a][c]; W[c].pop(b, None)
        W[a].pop(b, None)
    cl = list(cl.values())
    for _ in range(rounds):
        moved = False
        for i in range(n):
            cur = next(k for k, c in enumerate(cl) if i in c)
            sc = [sum(w[i][b] for b in c if b != i) for c in cl]
            k = max(range(len(cl)), key=lambda z: sc[z])
            if sc[k] > sc[cur] + 1e-9 and k != cur: cl[cur].remove(i); cl[k].append(i); moved = True
            elif sc[cur] < -1e-9 and max(sc) <= 0 and len(cl[cur]) > 1: cl[cur].remove(i); cl.append([i]); moved = True
            cl = [c for c in cl if c]
        if not moved: break
    out = [[q for i in c for q in by[keys[i]]] for c in cl]
    if len(out) == 1: out[0] += blank; blank = []
    return out, blank

GRID = [(k, f) for k in (3, 5, 10) for f in (0.05, 0.10, 0.20)]
MAXPAT = 1000


def load(run):
    with open(run + '/g.copies.sequences.cache', 'rb') as fh: return pickle.load(fh)['units']


def exons_of(run):
    ex = collections.defaultdict(set); loc = {}
    for l in open(run if os.path.isfile(run) else run + '/g.multicopy.gtf'):      # a GTF path: the stage's own call (recurrence_test --family-paf)
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon':
            g = re.search(r'gene_id "([^"]+)"', f[8]).group(1); ex[g].add((int(f[3]) - 1, int(f[4]))); loc[g] = f[0]
    return ex, loc


def locus(rep, ex):
    return rep if rep in ex else re.sub(r'\.\d+$', '', rep) if re.sub(r'\.\d+$', '', rep) in ex else None


def prep(run, od):
    import pysam
    units = load(run); ex, loc = exons_of(run); done = set(); n = 0
    fa = pysam.FastaFile(os.environ['GENOME'])
    with open(od + '/exons.fa', 'w') as e:
        for _, _, rep, _, _ in units:
            g = locus(rep, ex)
            if g is None or g in done: continue
            done.add(g)
            for s, t in sorted(ex[g]): e.write(f'>{g}|{loc[g]}|{s}|{t}\n{fa.fetch(loc[g], s, t).upper()}\n'); n += 1
    with open(od + '/reads.txt', 'w') as o: o.writelines(sorted({q + '\n' for u in units for q in u[3]}))
    print('loci', len(done), 'exons', n, 'units', len(units), 'without a locus', sum(1 for u in units if locus(u[2], ex) is None))


def exons_fa(gtf, genome, out):
    import pysam
    ex, loc = exons_of(gtf); fa = pysam.FastaFile(genome)
    with open(out, 'w') as e:
        for g in sorted(ex):
            for s, t in sorted(ex[g]): e.write(f'>{g}|{loc[g]}|{s}|{t}\n{fa.fetch(loc[g], s, t).upper()}\n')


def psv_sites(od, ex, loc):
    """{locus: set of (pos0, 'S', base)} that a reference hit other than the locus itself carries"""
    out = collections.defaultdict(set)
    for l in open(od if os.path.isfile(od) else od + '/ref.paf'):
        f = l.split('\t'); g, c, s, t = f[0].split('|'); s, t = int(s), int(t)
        if f[5] == c and int(f[7]) < t and int(f[8]) > s: continue          # the locus itself
        for o, b in columns(l)[1].items():
            if b is not None: out[g].add((s + o, 'S', b))
    return out


# ---------------------------------------------------------------- the arms: which differences each read keeps
def mark(q, x): return (x[0], x[1], ('#', q, x[2]))        # set back: still an error of the read (its own error rate), never a site


def arm_p(reads, psv, k, f):
    """family pileup over the reads of one locus read"""
    sup = collections.Counter(x for v, _ in reads.values() for x in v)
    import bisect
    pos = sorted({x[0] for x in sup}); d = [0] * (len(pos) + 1)
    for v, bl in reads.values():                 # reads covering each position: a difference array over the sorted positions
        for a, b in bl: d[bisect.bisect_left(pos, a)] += 1; d[bisect.bisect_left(pos, b)] -= 1
    cov = {}; t = 0
    for i, p in enumerate(pos): t += d[i]; cov[p] = t
    keep = {x for x, n in sup.items() if (x[1] == 'S' and x in psv and n >= 2) or (n >= k and n >= f * max(1, cov[x[0]]))}
    return {q: ({x if x in keep else mark(q, x) for x in v}, bl) for q, (v, bl) in reads.items()}


def arm_c(reads, mult):
    """correlation clustering (row 1932's objective); inside a cluster of >= 2 reads a difference is kept for the reads
    carrying it when at least half of the cluster's reads covering it carry it; reads alone keep nothing"""
    import bisect
    sup = collections.Counter(x for v, _ in reads.values() for x in v if not isinstance(x[2], tuple))
    sites = sorted(x for x, n in sup.items() if n >= 2); spos = [x[0] for x in sites]
    pat = {}; err = {}; length = {}
    for q, (v, bl) in reads.items():
        p = {}
        for a0, b0 in bl:
            for x in sites[bisect.bisect_left(spos, a0):bisect.bisect_left(spos, b0)]: p[x] = x in v
        pat[q] = p
        e = [x for x in v if isinstance(x[2], tuple) or sup[x] < 2]
        err[q] = (sum(1 for x in e if x[1] == 'I'), sum(1 for x in e if x[1] == 'D'), sum(1 for x in e if x[1] == 'S'))
        length[q] = max(1, sum(b - a for a, b in bl))
    if len({(frozenset(p), tuple(sorted(p.items()))) for p in pat.values()}) > MAXPAT: return None
    groups, blank = correlation_clusters(pat, err, length, mult, sites)
    keep = collections.defaultdict(set)
    for qs in groups:
        if len(qs) < 2: continue
        cn = collections.defaultdict(lambda: [0, 0])
        for q in qs:
            for x, a in pat[q].items(): cn[x][a] += 1
        ok = {x for x, (no, yes) in cn.items() if 2 * yes >= no + yes}
        for q in qs: keep[q] = {x for x in pat[q] if pat[q][x] and x in ok}
    return {q: ({x if x in keep[q] else mark(q, x) for x in v}, bl) for q, (v, bl) in reads.items()}


def run_unit(args):
    """one locus read, one arm -> [(isoform, candidate reads, alleles)] of the kept sequences with >= 2 reads, the kept
    differences per read; None = hypervariable (not judged in any arm)"""
    (k, loci, rep, rd, mult), arm, psv = args
    reads = {q: v[:2] for q, v in rd.items()}
    if arm[0] in ('P', 'PC'): reads = arm_p(reads, psv, arm[1], arm[2])
    if arm[0] == 'N': reads = {q: ({x if x[1] == 'S' else mark(q, x) for x in v}, bl) for q, (v, bl) in reads.items()}   # register 2184: indels set back
    iso, _ = by_isoform({q: v[2] for q, v in rd.items()})
    out = []; kept = {}
    for ci, ch in enumerate(sorted(iso), 1):
        r = {q: reads[q] for q in iso[ch]}
        if arm[0] in ('C', 'PC'):
            r = arm_c(r, mult)
            if r is None: return None
        cs, _, _ = decide(r, mult, max_patterns=MAXPAT)
        if cs is None: return None
        out += [(ci, c['reads'], sorted(x for x in c['pat'] if c['pat'][x])) for c in cs if len(c['reads']) >= 2]
        sup = collections.Counter(x for v, _ in r.values() for x in v)          # what decide uses: differences of >= 2 reads
        for q, (v, _) in r.items(): kept[q] = {x for x in v if not isinstance(x[2], tuple) and sup[x] >= 2}
    return out, kept


# ---------------------------------------------------------------- the judge (haplotypes)
def read_positions(units, run, bam, ex, loc, qual=None):
    """{read: {pos0: query offset in the read's own orientation}} at its original substitutions, from the record the
    sequence test collected (same aligned blocks); `qual` (a dict) is filled with {read: {pos0: base quality}}"""
    import pysam
    B = pysam.AlignmentFile(bam); out = {}
    for k, loci, rep, rd, mult in units:
        g = locus(rep, ex)
        if g is None: continue
        s = min(a for a, _ in ex[g]); e = max(b for _, b in ex[g])
        for r in B.fetch(loc[g], s, e):
            q = r.query_name
            if q not in rd or q in out or r.is_supplementary or [tuple(b) for b in r.get_blocks()] != [tuple(b) for b in rd[q][1]]: continue
            want = {x[0] for x in rd[q][0] if x[1] == 'S'}; L = r.infer_read_length()
            pr = [(qp, rp) for qp, rp in r.get_aligned_pairs(matches_only=True) if rp in want]
            out[q] = {rp: (L - 1 - qp if r.is_reverse else qp) for qp, rp in pr}
            if qual is not None and r.query_qualities is not None: qual[q] = {rp: r.query_qualities[qp] for qp, rp in pr}
    return out


def hap_match(sam, need):
    """{read: {query offset: True/False}} at the best hit (fewest edits + clipped bases), offsets in `need` only"""
    best = {}
    for l in open(sam):
        if l[0] == '@': continue
        f = l.split('\t', 6); q = f[0]
        if q not in need: continue
        fl = int(f[1])
        if fl & 4 or fl & 2048: continue
        ops = re.findall(r'(\d+)([MIDNSHP=X])', f[5]); nm = int(re.search(r'\tNM:i:(\d+)', l).group(1))
        c = nm + sum(int(n) for n, o in ops if o in 'SH')
        if q in best and best[q][0] <= c: continue
        L = sum(int(n) for n, o in ops if o in 'SHI=XM'); st = {}; qp = 0; want = need[q]
        for n, o in ops:
            n = int(n)
            if o in '=X':
                for i in range(n):
                    p = L - 1 - (qp + i) if fl & 16 else qp + i
                    if p in want: st[p] = (o == '=')
                qp += n
            elif o in 'SHI': qp += n
        best[q] = (c, st)
    return {q: v[1] for q, v in best.items()}


def judge(res, units, qpos, hm):
    """-> sequences judged, confirmed, S, E, R, sites"""
    seqs = conf = 0; inn = [0, 0]; out = [0, 0]
    for i, (k, loci, rep, rd, mult) in enumerate(units):
        if res[i] is None: continue
        cands, kept = res[i]
        for q, (v, bl, *_) in rd.items():          # site level: every original substitution of every read
            for x in v:
                if x[1] != 'S': continue
                o = qpos.get(q, {}).get(x[0]); m = hm.get(q, {}).get(o) if o is not None else None
                if m is None or q not in kept: continue          # reads ambiguous between isoforms: no decision
                (inn if m else out)[0] += 1; (inn if m else out)[1] += x not in kept[q]
        for ci, qs, al in cands:                    # sequence level: kept non-reference sequences of >= 3 reads
            al = [x for x in al if x[1] == 'S']
            if len(qs) < 3 or not al: continue
            n = d = 0
            for q in qs:
                for x in al:
                    if x not in rd[q][0]: continue
                    o = qpos.get(q, {}).get(x[0]); m = hm.get(q, {}).get(o) if o is not None else None
                    if m is None: continue
                    n += 1; d += m
            if n: seqs += 1; conf += d >= 0.8 * n
    return seqs, conf, conf / seqs if seqs else 0, out[1] / out[0] if out[0] else 0, inn[1] / inn[0] if inn[0] else 0, inn[0] + out[0]


_G = {}
def _job(a): return run_unit((_G['units'][a[0]], a[1], _G['psv'].get(locus(_G['units'][a[0]][2], _G['ex']), set())))


def score(run, bam, od, arms, threads):
    units = load(run); ex, loc = exons_of(run); psv = psv_sites(od, ex, loc)
    print(f'units {len(units)}, loci with reference family columns {len(psv)}, PSV-supported substitutions {sum(map(len, psv.values()))}', flush=True)
    qpos = read_positions(units, run, bam, ex, loc)
    need = {q: set(v.values()) for q, v in qpos.items()}
    hm = hap_match(od + '/mat.sam', need)
    for q, v in hap_match(od + '/pat.sam', need).items():          # a site is in the DNA when either haplotype has it
        hm[q] = {o: hm.get(q, {}).get(o, False) or m for o, m in v.items()} if q in hm else v
    print(f'reads with positions {len(qpos)}, with a haplotype hit {len(hm)}', flush=True)
    _G.update(units=units, psv=psv, ex=ex)
    rows = []
    with multiprocessing.get_context('fork').Pool(threads) as pool:
        base = None
        for arm in arms:
            order = sorted(range(len(units)), key=lambda i: -len(units[i][3]))
            res = dict(zip(order, pool.map(_job, [(i, arm) for i in order], chunksize=1)))
            if arm[0] == 'A0': skip = {i for i, r in res.items() if r is None}
            res = {i: (None if i in skip else r) for i, r in res.items()}          # hypervariable under A0 = out of every arm
            j = judge(res, units, qpos, hm); rows.append((arm, j))
            if arm[0] == 'A0': base = j
            name = ':'.join(map(str, arm))
            print(f'{name}\tsequences {j[0]}\tconfirmed {j[1]}\tS {j[2]:.3f}\tE {j[3]:.3f}\tR {j[4]:.3f}\tsites {j[5]}'
                  + (f'\tN/A0 {j[1] / base[1]:.3f}\tdS {j[2] - base[2]:+.3f}' if base and base[1] else ''), flush=True)
    return rows


def parse_arms(s):
    if s == 'all': return [('A0',), ('C',)] + [('P', k, f) for k, f in GRID] + [('PC', k, f) for k, f in GRID]
    out = []
    for t in s.split(','):
        p = t.split(':'); out.append((p[0],) if len(p) == 1 else (p[0], int(p[1]), float(p[2])))
    assert out[0] == ('A0',), 'A0 must come first'
    return out


def selftest():
    S = lambda p, b: (p, 'S', b)
    reads = {f'r{i}': ({S(10, 'G')} | ({S(20, 'T')} if i < 3 else set()), [(0, 100)]) for i in range(10)}
    reads['e'] = ({S(30, 'A')}, [(0, 100)]); reads['e2'] = ({S(30, 'A')}, [(0, 100)])
    out = arm_p(reads, {S(30, 'A')}, 5, 0.1)
    assert S(10, 'G') in out['r0'][0] and S(20, 'T') not in out['r0'][0] and S(30, 'A') in out['e'][0], out['r0']   # 3 < k: set back; PSV kept at 2
    assert any(isinstance(x[2], tuple) for x in out['r0'][0])
    out = arm_p(reads, set(), 3, 0.5)
    assert S(20, 'T') not in out['r0'][0] and S(10, 'G') in out['r0'][0]            # 3 of 12 < f
    s1, s2 = (100, 'S', 'A'), (200, 'S', 'C'); pat = {f'a{i}': {s1: True, s2: True} for i in range(3)}; pat.update({f'b{i}': {s1: False, s2: False} for i in range(3)})
    g, blank = correlation_clusters(pat, {q: (0, 0, 1) for q in pat}, {q: 1000 for q in pat}, {}, [s1, s2])          # two sequences, three reads each
    assert sorted(sorted(x) for x in g) == [['a0', 'a1', 'a2'], ['b0', 'b1', 'b2']] and not blank, (g, blank)
    print('selftest ok')


if __name__ == '__main__':
    c = sys.argv[1]
    if c == 'selftest': selftest()
    elif c == 'prep': prep(sys.argv[2], sys.argv[3])
    elif c == 'exons': exons_fa(*sys.argv[2:5])
    elif c == 'score':
        import argparse
        ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('run'); ap.add_argument('bam'); ap.add_argument('out')
        ap.add_argument('--arms', default='all'); ap.add_argument('--threads', type=int, default=8); a = ap.parse_args()
        score(a.run, a.bam, a.out, parse_arms(a.arms), a.threads)
