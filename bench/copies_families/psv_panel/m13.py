#!/usr/bin/env python3
"""row 2444 step 13, M13: PSVs learned from the sample's own confidently placed reads.
m13.py SEL.bam FULL.bam TIES.tsv.gz READS.txt OUT.tsv [THREADS]   |   --selftest
For each near-tied read in READS.txt: candidates = loci within 10 ms of the best (as M5). At every read position aligned on all
candidates, each candidate's reference position gets the sample's base profile from primary reads NOT in the tie table (rival > 10 ms
away or none). A position votes only if the bases present (>= PRESENT of >= MINDEPTH reads) differ between candidates: a PSV of THIS
individual, the reference's own PSVs and alleles included or not. P(read base | copy) = (1-e) f(b) + e/3 (1 - f(b)), f over the
present bases; posterior >= 0.99 -> pick. Output in realign.py's columns (rb_pick = M13) so real.py scores it."""
import collections, gzip, math, multiprocessing, os, sys
sys.path.insert(0, os.path.expanduser('~/Rustle/bench/copies_families'))
import near_tie_psv as N

MINDEPTH, PRESENT, POST, BAND, CAPDEPTH = 5, 0.2, 0.99, 10, 200
COMP = str.maketrans('ACGT', 'TGCA')


def present(cnt):
    """Counter of bases -> {base: frequency among the bases present} or None if too shallow"""
    tot = sum(cnt.values())
    if tot < MINDEPTH: return None
    keep = {b: n for b, n in cnt.items() if n >= PRESENT * tot}
    s = sum(keep.values()); return {b: n / s for b, n in keep.items()}


def informative(profiles):
    """profiles: one {base: f} per candidate (read orientation) -> True if the present base sets differ"""
    return len({frozenset(p) for p in profiles}) > 1


def posterior(read_bases, profiles_by_pos, err):
    """read_bases[k] = the read's base at informative position k; profiles_by_pos[k] = per-candidate profiles -> posteriors"""
    n = len(profiles_by_pos[0]) if profiles_by_pos else 0
    ll = [0.0] * n
    for b, prof in zip(read_bases, profiles_by_pos):
        for i, f in enumerate(prof):
            q = f.get(b, 0.0); ll[i] += math.log((1 - err) * q + err / 3 * (1 - q))
    top = max(ll); z = sum(math.exp(x - top) for x in ll)
    return [math.exp(x - top) / z for x in ll]


G = {}


def pile_init(bam, tied):
    import pysam
    G['bam'] = pysam.AlignmentFile(bam); G['tied'] = tied


def pile(job):
    """job = (chrom, start, end, positions) -> {(chrom, pos): Counter of bases of untied primary reads (reference strand)}"""
    c, s, e, want = job; out = {}; want = set(want)
    for col in G['bam'].pileup(c, s, e, truncate=True, max_depth=CAPDEPTH * 20, min_base_quality=0, stepper='nofilter'):
        p = col.reference_pos
        if p not in want: continue
        n = collections.Counter(); k = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or pr.is_del or pr.is_refskip or a.query_name in G['tied']: continue
            n[a.query_sequence[pr.query_position].upper()] += 1; k += 1
            if k >= CAPDEPTH: break
        out[(c, p)] = n
    return out


def main(sel, full, ties, names, out, threads=1):
    import pysam
    want = set(l.strip() for l in open(names) if l.strip())
    tied = set()
    with gzip.open(ties, 'rt') as f:
        for l in f:
            if l[0] != '#' and not l.startswith('read\t'): tied.add(l.split('\t', 1)[0])
    recs = collections.defaultdict(list)
    for r in pysam.AlignmentFile(sel, check_sq=False):
        if r.query_name in want and not r.is_unmapped and not r.is_supplementary: recs[r.query_name].append(r)
    R, need = {}, set()
    for q, rs in recs.items():
        L = N.loci_with_records(rs); best = max(x['ms'] for x in L)
        cands = [i for i, x in enumerate(L) if x['ms'] >= best - BAND]
        pr = next((r for r in rs if not r.is_secondary), None)
        if len(cands) < 2 or pr is None or pr.query_sequence is None: R[q] = None; continue
        length = pr.infer_read_length(); fwd = pr.query_sequence.upper()
        if pr.is_reverse: fwd = fwd.translate(COMP)[::-1]
        err = max(N.EFLOOR, pr.get_tag('NM') / max(pr.query_alignment_length, 1))
        maps = [N.read_map(L[i]['rec'].cigartuples, L[i]['rec'].reference_start, L[i]['rec'].is_reverse, length) for i in cands]
        common = sorted(set(maps[0]).intersection(*maps[1:]))
        for i, m in zip(cands, maps):
            for p in common: need.add((L[i]['chrom'], m[p][0]))
        R[q] = (cands, L, maps, common, fwd, err)
    prof = {}
    with multiprocessing.Pool(threads, pile_init, (full, tied)) as pool:
        for d in pool.imap_unordered(pile, list(N.jobs_of(need)), chunksize=4): prof.update(d)
    n = collections.Counter()
    with open(out, 'w') as w:
        w.write('read\trb_pick\trb_set\trf_pick\trb_nomember\trf_members\tm13_positions\tm13_post\n')
        for q, v in R.items():
            if v is None: w.write(f'{q}\tNA\tNA\tNA\t0\t0\t0\tNA\n'); n['no_rival'] += 1; continue
            cands, L, maps, common, fwd, err = v; bases, profs = [], []
            for p in common:
                ps = []
                for i, m in zip(cands, maps):
                    f = present(prof.get((L[i]['chrom'], m[p][0]), collections.Counter()))
                    if f is None: break
                    if L[i]['rec'].is_reverse: f = {b.translate(COMP): x for b, x in f.items()}   # to the read's forward strand
                    ps.append(f)
                if len(ps) == len(cands) and informative(ps): bases.append(fwd[p]); profs.append(ps)
            if not bases: w.write(f'{q}\tNA\t{",".join(map(str, cands))}\tNA\t0\t0\t0\tNA\n'); n['no_position'] += 1; continue
            post = posterior(bases, profs, err); k = max(range(len(cands)), key=lambda i: post[i])
            order = sorted(range(len(cands)), key=lambda i: -post[i]); S, acc = [], 0.0
            for i in order:
                S.append(cands[i]); acc += post[i]
                if acc >= POST: break
            pick = cands[k] if post[k] >= POST else 'NA'; n['assigned' if pick != 'NA' else 'unsure'] += 1
            w.write(f'{q}\t{pick}\t{",".join(map(str, sorted(S)))}\tNA\t0\t0\t{len(bases)}\t{post[k]:.6f}\n')
    print(f'reads {len(R)}; positions piled {len(need)}; ' + ', '.join(f'{k} {v}' for k, v in sorted(n.items())))


def selftest():
    C = collections.Counter
    assert present(C(A=3)) is None
    assert present(C(A=9, G=1)) == {'A': 1.0}                         # 10 % is an error, not an allele
    assert present(C(A=5, G=5)) == {'A': 0.5, 'G': 0.5}
    assert not informative([{'A': 1.0}, {'A': 1.0}])
    assert informative([{'A': 1.0}, {'G': 1.0}]) and informative([{'A': .5, 'G': .5}, {'A': 1.0}])
    e = 0.01
    p = posterior(['A'], [[{'A': 1.0}, {'G': 1.0}]], e); assert p[0] > 0.99, p              # one sample PSV decides
    p = posterior(['G'], [[{'A': .5, 'G': .5}, {'G': 1.0}]], e); assert 0.3 < p[0] < 0.4, p  # allele: G is half as likely at copy 0
    p = posterior(['A'], [[{'A': .5, 'G': .5}, {'G': 1.0}]], e); assert p[0] > 0.98, p       # A only exists at copy 0
    print('selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    else: main(*a[:5], threads=int(a[5]) if len(a) > 5 else 1)
