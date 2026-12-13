#!/usr/bin/env python3
"""Keep a locus only when the reads still need it under the EM (register 1905; copies extension, joint provenance test).

    em_filter.py ASSEMBLY.gtf BAM AS_TABLE OUT_PREFIX [--min-em 2] [--label] [--pooled] [--threads N]

Loci, read-to-locus rule and ties as tools/eq_classes.py (minimap2 ms, exact band). Reads tied between loci are shared by
its EM; by default every class has its own no-locus member (row 1877), --pooled = the tool's single `outside`.
Writes OUT_PREFIX.em.tsv (locus, placed, max, em, kept) and OUT_PREFIX.gtf = the assembly without the transcripts of
loci whose EM count is under --min-em (loci no read reaches are dropped too), the others tagged reads_em.
--weighted T (register 1921, opt-in): the alignment scores enter the EM. Every alignment within 10 ms of the read's best
is a candidate with weight exp(-gap / T) (gap in ms units; a substitution costs about 5), and the EM shares the read by
abundance x weight. Reads with one candidate stay placed. `expressed` keeps its meaning (a read whose best score is at
this locus alone). T -> 0 is the default test exactly.
--label drops nothing (user 2026-11-22, the reviewer's point: a family member that is found stays available): every
transcript is kept and tagged copies_status = "expressed" (reads placed here alone, EM >= --min-em), "shared" (no read placed
here alone but the EM still leaves >= --min-em: indistinguishable from its partners on these reads) or "homology_only"
(the EM leaves it under --min-em: the reads that reach it are better explained by other loci, OR no alignment within
10 ms of its read's best lies here at all, column max = 0 of the table: such a locus was assembled from alignments below
the band. The member exists, these reads do not show it expressed. HG002: 1,236 of 3,287 homology_only loci had max = 0
and no primary read).
--shares FILE.tsv.gz (with --weighted; 2026-11-25): one row per (tied read, candidate locus): read, locus, gap (ms below the
read's best), share = the part of the read the EM gives that locus (abundance x exp(-gap / T), the shares of a read sum
to 1). A share is how the EM divides the read between loci it cannot tell apart, NOT a statement of where it came from.
--bootstrap N (with --weighted; row 2138, opt-in, changes no other output): how far a label depends on the reads drawn.
The EM is repeated N times on resampled read counts (Poisson around each observed count, cold start) in two arms: `all`
= every count resampled, `tied` = only the tied reads, the placed ones fixed (what the ties alone leave open). Writes
OUT_PREFIX.em.boot.tsv: locus, status, em, em_lo / em_hi (5% / 95% of arm all), p_keep (share of arm-all repeats with
em >= --min-em), p_keep_tied (same, arm tied), group (loci that share tied reads and whose arm-tied counts move against
each other, r <= -0.5: the reads cannot say which of them it is; `.` = none).
--coverage A (with --weighted; row 2205, opt-in): coverage along the locus enters the EM (oarfish's coverage term,
coverage_term.py; A = its growth rate, oarfish's default 2). A candidate's weight is multiplied by its coverage probability
relative to the read's best-covered candidate: its gap grows by T x ln(p_best / p), so a candidate at a locus whose reads
pile on one part of it loses to one at an evenly covered locus. Reads with one candidate stay placed. With --shares the
column gap is this grown gap. Also writes OUT_PREFIX.cov.tsv (per locus: segments, alignments, covered, cv).
--coverage-profile isoform (row 2207): the profile is per transcript of the locus, not per locus (coverage_term.py)."""
import os as _os, sys as _sys; _sys.path.append(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', 'bench', 'copies_families'))   # modules that stayed in bench/
import sys, os, re, argparse, collections, multiprocessing
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eq_classes as E
import tie_table as TT

def cov_gap(g, p, pmax, T):
    """the gap of a candidate after the coverage term: weight exp(-gap / T) x p / pmax as one gap"""
    import math
    return round(g + T * math.log(pmax / p), 2)

def em_w(classes, placed, T, rounds=None, tol=1e-6):
    """EM with alignment weights: classes {frozenset((locus, gap)): n}; share = theta x exp(-gap / T)."""
    import math
    return E.em_weighted({frozenset((l, math.exp(-g / T)) for l, g in c): n for c, n in classes.items()}, placed, rounds, tol)

def read_shares(c, theta, T):
    """c = [(locus, gap)] of one read -> [(locus, gap, share)]; as em_w's E step (equal by weight when every abundance is 0)"""
    import math
    w = [(l, g, theta.get(l, 0.0) * math.exp(-g / T)) for l, g in c]; z = sum(x for _, _, x in w)
    if z <= 0: w = [(l, g, math.exp(-g / T)) for l, g in c]; z = sum(x for _, _, x in w)
    return [(l, g, x / z) for l, g, x in w]

def _boot_one(x):
    """one repeat: (seed, arm) -> {locus: em}; the inputs are module globals so a fork shares them"""
    import numpy as np
    seed, arm = x; wcl, placed, T = _BOOT; r = np.random.default_rng(seed)
    cl = {c: int(k) for c, k in zip(wcl, r.poisson(list(wcl.values()))) if k}
    pl = dict(zip(placed, (int(k) for k in r.poisson(list(placed.values()))))) if arm == 'all' else dict(placed)
    th = em_w(cl, pl, T) if cl else {}
    return {l: th.get(l, float(pl.get(l, 0))) for l in set(th) | set(pl)}

def bootstrap(wcl, placed, T, n, threads, seed=1):
    """-> {arm: [ {locus: em} x n ]} for arms all and tied"""
    global _BOOT
    _BOOT = (dict(wcl), {l: k for l, k in placed.items() if k}, T)
    jobs = [(seed * 100003 + i, arm) for arm in ('all', 'tied') for i in range(n)]
    if threads > 1:
        with multiprocessing.get_context('fork').Pool(min(threads, len(jobs))) as P: out = P.map(_boot_one, jobs)
    else: out = [_boot_one(j) for j in jobs]
    return {'all': out[:n], 'tied': out[n:]}

def boot_groups(wcl, reps):
    """loci sharing a class whose counts over the repeats are correlated at r <= -0.5 -> {locus: group number}"""
    import numpy as np
    pairs = {(a, b) for c in wcl for a in (l for l, _ in c) for b in (l for l, _ in c) if a < b}
    v = {}; par = {}
    def vec(l):
        if l not in v: v[l] = np.array([r.get(l, 0.0) for r in reps])
        return v[l]
    def find(x):
        while par.setdefault(x, x) != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in sorted(pairs):
        x, y = vec(a), vec(b)
        if x.std() > 0 and y.std() > 0 and np.corrcoef(x, y)[0, 1] <= -0.5: par[find(a)] = find(b)
    roots = sorted({find(x) for x in par}); num = {r: i + 1 for i, r in enumerate(roots)}
    return {x: num[find(x)] for x in par}

def selftest():
    import math
    # bootstrap: two loci tied on every read and no placed read -> each keeps a read in nearly every repeat of the equal
    # split, and their counts are not anti-correlated (the split is equal whatever is drawn); with one placed read at A
    # the tied reads go to A: B is not kept in the tied arm
    cb = collections.Counter({frozenset({('A', 0), ('B', 0)}): 20})
    R = bootstrap(cb, {}, 1.0, 40, 1); assert sum(r.get('B', 0) >= 1 for r in R['tied']) >= 38, R['tied'][:3]
    R = bootstrap(cb, {'A': 5}, 1.0, 40, 1); assert sum(r.get('B', 0) >= 1 for r in R['tied']) == 0 and all(r['A'] >= 5 for r in R['tied'])
    assert boot_groups(cb, [{'A': 3, 'B': 1}, {'A': 1, 'B': 3}, {'A': 2, 'B': 2}]) == {'A': 1, 'B': 1}
    # two loci; 3 reads best at B by one substitution (gap 5 at A). T small: they stay at B; T = 1 and A 1000-fold
    # more abundant: A takes them (at 100-fold B still keeps about one read)
    cl = collections.Counter({frozenset({('B', 0), ('A', 5)}): 3}); pl = {'A': 3000}
    t0 = em_w(cl, pl, 1e-6); t1 = em_w(cl, pl, 1.0); t9 = em_w(cl, {'A': 30}, 1.0)
    assert abs(t0['B'] - 3) < 1e-6, t0
    assert t1['B'] < 0.5 and abs(t1['A'] + t1['B'] - 3003) < 1e-6, t1
    assert t9['B'] > 2.7, t9      # at a 10-fold abundance ratio a one-substitution lead holds (2.8 of 3 reads)
    # exact ties: weights equal, same answer as the counts-only EM
    c2 = collections.Counter({frozenset({('A', 0), ('B', 0)}): 10}); p2 = {'A': 9, 'B': 1}
    tw = em_w(c2, p2, 1.0); tc = E.em(collections.Counter({frozenset({'A', 'B'}): 10}), p2)
    assert all(abs(tw[k] - tc[k]) < 1e-4 for k in tc), (tw, tc)
    sh = read_shares([('B', 0), ('A', 5)], t9, 1.0); assert abs(sum(x for _, _, x in sh) - 1) < 1e-9 and dict((l, x) for l, _, x in sh)['B'] > 0.9, sh
    assert [round(x, 3) for _, _, x in read_shares([('A', 0), ('B', 0)], {}, 1.0)] == [0.5, 0.5]
    # coverage term: a candidate four times less probable by coverage is one whose gap grew by T x ln 4; equal p changes nothing
    assert cov_gap(0, 0.5, 0.5, 1.0) == 0 and cov_gap(3, 0.125, 0.5, 1.0) == round(3 + math.log(4), 2) and cov_gap(0, 0.125, 0.5, 5.0) == round(5 * math.log(4), 2)
    tc = em_w(collections.Counter({frozenset({('A', 0), ('B', cov_gap(0, 0.005, 0.5, 1.0))}): 10}), {}, 1.0)
    assert tc['A'] > 9.8 and tc['B'] < 0.2, tc      # ten exact ties, B's reads pile on a part of it: A takes them
    print('em_filter selftest ok')

def main():
    if sys.argv[1:] == ['--selftest']: return selftest()
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('gtf'); ap.add_argument('bam'); ap.add_argument('tab'); ap.add_argument('out')
    ap.add_argument('--min-em', type=float, default=2); ap.add_argument('--pooled', action='store_true'); ap.add_argument('--label', action='store_true'); ap.add_argument('--threads', type=int, default=8); ap.add_argument('--weighted', type=float, default=None, metavar='T'); ap.add_argument('--shares', metavar='FILE.tsv.gz', help='per tied read, the share the EM gives each candidate locus (needs --weighted)'); ap.add_argument('--bootstrap', type=int, default=0, metavar='N', help='resample the read counts N times and write OUT.em.boot.tsv (needs --weighted)'); ap.add_argument('--coverage', type=float, default=None, metavar='A', help='coverage along the locus enters the EM (needs --weighted; coverage_term.py)'); ap.add_argument('--coverage-profile', choices=('locus', 'isoform'), default='locus'); ap.add_argument('--ties', metavar='FILE', help='the shared tie table (tools/tie_table.py): read when it matches the inputs, else written')
    a = ap.parse_args()
    if a.shares and not a.weighted: ap.error('--shares needs --weighted T')
    if a.bootstrap and not a.weighted: ap.error('--bootstrap needs --weighted T')
    if a.coverage and not a.weighted: ap.error('--coverage needs --weighted T')
    # the Rust binary does the default call (--label --weighted T --ties FILE and no other option) when it is found
    # (`bam_tables em-label`, src/bam_tables.rs: same table, GTF and summary, the EM to the last bit; register 2373;
    # $RUSTLE_BAM_TABLES_BIN, else on PATH). The script runs with RUSTLE_EM_LABEL_PYTHON=1 or RUSTLE_TIE_TABLE_PYTHON=1, with RUSTLE_EM_ROUNDS set, with any
    # other option, or when the binary fails.
    import shutil, subprocess
    exe = None if '1' in (os.environ.get('RUSTLE_EM_LABEL_PYTHON'), os.environ.get('RUSTLE_TIE_TABLE_PYTHON')) or 'RUSTLE_EM_ROUNDS' in os.environ else os.environ.get('RUSTLE_BAM_TABLES_BIN') or shutil.which('bam_tables')
    if exe and a.label and a.weighted and a.ties and not (a.pooled or a.shares or a.bootstrap or a.coverage):
        TT.check_table(a.tab, a.bam)
        if subprocess.run([exe, 'em-label', a.gtf, a.bam, a.tab, a.out, '--ties', a.ties, '--min-em', repr(a.min_em), '--weighted', repr(a.weighted), '--threads', str(a.threads)]).returncode == 0: return
    meta, placed0, pairs, _ = TT.get(a.gtf, a.bam, a.tab, a.threads, a.ties)      # the shared pass (tools/tie_table.py)
    placed, sets = collections.Counter(placed0), collections.defaultdict(set)
    gaps = collections.defaultdict(dict)
    for q, g, gap in pairs:
        if a.weighted: gaps[q][g] = min(gap, gaps[q].get(g, gap))
        if gap == 0: sets[q].add(g)
    placed.pop(E.OUTSIDE, None); classes = collections.Counter()
    cov = None
    if a.coverage:
        import coverage_term as CT
        cov, rows = CT.compute(a.gtf, a.bam, a.tab, a.threads, growth=a.coverage, profile=a.coverage_profile)
        with open(a.out + '.cov.tsv.tmp', 'w') as w:
            w.write('locus\tsegments\talignments\tcovered\tcv\n'); w.writelines(f'{g}\t{k}\t{n}\t{c:.3f}\t{v:.3f}\n' for g, k, n, c, v in rows)
        os.replace(a.out + '.cov.tsv.tmp', a.out + '.cov.tsv')
    if a.weighted:
        solo = collections.Counter(); wcl = collections.Counter(); mem = {}      # solo = reads whose best score is at one locus alone
        for q, d in gaps.items():
            if len(d) == 1: placed.update(k for k in d if k != E.OUTSIDE); continue
            if len(sets[q]) == 1: solo.update(sets[q] - {E.OUTSIDE})
            out = 'outside#' + ','.join(sorted(k for k in d if k != E.OUTSIDE))
            if cov is not None:      # a candidate outside every locus has no profile: the neutral 0.5
                pr = {k: cov.get((q, k), 0.5) for k in d}; pm = max(pr.values()); d = {k: cov_gap(g, pr[k], pm, a.weighted) for k, g in d.items()}
            mem[q] = [(out if (k == E.OUTSIDE and not a.pooled) else k, g) for k, g in d.items()]      # the read's candidates, named once for the EM and the shares
            wcl[frozenset(mem[q])] += 1
        reps = bootstrap(wcl, placed, a.weighted, a.bootstrap, a.threads) if a.bootstrap else None      # before the point estimate, so em_note() reports that one
        theta = em_w(wcl, placed, a.weighted); mx = collections.Counter(placed)
        for c, n in wcl.items():
            for l, _ in c: mx[l] += n
        for l, n in solo.items(): placed[l] += n                       # for the `expressed` label and the placed column only
        if a.shares:
            import gzip
            with gzip.open(a.shares + '.tmp', 'wt', compresslevel=3) as w:
                w.write('read\tlocus\tgap\tshare\n')
                for q, c in mem.items():
                    for l, g, x in sorted(read_shares(c, theta, a.weighted), key=lambda z: -z[2]): w.write(f'{q}\t{l}\t{g}\t{x:.3f}\n')
            os.replace(a.shares + '.tmp', a.shares)
        sets = {}
    for s in sets.values():
        if len(s) == 1: placed.update(s - {E.OUTSIDE})
        else:
            c = frozenset(s)
            if not a.pooled and E.OUTSIDE in c: c = frozenset((c - {E.OUTSIDE}) | {'outside#' + ','.join(sorted(c - {E.OUTSIDE}))})
            classes[c] += 1
    if not a.weighted:
        theta = E.em(classes, placed); mx = collections.Counter(placed)
        for c, n in classes.items():
            for l in c: mx[l] += n
    em = {l: theta.get(l, float(placed.get(l, 0))) for l in meta}
    keep = {l for l in meta if round(em[l], 2) >= a.min_em}   # at the precision the table prints: a 1e-4 leak to a far rival does not unseat a locus (row 1921, amendment)
    status = {l: ('expressed' if placed.get(l, 0) >= 1 else 'shared') if l in keep else 'homology_only' for l in meta}
    with open(a.out + '.em.tsv.tmp', 'w') as w:
        w.write('locus\tplaced\tmax\tem\tkept\tstatus\n')
        for l in sorted(meta, key=lambda l: (meta[l][0], meta[l][1], l)): w.write(f'{l}\t{placed.get(l, 0)}\t{mx[l]}\t{em[l]:.2f}\t{int(l in keep)}\t{status[l]}\n')
    os.replace(a.out + '.em.tsv.tmp', a.out + '.em.tsv')
    if a.bootstrap:
        import numpy as np
        grp = boot_groups(wcl, reps['tied'])
        with open(a.out + '.em.boot.tsv.tmp', 'w') as w:
            w.write('locus\tstatus\tem\tem_lo\tem_hi\tp_keep\tp_keep_tied\tgroup\n')
            for l in sorted(meta, key=lambda l: (meta[l][0], meta[l][1], l)):
                x = np.array([r.get(l, 0.0) for r in reps['all']]); y = np.array([r.get(l, 0.0) for r in reps['tied']])
                w.write(f"{l}\t{status[l]}\t{em[l]:.2f}\t{np.quantile(x, 0.05):.2f}\t{np.quantile(x, 0.95):.2f}\t{(np.round(x, 2) >= a.min_em).mean():.3f}\t{(np.round(y, 2) >= a.min_em).mean():.3f}\t{grp.get(l, '.')}\n")
        os.replace(a.out + '.em.boot.tsv.tmp', a.out + '.em.boot.tsv')
    n = 0; old = re.compile(r' reads_em "[^"]*"; copies_status "[^"]*";')      # labels of an earlier run on this file are replaced, not doubled
    with open(a.out + '.gtf.tmp', 'w') as w:
        for l in open(a.gtf):
            f = l.rstrip('\n').split('\t'); g = re.search(r'gene_id "([^"]+)"', f[8]) if len(f) > 8 else None
            if g and g.group(1) in meta and g.group(1) not in keep and not a.label: n += f[2] == 'transcript'; continue
            if g and g.group(1) in em and f[2] == 'transcript': l = old.sub('', l).rstrip('\n').rstrip(';') + f'; reads_em "{em[g.group(1)]:.1f}"; copies_status "{status[g.group(1)]}";\n'
            w.write(l)
    os.replace(a.out + '.gtf.tmp', a.out + '.gtf')
    c = collections.Counter(status.values())
    print(f'em_filter: {E.em_note()}')
    print(f"em_filter: {len(meta)} loci: expressed {c['expressed']}, shared {c['shared']}, homology_only {c['homology_only']} (under {a.min_em:g} reads by EM; {'kept and labelled' if a.label else str(n) + ' transcripts dropped'}) -> {a.out}.gtf")

if __name__ == '__main__':
    main()
