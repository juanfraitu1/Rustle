#!/usr/bin/env python3
"""PREREG Amendment 5: the tandem-array kind with a fixed 12 kb window (F1) and as a fill-in label (F2),
against a truth made by self-alignment. usage: tatest.py --selftest | tatest.py run"""
import sys, os, csv, random, subprocess, tempfile, collections
import numpy as np
import satkind as S, sddiag as D
W, T, TRUTH_MIN, LIMIT = 12000, 0.23, 0.25, 60
H = '/storage/group/kdm16/default/jxi21/fritz/data/chm13/chm13v2.0.fa'
FA = {'a1': H, 'wtc1': H, 'hg': H, 'or': '../genomes/GGO/GGO.fa', 'ptr': '../genomes/PTR/PTR.fa'}


def self_array(seq):
    """Share of bases covered by self-alignments at >= 2 distinct offsets (= in >= 3 copies); None on the time limit."""
    with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as d:
        open(f'{d}/a.fa', 'w').write(f'>a\n{seq}\n')
        try:
            subprocess.run([f'{D.MUM}/nucmer', '--maxmatch', '--nosimplify', '-l', '15', '-c', '40', '-t', '1', '-p', f'{d}/o', f'{d}/a.fa', f'{d}/a.fa'],
                           check=True, capture_output=True, timeout=LIMIT)
        except subprocess.TimeoutExpired:
            return None
        out = subprocess.run([f'{D.MUM}/show-coords', '-T', '-H', f'{d}/o.delta'], check=True, capture_output=True, text=True).stdout
    iv = []                                       # (offset, start, end) on either copy
    for l in out.splitlines():
        a1, a2, b1, b2 = (int(x) for x in l.split('\t')[:4])
        if b1 > b2 or abs(b1 - a1) <= 10: continue          # other strand; the sequence on itself
        iv += [(b1 - a1, a1 - 1, a2), (a1 - b1, b1 - 1, b2)]
    if not iv: return 0.0
    iv.sort(); n = np.zeros(len(seq), np.int32); cur = np.zeros(len(seq), bool); last = iv[0][0]
    for off, s, e in iv:
        if off - last > 10:                                 # a new offset: bank the finished one
            n += cur; cur[:] = False
        cur[s:e] = True; last = off
    n += cur
    return float((n >= 2).mean())


def selftest():
    rng = random.Random(3); rs = lambda k: ''.join(rng.choice('ACGT') for _ in range(k))
    mut = lambda s, p: ''.join(c if rng.random() > p else rng.choice('ACGT') for c in s)
    u = rs(171)
    assert self_array(rs(W)) < 0.02
    assert self_array(''.join(mut(u, 0.02) for _ in range(70))) >= TRUTH_MIN
    assert self_array(''.join(mut(u, 0.15) for _ in range(70))) >= TRUTH_MIN
    x = rs(6000); assert self_array(x + mut(x, 0.02)) < 0.02             # two copies are not an array
    assert self_array(rs(4000) + ''.join(mut(u, 0.02) for _ in range(12)) + rs(5948)) < TRUTH_MIN   # a 2 kb array in 12 kb
    print('selftest ok')


def win(fa, c, s, e):
    m = (s + e) // 2; L = fa.get_reference_length(c); a = max(0, min(m - W // 2, L - W))
    return fa.fetch(c, a, a + W)


def job(x):
    import pysam
    tag, key, path, c, s, e = x
    if job.__dict__.get('pid') != (os.getpid(), path):
        job.pid, job.fa = (os.getpid(), path), pysam.FastaFile(path)
    seq = win(job.fa, c, s, e)
    return tag, key, c, s, e, S.share(seq), self_array(seq) if tag in ('H1', 'or', 'ptr') else ''


def pr(rows):
    """rows: (share, truth share). recall, precision, n truth, n called, n unscored"""
    ok = [(a, b) for a, b in rows if b is not None]
    tp = sum(a >= T and b >= TRUTH_MIN for a, b in ok); t = sum(b >= TRUTH_MIN for _, b in ok); p = sum(a >= T for a, _ in ok)
    return tp / max(1, t), tp / max(1, p), t, p, len(rows) - len(ok)


def run():
    import pysam, multiprocessing as mp
    fa = pysam.FastaFile(H); rng = random.Random(1)
    chroms = [f'chr{i}' for i in range(13, 23)] + ['chrX', 'chrY']; Ls = [fa.get_reference_length(c) for c in chroms]
    jobs = []
    for i in range(2000):
        c = rng.choices(chroms, Ls)[0]; s = rng.randrange(0, fa.get_reference_length(c) - W)
        jobs.append(('H1', f'w{i}', H, c, s, s + W))
    for t in FA:
        for r in csv.DictReader(open(f'fam_{t}.sat.tsv'), delimiter='\t'):
            jobs.append((t, r['locus'], FA[t], r['chrom'], int(r['start']), int(r['end'])))
    res = collections.defaultdict(list)
    with mp.Pool(int(os.environ.get('SLURM_CPUS_PER_TASK', 8))) as p, open('tatest.windows.tsv', 'w') as fh:
        print('set', 'key', 'chrom', 'start', 'end', 'share_fixed', 'truth_share', sep='\t', file=fh)
        for r in p.imap_unordered(job, jobs, chunksize=8):
            res[r[0]].append(r); print(*('' if v is None else v for v in r[:5]), f'{r[5]:.4f}', 'timeout' if r[6] is None else r[6] if r[6] == '' else f'{r[6]:.4f}', sep='\t', file=fh)
    fmt = lambda x: f'recall {x[0]:.3f} precision {x[1]:.3f} (truth {x[2]}, called {x[3]}, hit the time limit {x[4]})'
    v = [(r[5], r[6]) for r in res['H1']]; print('T1 H1 CHM13 chr13-22,X,Y windows', len(v), fmt(pr(v)))
    for t, name in (('or', 'gorilla'), ('ptr', 'chimp')):
        v = [(r[5], r[6]) for r in res[t]]; print(f'T2 H2 {name} loci', len(v), fmt(pr(v)))
        lg = [(r[5], r[6]) for r in res[t] if r[4] - r[3] > 30000]; sh = [(r[5], r[6]) for r in res[t] if r[4] - r[3] <= 30000]
        print(f'T3 {name}: loci > 30 kb {len(lg)} {fmt(pr(lg))} | shorter {len(sh)} {fmt(pr(sh))}')
    rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
    lab = lambda c: 'sd_borne' if c == 'long' else 'no_unique_match' if c in ('none', 'skip_te') else 'skip' if c.startswith('skip') else 'own_diagonal'
    tot = [0, 0]
    for t in FA:
        sat = {r[1] for r in res[t] if r[5] >= T}; both = lambda r: r['a'] in sat and r['b'] in sat
        m = rd(f'fam_{t}.pairs.tsv'); src = f'fam_{t}.sdscan.pairs.tsv' if os.path.exists(f'fam_{t}.sdscan.pairs.tsv') else f'fam_{t}.sedefrows.pairs.tsv'
        o = {(r['a'], r['b']): r for r in rd(src)}
        if t == 'a1':
            to = [r for r in m if r['cls'] == 'skip_timeout']
            print(f'T4 H3 A119b timed-out pairs labelled tandem_array with the fixed window: {sum(map(both, to))}/{len(to)} = {sum(map(both, to)) / len(to):.3f}')
        ln = lambda r: 'tandem_array' if r['cls'] == 'skip_timeout' and both(r) else lab(r['cls'])          # F2, nucmer source
        lr = lambda r: 'tandem_array' if r['cls'] == 'none' and both(r) else lab(r['cls'])                  # F2, SD rows source
        ta = [r for r in m if lr(o[r['a'], r['b']]) == 'tandem_array']; bad = sum(ln(r) in ('sd_borne', 'own_diagonal') for r in ta)
        tot[0] += bad; tot[1] += len(ta)
        print(f"T5 {t}: loci in an array {len(sat)}; tandem_array pairs from SD rows {len(ta)}, of them sd_borne / own_diagonal by nucmer {bad}"
              f" ({bad / max(1, len(ta)):.3f}); label agreement rows v nucmer, all pairs {sum(ln(r) == lr(o[r['a'], r['b']]) for r in m) / len(m):.3f}")
    print(f'T5 pooled {tot[0]}/{tot[1]} = {tot[0] / max(1, tot[1]):.3f}')


if __name__ == '__main__':
    selftest() if sys.argv[1] == '--selftest' else run()
