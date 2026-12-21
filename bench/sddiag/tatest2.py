#!/usr/bin/env python3
"""PREREG Amendment 6, truth fixed in Amendment 7: the tandem-array detector against a truth of >= 3 ADJACENT copies at one repeat distance.
usage: tatest2.py --selftest | tatest2.py gate | tatest2.py run      (run refuses to start unless gate.ok exists)"""
import sys, os, csv, gzip, bisect, random, subprocess, tempfile, collections
import numpy as np
import satkind as S, sddiag as D
W, T, TRUTH_MIN, LIMIT = 12000, 0.23, 0.25, 60
H = '/storage/group/kdm16/default/jxi21/fritz/data/chm13/chm13v2.0.fa'
CS = '/storage/group/kdm16/default/jxi21/fritz/data/denovo_eval/chm13v2.0_censat_v2.1.satellite_only.bed'


def tandem_share(seq):
    """Share of bases in runs of >= 3 adjacent copies at one offset; None on the time limit."""
    with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as d:
        open(f'{d}/a.fa', 'w').write(f'>a\n{seq}\n')
        try:
            subprocess.run([f'{D.MUM}/nucmer', '--maxmatch', '--nosimplify', '-l', '15', '-c', '40', '-t', '1', '-p', f'{d}/o', f'{d}/a.fa', f'{d}/a.fa'],
                           check=True, capture_output=True, timeout=LIMIT)
        except subprocess.TimeoutExpired:
            return None
        out = subprocess.run([f'{D.MUM}/show-coords', '-T', '-H', f'{d}/o.delta'], check=True, capture_output=True, text=True).stdout
    iv = []
    for l in out.splitlines():
        a1, a2, b1, b2 = (int(x) for x in l.split('\t')[:4])
        if b1 > b2: continue
        so, eo = b1 - a1, b2 - a2                 # Amendment 7: the window on itself can start shifted and end at offset 0
        if abs(so) <= 10 or abs(eo) <= 10 or abs(eo - so) > max(10, 0.05 * abs(so)): continue
        iv += [(so, a1 - 1, a2), (-so, b1 - 1, b2)]
    iv.sort(); cov = np.zeros(len(seq), bool)

    def bank(group):                              # one offset: join stretches < 20 bp apart, keep runs >= 2 d
        off = group[0][0]; d = abs(off); cur = None
        for _, s, e in sorted(group, key=lambda x: x[1]) + [(0, 10 ** 12, 10 ** 12)]:
            if cur and s - cur[1] < 20: cur[1] = max(cur[1], e); continue
            if cur and cur[1] - cur[0] >= 2 * d: cov[max(0, cur[0] + min(0, off)):cur[1] + max(0, off)] = True
            cur = [s, e]
    g = []
    for x in iv:
        if g and x[0] - g[-1][0] > 10: bank(g); g = []
        g.append(x)
    if g: bank(g)
    return float(cov.mean())


def selftest():
    rng = random.Random(3); rs = lambda k: ''.join(rng.choice('ACGT') for _ in range(k))
    mut = lambda s, p: ''.join(c if rng.random() > p else rng.choice('ACGT') for c in s)
    u = rs(171); arr = lambda p, n=70: ''.join(mut(u, p) for _ in range(n))
    assert tandem_share(rs(W)) < 0.02
    assert tandem_share(arr(0.02)) >= TRUTH_MIN and tandem_share(arr(0.15)) >= TRUTH_MIN
    x = rs(6000); assert tandem_share(x + mut(x, 0.02)) < 0.02
    assert tandem_share(rs(4000) + arr(0.02, 12) + rs(5948)) < TRUTH_MIN
    el = rs(300); parts = [mut(el, 0.10) for _ in range(12)]; gaps = [rng.randrange(300, 1100) for _ in range(12)]
    scat = ''.join(rs(g) + p for g, p in zip(gaps, parts)); scat = (scat + rs(W))[:W]
    assert tandem_share(scat) < 0.02, tandem_share(scat)                       # scattered copies of one element: not an array
    trip = rs(1000) + ''.join(mut(el, 0.10) for _ in range(3)) + ''.join(rs(g) + p for g, p in zip(gaps[:6], parts[:6])); trip = (trip + rs(W))[:W]
    assert tandem_share(trip) < TRUTH_MIN, tandem_share(trip)                  # three head to tail + scattered: not an array (registered case)
    # exactly three diverged copies give a run a few bases short of 2 d and count as nothing; four do count
    four = rs(1000) + ''.join(mut(el, 0.10) for _ in range(4)) + rs(W - 2200); assert 0.05 < tandem_share(four) < TRUTH_MIN, tandem_share(four)
    import pysam                                   # Amendment 7: the real window that leaked 11,976 bp at offset 23
    assert tandem_share(pysam.FastaFile(H).fetch('chr20', 2940789, 2940789 + W)) < TRUTH_MIN
    print('selftest ok')


def seen():
    return [r for r in csv.DictReader(open('tatest.windows.tsv'), delimiter='\t') if r['set'] == 'H1']


def gate():
    import pysam, multiprocessing as mp
    rows = [r for r in seen() if r['truth_share'] not in ('', 'timeout')]
    by = collections.defaultdict(list)
    for r in rows: by[r['chrom']].append((int(r['start']), int(r['end']), r['key']))
    for v in by.values(): v.sort()
    st = {c: [x[0] for x in v] for c, v in by.items()}; cnt = collections.defaultdict(collections.Counter)
    for l in gzip.open('../genomes/rmsk/hs1.repeatMasker.out.gz', 'rt'):
        f = l.split()
        if len(f) < 11 or f[4] not in by: continue
        a, b = int(f[5]), int(f[6]); v = by[f[4]]; i = bisect.bisect_left(st[f[4]], a - W)
        while i < len(v) and v[i][0] < b:
            o = min(v[i][1], b) - max(v[i][0], a)
            if o > 0: cnt[v[i][2]][f[10]] += o
            i += 1
    sat = S.load_bed(CS, keep=lambda f: not f[3].startswith('rDNA'))
    insat = lambda r: S.frac(sat, r['chrom'], int(r['start']), int(r['end'])) >= 0.5
    te, sa = [], [r for r in rows if insat(r)]
    for r in rows:                                # the 97: old truth yes, detector no, not in the file, Alu >= 25 % or (no satellite / simple >= 25 % and L1 >= 25 %)
        if not (float(r['truth_share']) >= 0.25 and float(r['share_fixed']) < T) or insat(r): continue
        c = cnt[r['key']]; alu = c['SINE/Alu'] / W; ss = sum(v for k, v in c.items() if k.startswith('Satellite') or k in ('Simple_repeat', 'Low_complexity')) / W
        if alu >= 0.25 or (ss < 0.25 and c['LINE/L1'] / W >= 0.25): te.append(r)
    fa = pysam.FastaFile(H); seqs = [fa.fetch(r['chrom'], int(r['start']), int(r['end'])) for r in te + sa]
    with mp.Pool(int(os.environ.get('SLURM_CPUS_PER_TASK', 8))) as p: res = p.map(tandem_share, seqs, chunksize=4)
    a = [x for x in res[:len(te)] if x is not None]; b = [x for x in res[len(te):] if x is not None]
    fa_, fb = sum(x >= TRUTH_MIN for x in a) / len(a), sum(x >= TRUTH_MIN for x in b) / len(b)
    print(f'gate: TE-rich windows called by the new truth {sum(x >= TRUTH_MIN for x in a)}/{len(a)} = {fa_:.3f} (bar <= 0.08; expected 97 windows, found {len(te)})')
    print(f'gate: satellite-file windows called {sum(x >= TRUTH_MIN for x in b)}/{len(b)} = {fb:.3f} (bar >= 0.90; expected 246, found {len(sa)}); time limit {res.count(None)}')
    ok = fa_ <= 0.08 and fb >= 0.90
    print('GATE', 'PASSES' if ok else 'FAILS: stop, no held-out window is scored')
    if ok: open('gate.ok', 'w').write('ok\n')
    return ok


def job(x):
    import pysam
    name, path, c, s = x
    if job.__dict__.get('pid') != (os.getpid(), path):
        job.pid, job.fa = (os.getpid(), path), pysam.FastaFile(path)
    seq = job.fa.fetch(c, s, s + W)
    return name, c, s, S.share(seq), tandem_share(seq)


def run():
    import pysam, multiprocessing as mp
    assert os.path.exists('gate.ok'), 'run the gate first'
    old = collections.defaultdict(list)
    for r in seen(): old[r['chrom']].append(int(r['start']))
    jobs = []
    for name, path in (('chm13', H), ('gorilla', '../genomes/GGO/GGO.fa'), ('chimp', '../genomes/PTR/PTR.fa')):
        fa = pysam.FastaFile(path); rng = random.Random(2)
        chroms = [f'chr{i}' for i in range(13, 23)] + ['chrX', 'chrY'] if name == 'chm13' else [c for c in fa.references if fa.get_reference_length(c) >= 1_000_000]
        Ls = [fa.get_reference_length(c) for c in chroms]; n = 0
        while n < 2000:
            c = rng.choices(chroms, Ls)[0]; s = rng.randrange(0, fa.get_reference_length(c) - W)
            if name == 'chm13' and any(abs(s - o) < W for o in old[c]): continue
            if fa.fetch(c, s, s + W).upper().count('N') > 0.1 * W: continue
            jobs.append((name, path, c, s)); n += 1
    res = collections.defaultdict(list)
    with mp.Pool(int(os.environ.get('SLURM_CPUS_PER_TASK', 8))) as p, open('tatest2.windows.tsv', 'w') as fh:
        print('set', 'chrom', 'start', 'share_fixed', 'truth_share', sep='\t', file=fh)
        for r in p.imap_unordered(job, jobs, chunksize=8):
            res[r[0]].append(r); print(r[0], r[1], r[2], f'{r[3]:.4f}', 'timeout' if r[4] is None else f'{r[4]:.4f}', sep='\t', file=fh)
    for name, bar, tag in (('chm13', 0.85, 'R1'), ('gorilla', 0.80, 'R2'), ('chimp', 0.80, 'R3')):
        v = res[name]; ok = [(a, b) for _, _, _, a, b in v if b is not None]; to = len(v) - len(ok)
        tp = sum(a >= T and b >= TRUTH_MIN for a, b in ok); t = sum(b >= TRUTH_MIN for _, b in ok); p = sum(a >= T for a, _ in ok)
        rec, pre = tp / max(1, t), tp / max(1, p); void = to > 0.05 * len(v) or t < 30
        print(f"{tag} {name}: windows {len(v)}, truth {t}, called {p}, both {tp}, time limit {to}: recall {rec:.3f} precision {pre:.3f} (bar {bar}) ->",
              'VOID' if void else 'HOLDS' if rec >= bar and pre >= bar else 'FAILS')


if __name__ == '__main__':
    {'--selftest': selftest, 'gate': gate, 'run': run}[sys.argv[1]]()
