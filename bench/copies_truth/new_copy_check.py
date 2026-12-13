#!/usr/bin/env python3
"""PREREG r2050 (docs/PREREG_new_copy_check_2026-12-01.md), test E: row 1823's clear-lead molecules that copy_phasing sent to a
NEW copy: is their sequence the individual's own (an allele / copy difference HG002 carries) or read error?

  new_copy_check.py TRUTH.tsv TIE_SPLIT.tsv RUN.copies.tsv MAT.mmi PAT.mmi OUT.tsv SEL.bam [SEL.bam ...]
Population: truth kind 'one' (origin decided), clear lead on ms (not near-tied), records in the given BAMs.
NEW = copy_phasing assigned new:N; CONTROL = the same families' other such molecules (ABSTAIN or a reference copy).
Per molecule: CHM13 primary NM against the best NM on HG002 mat / pat (splice:hq --eqx). own = hap NM <= CHM13 NM - 2
(the read carries >= 2 differences the individual's genome has); same = within 1; worse = hap NM higher."""
import sys, os, subprocess, collections
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'famwise_eval'))

def verdict(chm, hap):
    if hap is None: return 'no hap hit'
    return 'own' if hap <= chm - 2 else 'worse' if hap > chm + 1 else 'same'

def main(truth, tie, copies, mat, pat, out, *bams):
    import pysam, records as R
    T = R.load_truth(truth, tie); A = {}; fam = {}
    for l in list(open(copies))[1:]:
        f = l.rstrip('\n').split('\t'); A[f[1]] = f[2]; fam[f[1]] = f[0]
    recs = {}; seq = {}; nm = {}
    for b in bams:
        recs.update(R.load_records(b))
        for r in pysam.AlignmentFile(b, check_sq=False).fetch(until_eof=True):
            if not r.is_unmapped and not r.is_secondary and not r.is_supplementary and r.query_sequence:
                seq[r.query_name] = r.query_sequence; nm[r.query_name] = r.get_tag('NM')
    newfam = {fam[q] for q, a in A.items() if a.startswith('new:')}
    G = {}
    for q, a in A.items():
        t = T.get(q)
        if t is None or t.kind != 'one' or q not in recs or q not in seq or R.near_tied(recs[q], 'ms'): continue
        if a.startswith('new:'): G[q] = 'NEW'
        elif fam[q] in newfam: G[q] = 'CONTROL'
    tmp = os.environ.get('TMPDIR', '.'); fa = f'{tmp}/e.fa'
    with open(fa, 'w') as w:
        for q in G: w.write(f'>{q}\n{seq[q]}\n')
    best = {}
    for mmi in (mat, pat):
        p = subprocess.Popen(['minimap2', '-a', '-x', 'splice:hq', '-uf', '--eqx', '-N', '5', '-t', os.environ.get('NT_THREADS', '16'), mmi, fa],
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        for l in p.stdout:
            if l[0] == '@': continue
            f = l.split('\t'); fl = int(f[1])
            if fl & 4 or fl & 0x800: continue
            v = next(int(t[5:]) for t in f[11:] if t.startswith('NM:i:'))
            if f[0] not in best or v < best[f[0]]: best[f[0]] = v
        assert p.wait() == 0
    K = collections.defaultdict(collections.Counter); per = collections.defaultdict(collections.Counter)
    with open(out, 'w') as w:
        w.write('read\tgroup\tfamily\tassigned\tchm13_nm\thap_nm\tverdict\n')
        for q, g in G.items():
            v = verdict(nm[q], best.get(q)); K[g][v] += 1; K[g]['n'] += 1
            if g == 'NEW': per[A[q]][v] += 1
            w.write(f'{q}\t{g}\t{fam[q]}\t{A[q]}\t{nm[q]}\t{best.get(q, "NA")}\t{v}\n')
    for g in ('NEW', 'CONTROL'):
        n = K[g]['n']; print(g, n, *[f'{k} {K[g][k]} ({K[g][k] / max(1, n):.3f})' for k in ('own', 'same', 'worse', 'no hap hit')], sep='\t')
    c = sum(1 for v in per.values() if v['own'] > sum(v.values()) / 2)
    print(f'new-copy clusters with molecules here {len(per)}; mostly own {c}')
    a = K['NEW']['own'] / max(1, K['NEW']['n']); b = K['CONTROL']['own'] / max(1, K['CONTROL']['n'])
    print(f'E1 own share NEW {a:.3f} vs CONTROL {b:.3f} -> {"HOLDS" if a >= 0.5 and a >= 2 * b else "FAILS"}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert verdict(10, 8) == 'own' and verdict(10, 9) == 'same' and verdict(10, 12) == 'worse' and verdict(3, None) == 'no hap hit'
        print('selftest ok')
    else: main(*sys.argv[1:])
