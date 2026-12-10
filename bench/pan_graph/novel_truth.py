#!/usr/bin/env python3
"""Row 2251: are the bases of a candidate sequence of `psv_colors.py novel` in the individual's own DNA?

    novel_truth.py reps  CANDS.tsv OUT_DIR REPS.fa [--max 20000] [--skip TEXT]
    novel_truth.py judge CANDS.tsv MAT.sam PAT.sam [--skip TEXT]
    novel_truth.py --selftest

reps: the representative reads of every candidate (cands.tsv of `novel`; up to --max candidates, in md5 order of their
names; --skip leaves out groups whose name holds TEXT, e.g. the mitochondrial contig the haplotype assemblies lack) ->
REPS.fa, to be aligned to the two haplotype assemblies (minimap2 -ax splice:hq -uf --eqx).
judge: a substitution is IN THE DNA when, for more than half of the candidate's representative reads that carry it, the
read base is a match in the read's primary alignment to either haplotype. A candidate is `dna` when all its
substitutions are, `none` when none is, `mixed` otherwise, `unjudged` when no representative aligned. Prints, per
class, the candidates and how many IsoCon's test kept; `none` again without the candidates whose substitutions are all
A>G or T>C (RNA editing looks like that and is no error)."""
import sys, re, csv, hashlib, collections
csv.field_size_limit(1 << 40)

def load(p, skip, mx=0):
    R = [r for r in csv.DictReader(open(p), delimiter='\t') if not (skip and skip in r['group'])]
    R.sort(key=lambda r: hashlib.md5((r['group'] + r['candidate']).encode()).hexdigest())
    for r in R[:mx] if mx else R:
        r['reps'] = [(x.rsplit(':', 1)[0], [int(v) for v in x.rsplit(':', 1)[1].split('|')]) for x in r['read:offsets'].split(';')]; yield r

def matched(sam, need):
    """primary records of the reads in need {read: offsets} -> {(read, offset as sequenced): matched}"""
    out = {}
    for l in open(sam):
        if l[0] == '@': continue
        f = l.split('\t', 10); fl = int(f[1])
        if f[0] not in need or fl & 0x904: continue
        ops = [(int(n), o) for n, o in re.findall(r'(\d+)([=XIDNSHM])', f[5])]; L = sum(n for n, o in ops if o in '=XISHM'); q = 0; eq = []
        for n, o in ops:
            if o == '=': eq.append((q, q + n))
            if o in '=XISHM': q += n
        for off in need[f[0]]:
            x = L - 1 - off if fl & 16 else off; out[(f[0], off)] = any(a <= x < b for a, b in eq)
    return out

def klass(row, M):
    """row of load(), M = [matched() of each haplotype] -> dna | none | mixed | unjudged"""
    inn = []
    for i in range(len(row['substitutions'].split(','))):
        v = [any(m.get((q, o[i])) for m in M) for q, o in row['reps'] if o[i] >= 0 and any((q, o[i]) in m for m in M)]
        if v: inn.append(2 * sum(v) > len(v))
    return 'unjudged' if not inn else 'dna' if all(inn) else 'none' if not any(inn) else 'mixed'

def editing(row): return all(re.match(r'\d+S[GC]b?$', t) for t in row['substitutions'].split(','))   # the read base alone is known: G or C at every site is what A>G on either strand leaves

if __name__ == '__main__':
    a = sys.argv[1:]; skip = a[a.index('--skip') + 1] if '--skip' in a else ''
    if a == ['--selftest']:
        import tempfile, os
        with tempfile.TemporaryDirectory() as d:
            open(d + '/c.tsv', 'w').write('group\tcandidate\treads\tkept\tp\tsubstitutions\tread:offsets\nG\tp:1:0\t3\t1\t0.001\t5SG,9ST\tr1:2|6;r2:2|-1\nG\tp:1:1\t3\t0\t0.5\t7SC\tr3:1\nM_mito\tp:1:0\t3\t1\tNA\t7SC\tr3:1\n')
            open(d + '/m.sam', 'w').write('r1\t0\tc\t1\t60\t2=1X3=1X3=\t*\t0\t0\tACGTACGTAC\t*\nr2\t16\tc\t1\t60\t2=1X7=\t*\t0\t0\tACGTACGTAC\t*\nr3\t0\tc\t1\t60\t1=1X8=\t*\t0\t0\tACGTACGTAC\t*\n')
            open(d + '/p.sam', 'w').write('r1\t0\tc\t1\t60\t10=\t*\t0\t0\tACGTACGTAC\t*\n')
            R = list(load(d + '/c.tsv', 'mito')); assert len(R) == 2
            need = collections.defaultdict(set)
            for r in R:
                for q, o in r['reps']: need[q] |= {x for x in o if x >= 0}
            M = [matched(d + '/m.sam', need), matched(d + '/p.sam', need)]
            assert M[0][('r1', 2)] is False and M[1][('r1', 2)] is True and M[0][('r2', 2)] is True            # r2 is reversed: offset 2 as sequenced is offset 7 of the record, a match
            k = {r['candidate']: klass(r, M) for r in R}; assert k == {'p:1:0': 'dna', 'p:1:1': 'none'}, k
            assert editing(R[0]) is False and editing(dict(substitutions='7SC,9SGb'))
        print('novel_truth selftest ok'); sys.exit()
    if a[0] == 'reps':
        import os
        mx = int(a[a.index('--max') + 1]) if '--max' in a else 20000; want = collections.defaultdict(set)
        for r in load(a[1], skip, mx):
            for q, _ in r['reps']: want[r['group']].add(q)
        with open(a[3], 'w') as w:
            for g, qs in want.items():
                q = None
                for l in open(f"{a[2]}/g/{hashlib.md5(g.encode()).hexdigest()[:2]}/{g}/reads.fa"):
                    if l[0] == '>': q = l[1:].strip()
                    elif q in qs: w.write(f'>{q}\n{l}')
        print(f'representative reads of {sum(1 for _ in load(a[1], skip, mx))} candidates in {len(want)} groups -> {a[3]}')
    elif a[0] == 'judge':
        R = list(load(a[1], skip)); need = collections.defaultdict(set)
        for r in R:
            for q, o in r['reps']: need[q] |= {x for x in o if x >= 0}
        M = [matched(a[2], need), matched(a[3], need)]; n = collections.Counter(); kept = collections.Counter()
        for r in R:
            k = klass(r, M)
            for c in (k, k + ', not editing-like') if k == 'none' and not editing(r) else (k,): n[c] += 1; kept[c] += int(r['kept'])
        print('class\tcandidates\tkept by the test\trejected\tshare rejected')
        for c in sorted(n): print(f'{c}\t{n[c]}\t{kept[c]}\t{n[c] - kept[c]}\t{(n[c] - kept[c]) / n[c]:.3f}')
        print('COUNTS ' + ' '.join(f"{c.replace(', not editing-like', '_noedit')}={n[c]} {c.replace(', not editing-like', '_noedit')}_rejected={n[c] - kept[c]}" for c in sorted(n)))
    else: sys.exit(__doc__)
