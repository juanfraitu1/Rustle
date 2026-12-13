#!/usr/bin/env python3
"""PREREG r2059 (docs/PREREG_putative_af_2026-12-02.md): is a putative new copy a parental version of the copy it sits on?
Its consensus is aligned (splice:hq, --cs) to that copy's CHM13 span (+-5 kb); at each SNV (depth >= 8 in the individual's
DNA) the share of DNA reads carrying the consensus base is taken. A parental version shows ~0.5 (het) or ~1 (hom), a base
the individual lacks ~0, a real extra copy collapsed onto this copy a minority (<= 1/3). KEEP iff 0.05 <= median < 0.35;
no usable site -> kept (the rule abstains). Truth: row 2058 (family has an extra copy in HG002 mat or pat).

  putative_af.py score PUTATIVE.tsv PUTATIVE.fa COPIES.tsv GENOME.fa DNA.bam R2058_RESULT WORKDIR
  putative_af.py --selftest"""
import sys, os, re, subprocess, statistics, collections
FLANK, MINDP, LO, HI = 5000, 8, 0.05, 0.35

def snvs(cs, tstart):
    """--cs string -> [(target offset, ref base, alt base)] for substitutions"""
    out = []; t = tstart
    for op, x in re.findall(r'([:*+\-~])([0-9a-z]+(?:[0-9]+[a-z]+)?)', cs):
        if op == ':': t += int(x)
        elif op == '*': out.append((t, x[0].upper(), x[1].upper())); t += 1
        elif op == '-': t += len(x)
        elif op == '~': t += int(re.match(r'[a-z]{2}(\d+)', x).group(1))
    return out

def keep(afs):
    if not afs: return True, float('nan')
    m = statistics.median(afs); return LO <= m < HI, m

def score(put_tsv, put_fa, copies, genome, dna, r58, work):
    import pysam
    os.makedirs(work, exist_ok=True)
    G = pysam.FastaFile(genome); B = pysam.AlignmentFile(dna)
    C = {f[2]: (f[3], int(f[4]), int(f[5])) for f in (l.rstrip('\n').split('\t') for l in list(open(copies))[1:])}
    S = {}; name = None
    for l in open(put_fa):
        if l.startswith('>'): name = l[1:].split()[0]; S[name] = []
        else: S[name].append(l.strip())
    X = {f[0]: int(f[5]) for f in (l.rstrip('\n').split('\t') for l in open(r58) if not l.startswith(('#', 'family')))}
    K = collections.Counter()
    print('candidate\tfamily\tcopy\tsites\tmedian_af\tkeep\tfamily_extra')
    for l in list(open(put_tsv))[1:]:
        f = l.rstrip('\n').split('\t'); fam, cand, cp = f[0], f[1], f[2]
        c, s, e = C[cp]; s0 = max(0, s - FLANK)
        open(f'{work}/t.fa', 'w').write(f'>t\n{G.fetch(c, s0, e + FLANK)}\n')
        open(f'{work}/q.fa', 'w').write(f'>q\n{"".join(S[cand])}\n')
        paf = subprocess.run(['minimap2', '-cx', 'splice:hq', '--cs', '-t', '4', f'{work}/t.fa', f'{work}/q.fa'], capture_output=True, text=True).stdout
        sites = []
        for p in paf.splitlines():
            g = p.split('\t')
            if 'tp:A:P' not in g: continue
            cs = next(x[5:] for x in g if x.startswith('cs:Z:'))
            for off, ref, alt in snvs(cs, int(g[7])):
                pos = s0 + off
                cov = B.count_coverage(c, pos, pos + 1, quality_threshold=0, read_callback='all')
                cnt = dict(zip('ACGT', (int(x[0]) for x in cov))); dp = sum(cnt.values())
                if dp >= MINDP: sites.append(cnt[alt] / dp)
        k, m = keep(sites); x = X.get(fam, 0)
        print(cand, fam, cp, len(sites), f'{m:.3f}', int(k), x, sep='\t')
        K[('extra' if x else 'no-extra', 'kept' if k else 'dropped')] += 1
    for k, v in sorted(K.items()): print(f'# {k[0]} {k[1]}\t{v}')
    ne = K[('no-extra', 'kept')] + K[('no-extra', 'dropped')]; ex = K[('extra', 'kept')] + K[('extra', 'dropped')]
    drop = K[('no-extra', 'dropped')] / max(1, ne); kp = K[('extra', 'kept')]
    print(f'# A1 drop {drop:.3f} of {ne} in no-extra families (bar 0.80); keep {kp} of {ex} in extra families (bar >= 3 of 5) -> '
          + ('HOLDS' if drop >= 0.80 and kp >= 3 else 'FAILS'))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert snvs(':10*ag:5-cc:3*tc', 100) == [(110, 'A', 'G'), (121, 'T', 'C')]
        assert snvs(':2~gt100ag:3*ca', 0) == [(105, 'C', 'A')]
        assert keep([0.3, 0.2, 0.25])[0] and not keep([0.5, 0.45, 0.6])[0] and not keep([0.0, 0.01])[0] and keep([])[0]
        print('selftest ok')
    else: score(*a[1:8])
