#!/usr/bin/env python3
"""Turn FLNC reads into reads that look like another long-read type, molecule by molecule (register 1973).

    degrade.py ccs  SEED < flnc.fastq > out.fastq     5' primer + read + polyA (15-60) + 3' primer, then half the reads reverse-complemented
    degrade.py err  SEED RATE < flnc.fastq > out.fastq   uniform errors at RATE per base: 1/3 substitutions, 1/3 insertions, 1/3 deletions
    degrade.py --selftest

The read names are kept, so every arm holds the same molecules and the FLNC assembly is the answer.
shortcut: `err` is uniform, real nanopore errors cluster in homopolymers and reads are cut short at the 5' end; use real
reads before setting any threshold on it."""
import sys, random
P5, P3 = 'AAGCAGTGGTATCAACGCAGAGTACATGGG', 'GTACTCTGCGTTGATACCACTGCTT'   # the SMARTer primers of an Iso-Seq library
RC = str.maketrans('ACGTN', 'TGCAN')

def ccs(seq, rnd):
    s = P5 + seq + 'A' * rnd.randint(15, 60) + P3
    return s[::-1].translate(RC) if rnd.random() < 0.5 else s

def err(seq, rnd, rate):
    out = []
    for c in seq:
        x = rnd.random()
        if x < rate / 3: out.append(rnd.choice([b for b in 'ACGT' if b != c]))
        elif x < 2 * rate / 3: out.append(c + rnd.choice('ACGT'))
        elif x >= rate: out.append(c)
    return ''.join(out) or 'N'

def selftest():
    r = random.Random(1); s = ''.join(r.choice('ACGT') for _ in range(2000))
    c = [ccs(s, r) for _ in range(200)]
    fwd = sum(x.startswith(P5) and x.endswith(P3) and s + 'A' * 15 in x for x in c)
    assert 60 < fwd < 140 and all(s in x or s in x[::-1].translate(RC) for x in c), fwd
    e = err(s * 50, r, 0.06); assert 0.99 < len(e) / 100000 < 1.01 and e != s * 50      # insertions and deletions balance
    same = sum(a == b for a, b in zip(err(s * 50, r, 0.0), s * 50)); assert same == 100000
    print('selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    mode, rnd = sys.argv[1], random.Random(int(sys.argv[2])); rate = float(sys.argv[3]) if mode == 'err' else 0
    while True:
        h = sys.stdin.readline()
        if not h: break
        s = sys.stdin.readline().strip(); sys.stdin.readline(); sys.stdin.readline()
        s = ccs(s, rnd) if mode == 'ccs' else err(s, rnd, rate)
        sys.stdout.write(f'{h}{s}\n+\n{"I" * len(s)}\n')
