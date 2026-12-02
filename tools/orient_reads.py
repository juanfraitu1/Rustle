#!/usr/bin/env python3
"""Put long reads in transcript orientation by their polyA tail and cut the tail off (driver: stage `map`, register 1973).

    orient_reads.py < reads.fastq > oriented.fastq        counts on stderr
    orient_reads.py --selftest

For reads that are not FLNC (CCS reads before `isoseq refine`, nanopore cDNA). A read with a polyA run within the last
200 bases is cut at the run (the tail and what follows it, a primer or adapter, go). A read with a polyT run within the
first 200 bases is the reversed molecule: it is reverse-complemented, then cut the same way. A read with neither, or
with both at similar length, passes unchanged. The stage aligns without `-uf`, so a spliced read gets its strand from
the splice sites either way; this step is what places the UNSPLICED reads, which have no other strand evidence.
A run = stretches of >= 6 A with single other bases between them, >= 15 A in all (tolerates read errors).
shortcut: the 5' primer is not removed (no primer sequence is known here; the aligner soft-clips it). Use isoseq refine
or pychopper when the library's primers are known."""
import sys, re
RUN = re.compile(r'(?:A{6,}[^A]?)+')
RC = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
WINDOW, MIN_A = 200, 15

def tail(seq):
    """-> (start of the last polyA run in the last WINDOW bases, its A count), or (None, 0)."""
    off = max(0, len(seq) - WINDOW); best = (None, 0)
    for m in RUN.finditer(seq, off):
        n = m.group().count('A')
        if n >= MIN_A: best = (m.start(), n)
    s, n = best
    while s:                                                    # a tail longer than the window, or broken by a read error: follow it leftwards
        j = s
        while j and s - j < 2 and seq[j - 1] != 'A': j -= 1     # up to two other bases inside the tail
        k = j
        while k and seq[k - 1] == 'A': k -= 1
        if j - k < 6: break
        n += j - k; s = k
    return s, n

def orient(seq, qual):
    """-> (sequence, qualities, 'forward' | 'reversed' | 'none' | 'both')."""
    up = seq.upper(); rc = up[::-1].translate(RC)
    f, fn = tail(up); r, rn = tail(rc)
    if fn and rn and abs(fn - rn) < 5: return seq, qual, 'both'
    if fn > rn: return seq[:f], qual[:f], 'forward'
    if rn: return rc[:r], qual[::-1][:r], 'reversed'
    return seq, qual, 'none'

def selftest():
    import random
    rnd = random.Random(3); body = ''.join(rnd.choice('ACGT') for _ in range(900)); primer = 'GTACTCTGCGTTGATACCACTGCTT'
    raw = 'AAGCAGTGGTATCAACGCAGAGTACATGGG' + body + 'A' * 30 + primer; q = ''.join(chr(33 + i % 40) for i in range(len(raw)))
    s, ql, k = orient(raw, q); assert k == 'forward' and s.endswith(body) and len(ql) == len(s) and ql == q[:len(s)], k
    s2, q2, k2 = orient(raw[::-1].translate(RC), q[::-1]); assert (s2, q2, k2) == (s, ql, 'reversed'), k2      # the reversed molecule gives the same read
    noisy = 'AAAAAAAGAAAAAAACAAAAAAATAAAAAA'; assert orient(body + noisy + primer, 'I' * (900 + 30 + 25))[0] == body  # errors in the tail
    assert orient(body, 'I' * 900)[2] == 'none' and orient('T' * 20 + body + 'A' * 20, 'I' * 940)[2] == 'both'
    inner = body[:400] + 'A' * 25 + body[400:]; assert orient(inner, 'I' * len(inner))[2] == 'none'           # a run far from the end is not a tail
    long = body + 'A' * 150 + 'GC' + 'A' * 150 + primer; assert orient(long, 'I' * len(long))[0] == body        # a tail longer than the window
    print('selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit(0)
    import collections
    n = collections.Counter(); out = sys.stdout; rd = sys.stdin.readline
    while True:
        h = rd()
        if not h: break
        s = rd().rstrip('\n'); rd(); q = rd().rstrip('\n')
        s, q, k = orient(s, q); n[k] += 1
        if not s: s, q = 'N', '!'
        out.write(f'{h}{s}\n+\n{q}\n')
    t = sum(n.values())
    print(f"[orient_reads] {t} reads: tail cut, kept as read {n['forward']}; tail cut, reverse-complemented {n['reversed']}; no tail found {n['none']}; tail at both ends, left alone {n['both']}", file=sys.stderr)
