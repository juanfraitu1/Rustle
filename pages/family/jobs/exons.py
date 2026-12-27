#!/usr/bin/env python3
"""exons.py : exons that match between two transcripts, exon against exon (row 2646; used by 3_loci.py and by the test of the rule).
A whole-transcript alignment stops at the first exon that one of the two lacks, so later or earlier matching exons are missed.
match(a, b): a, b = exon sequences 5' to 3'. Returns (matched of a, matched of b, blocks): an exon is matched when half of its own bases are
covered; block = (exon of a, from, to, exon of b, from, to, identical, columns), same order along both transcripts."""
import re, parasail
MAT = parasail.matrix_create('ACGT', 1, -2); IDN, MINB, SLACK = .8, 20, 10
def local(x, y):
    if parasail.sw_striped_16(x, y, 3, 1, MAT).score < 8: return None   # 20 columns at 80 % identity score 8
    r = parasail.sw_trace_striped_32(x, y, 3, 1, MAT); c = r.cigar; q, p = c.beg_query, c.beg_ref; ops = re.findall(r'(\d+)([=XIDM])', c.decode.decode())
    if ops[0][1] in 'ID': k = int(ops[0][0]); q += k * (ops[0][1] == 'I'); p += k * (ops[0][1] == 'D'); ops = ops[1:]   # parasail writes the bases before a local alignment as a gap
    n = sum(int(k) for k, _ in ops); same = sum(int(k) for k, o in ops if o == '=')
    if n < MINB or same < IDN * n: return None
    return q, r.end_query + 1, p, r.end_ref + 1, same, n
def half(L, iv):   # exons of lengths L with half of their bases in the intervals [(exon, from, to)]
    s = [set() for _ in L]
    for i, a, b in iv: s[i] |= set(range(a, b))
    return [2 * len(z) >= n for z, n in zip(s, L)]
def match(a, b):
    oa, ob = [0], [0]
    for x in a: oa.append(oa[-1] + len(x))
    for y in b: ob.append(ob[-1] + len(y))
    H = sorted((oa[i] + h[0], oa[i] + h[1], ob[j] + h[2], ob[j] + h[3], h[4], i, j, h) for i, x in enumerate(a) for j, y in enumerate(b) for h in [local(x, y)] if h)
    best = []   # best chain that ends at each hit, by identical bases
    for k, z in enumerate(H):
        p = max((m for m in range(k) if H[m][1] <= z[0] + SLACK and H[m][3] <= z[2] + SLACK), key=lambda m: best[m][0], default=None)
        best.append((z[4] + (best[p][0] if p is not None else 0), p))
    k = max(range(len(H)), key=lambda m: best[m][0], default=None); out = []
    while k is not None: i, j, h = H[k][5:]; out.append((i, h[0], h[1], j, h[2], h[3], h[4], h[5])); k = best[k][1]
    out.reverse()
    return half([len(x) for x in a], [o[:3] for o in out]), half([len(y) for y in b], [o[3:6] for o in out]), out
if __name__ == '__main__':   # an exon left out and one of its own: the others still match
    import random
    random.seed(1); R = lambda n: ''.join(random.choices('ACGT', k=n)); mut = lambda s: ''.join(random.choice('ACGT') if random.random() < .08 else c for c in s)
    A = [R(200), R(63), R(81), R(114), R(150), R(900)]; B = [mut(A[0]), mut(A[1]), R(200), mut(A[4]), mut(A[5]) + R(300)]
    u, v, _ = match(A, B); assert u == [True, True, False, False, True, True] and v == [True, True, False, True, True], (u, v)
    u, v, _ = match(A, [A[4], A[0]]); assert sum(u) == 1   # order matters
    x = R(120); assert match([x], [R(80) + x])[2][0][:6] == (0, 0, 120, 0, 80, 200)   # a match that starts inside the other exon
    print('ok')
