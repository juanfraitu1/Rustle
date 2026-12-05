#!/usr/bin/env python3
"""Row 2162: is a copy of one haplotype there on the other haplotype? Read from the two sequences, not from models.

usage: copy_on_other_hap.py S.fa S.copies.tsv S_TO_R.counterpart.tsv R.fa R.copies.tsv OUT_PREFIX [TARGET=EXPECTED_COPY ...]
       (--selftest)
The copy's span is aligned to R (minimap2 -cx asm5 -N 50 -p 0.3: base-level alignment, without -c the PAF holds no identity); alignments on one contig and strand are grouped into
places (gaps up to the copy's length); a place is full at >= 0.9 of the copy; identity = matches / aligned columns.
Verdict by the best full place: a SAME PLACE (overlaps the counterpart) / b NO MODEL THERE / c ANOTHER COPY / d NONE.
Scored: copies with status RIGHT (control) and the named targets (counterpart given on the command line).
"""
import sys, os, subprocess, collections

def places(hits, qlen):                                    # hits of one query: (contig, strand, ts, te, qs, qe, matches, columns)
    out = []
    for key in sorted({h[:2] for h in hits}):
        grp = []
        for h in sorted(x for x in hits if x[:2] == key):
            if grp and h[2] - grp[-1][-1][3] <= qlen: grp[-1].append(h)
            else: grp.append([h])
        for g in grp:
            iv = sorted((h[4], h[5]) for h in g); cov = 0; end = 0
            for a, b in iv: cov += max(0, b - max(a, end)); end = max(end, b)
            out.append((key[0], min(h[2] for h in g), max(h[3] for h in g), cov / qlen, sum(h[6] for h in g) / sum(h[7] for h in g)))
    return out

def verdict(pl, exp, models):                              # exp = (contig, s, e) of the counterpart; models = copies of the family on R
    full = [p for p in pl if p[3] >= 0.9]
    ov = lambda p, m: p[0] == m[0] and min(p[2], m[2]) > max(p[1], m[1])
    at = max((p for p in pl if ov(p, exp)), key=lambda p: p[3] * p[4], default=None)
    if not full: return 'd', None, at
    best = max(full, key=lambda p: p[4])
    return ('a' if ov(best, exp) else 'c' if any(ov(best, m) for m in models) else 'b'), best, at

def main(a):
    import pysam
    sfa, scop, cp, rfa, rcop, out = a[:6]; tg = dict(x.split('=') for x in a[6:])
    C = {c[1]: c for c in (l.rstrip('\n').split('\t') for l in list(open(scop))[1:])}
    R = {c[1]: c for c in (l.rstrip('\n').split('\t') for l in list(open(rcop))[1:])}
    want = {c[0]: c[3] for c in (l.rstrip('\n').split('\t') for l in list(open(cp))[1:]) if c[2] == 'RIGHT' and c[3] in R}
    ctrl = set(want); want.update(tg)
    g = pysam.FastaFile(sfa); fa = out + '.fa'
    with open(fa, 'w') as o:
        for c in want: o.write(f'>{c}\n{g.fetch(C[c][2], int(C[c][3]), int(C[c][4]))}\n')
    paf = out + '.paf'
    if not os.path.exists(paf): subprocess.run(['minimap2', '-cx', 'asm5', '-N', '50', '-p', '0.3', '-t', '64', '-o', paf + '.tmp', rfa, fa], check=True, stderr=subprocess.DEVNULL); os.rename(paf + '.tmp', paf)
    H = collections.defaultdict(list); L = {}
    for l in open(paf):
        x = l.split('\t'); L[x[0]] = int(x[1]); H[x[0]].append((x[5], x[4], int(x[7]), int(x[8]), int(x[2]), int(x[3]), int(x[9]), int(x[10])))
    n = collections.Counter(); fmt = lambda p: 'none' if p is None else f'{p[0]}:{p[1]}-{p[2]} cover {p[3]:.2f} identity {p[4]:.4f}'
    with open(out + '.tsv', 'w') as o:
        for c, e in want.items():
            exp = (R[e][2], int(R[e][3]), int(R[e][4])); fam = [(m[2], int(m[3]), int(m[4])) for m in R.values() if m[0] == C[c][0] and m[1] != e]
            v, best, at = verdict(places(H[c], L.get(c, 1)), exp, fam)
            o.write('\t'.join([c, C[c][0], e, 'control' if c in ctrl and c not in tg else 'target', v, fmt(best), fmt(at)]) + '\n')
            if c in tg: print(f'target {c} ({C[c][0]}, {C[c][2]}:{C[c][3]}-{C[c][4]}, counterpart {e} {exp[0]}:{exp[1]}-{exp[2]}): verdict {v}; best full place {fmt(best)}; at the counterpart {fmt(at)}')
            else: n[v] += 1
    print(f'C1 control copies (single counterpart): {sum(n.values())}; same place {n["a"]} ({n["a"] / max(1, sum(n.values())):.3f}, bar 0.90); no model there {n["b"]}, another copy {n["c"]}, none {n["d"]}')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        P = places([('c', '+', 0, 500, 0, 500, 490, 500), ('c', '+', 600, 1000, 500, 1000, 480, 500), ('c', '+', 90000, 91000, 0, 1000, 999, 1000), ('d', '-', 5, 300, 0, 300, 300, 300)], 1000)
        assert [(p[0], p[1], round(p[3], 2)) for p in P] == [('c', 0, 1.0), ('c', 90000, 1.0), ('d', 5, 0.3)], P
        assert verdict(P, ('c', 89000, 92000), [])[0] == 'a' and verdict(P, ('c', 0, 900), [])[0] == 'b' and verdict(P, ('c', 0, 900), [('c', 90500, 99000)])[0] == 'c' and verdict(P[2:], ('c', 0, 9), [])[0] == 'd'
        print('copy_on_other_hap selftest ok')
    elif len(sys.argv) > 6: main(sys.argv[1:])
    else: sys.exit(__doc__)
