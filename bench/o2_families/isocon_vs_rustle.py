#!/usr/bin/env python3
"""Row 2208: IsoCon's sequences against Rustle's transcripts, read for reference bias.
    minimap2 -ax splice:hq -uf --eqx GENOME ISOCON.fa | isocon_vs_rustle.py RUSTLE.gtf REFSEQ.gtf > report.txt
    isocon_vs_rustle.py --selftest"""
import sys, re, collections, statistics, gzip


def chains(gtf):
    ex = collections.defaultdict(list)
    for l in (gzip.open(gtf, 'rt') if gtf.endswith('.gz') else open(gtf)):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon': ex[(f[0], re.search(r'transcript_id "([^"]*)"', f[8]).group(1))].append((int(f[3]), int(f[4])))
    out = set()
    for (c, _), e in ex.items():
        e.sort()
        if len(e) > 1: out.add((c, tuple((a[1] + 1, b[0] - 1) for a, b in zip(e, e[1:]))))
    return out


def record(pos, cigar):
    """1-based pos + =/X cigar -> introns (1-based closed), substitutions, insertion events, deletion events, longest insertion, longest clip, aligned bases"""
    cur = pos; intr = []; x = i = d = big = clip = al = 0
    for n, op in re.findall(r'(\d+)([MIDNSH=X])', cigar):
        n = int(n)
        if op == 'N': intr.append((cur, cur + n - 1)); cur += n
        elif op in '=XM': cur += n; al += n; x += n * (op == 'X')
        elif op == 'D': cur += n; d += 1
        elif op == 'I': i += 1; big = max(big, n)
        else: clip = max(clip, n)
    return tuple(intr), x, i, d, big, clip, al


def main():
    if sys.argv[1:] == ['--selftest']:
        assert record(101, '5S10=1X9=100N20=30I5=2D5=') == (((121, 220),), 1, 1, 1, 30, 5, 50)
        print('isocon_vs_rustle selftest ok'); return
    R, A = chains(sys.argv[1]), chains(sys.argv[2]); n = collections.Counter(); per = collections.defaultdict(list); rows = []
    for l in sys.stdin:
        if l[0] == '@': continue
        f = l.split('\t', 6); flag = int(f[1])
        if flag & 2304: continue
        n['sequences'] += 1
        if flag & 4 or f[2] == '*': n['unplaced'] += 1; continue
        intr, x, i, d, big, clip, al = record(int(f[3]), f[5]); m = re.search(r'support_(\d+)', f[0]); sup = int(m.group(1)) if m else 0
        if not intr: n['single_exon'] += 1; continue
        k = (f[2], intr); per[k].append(sup); rows.append((k in R, sup, 1000 * (x + i + d) / max(1, al), x, big, clip))
    I = set(per); sh = I & R
    print('sequences', dict(n), 'multi_exon', len(rows))
    for name, S in (('shared', sh), ('isocon_only', I - R), ('rustle_only', R - I)):
        print(f'chains {name} {len(S)} refseq_exact {len(S & A)} share {len(S & A) / max(1, len(S)):.3f}')
    q = lambda v, p: sorted(v)[int(p * (len(v) - 1))] if v else float('nan')
    c = [len(per[k]) for k in sh]; print(f'sequences per shared chain: median {q(c, .5)} p90 {q(c, .9)} max {max(c)} with>=2 {sum(v > 1 for v in c) / len(c):.3f}')
    for lab, keep in (('all', lambda r: True), ('support>=5', lambda r: r[1] >= 5)):
        for name, inR in (('shared', True), ('isocon_only', False)):
            v = [r for r in rows if r[0] == inR and keep(r)]
            if not v: continue
            e = [r[2] for r in v]
            print(f'{lab} {name}: sequences {len(v)} edits/kb median {q(e, .5):.2f} p90 {q(e, .9):.2f} | identical_to_reference {sum(r[2] == 0 for r in v) / len(v):.3f} '
                  f'with_substitution {sum(r[3] > 0 for r in v) / len(v):.3f} | insertion>=20 {sum(r[4] >= 20 for r in v) / len(v):.4f} clip>=50 {sum(r[5] >= 50 for r in v) / len(v):.4f} '
                  f'either {sum(r[4] >= 20 or r[5] >= 50 for r in v) / len(v):.4f}')


if __name__ == '__main__': main()
