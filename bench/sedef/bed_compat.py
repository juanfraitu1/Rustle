#!/usr/bin/env python3
"""sd-scan v4's PREFIX.sd.bed read the way the pipeline reads a SEDEF final.bed (SDSCAN4, 2026-12-15).

    bed_compat.py GENOME.fa BED [N]

For N rows (every row when N is absent; else an even sample): 34 columns, the CIGAR column `tools/sdcore.py` detects
(33), fracMatch where it looks for it (21), `bench/denovo_eval/sdfit.aligned_blocks` spans the row's intervals, and the
genome bases it pairs (B reverse-complemented on '-') match exactly matchB (column 17) times. Run it on SEDEF's own
final.bed as the control. Prints the counts; exit 1 on any failing row."""
import os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'denovo_eval'))
from sdfit import aligned_blocks  # noqa: E402

CIGAR = re.compile(r'(\d+[MID=X])+$')
COMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')


def read_fasta(path, names):
    seqs, name, buf = {}, None, []
    for ln in open(path):
        if ln.startswith('>'):
            if name in names: seqs[name] = ''.join(buf)
            name, buf = ln[1:].split()[0], []
        elif name in names:
            buf.append(ln.strip())
    if name in names: seqs[name] = ''.join(buf)
    return seqs


def check(row, seqs):
    f = row.rstrip('\n').split('\t')
    if len(f) != 34: return 'columns'
    if not CIGAR.match(f[32]) or '.' not in f[20] and f[20] not in ('0', '1'): return 'cigar/fracMatch column'
    s1, e1, s2, e2 = int(f[1]), int(f[2]), int(f[4]), int(f[5]); minus = f[8] != f[9]
    blocks = aligned_blocks(s1, e1, s2, e2, minus, f[32], 'D')
    if blocks is None: return 'span'
    a, b, mat = seqs[f[0]], seqs[f[3]], 0
    for a0, a1, b0 in blocks:
        n = a1 - a0
        x = a[a0:a1].upper()
        y = b[b0 - n + 1:b0 + 1][::-1].translate(COMP).upper() if minus else b[b0:b0 + n].upper()
        mat += sum(p == q for p, q in zip(x, y))
    return None if mat == int(f[16]) else f'matchB {f[16]} but the CIGAR pairs {mat} equal bases'


def main():
    fa, bed = sys.argv[1], sys.argv[2]
    rows = [l for l in open(bed) if l.strip() and not l.startswith('#')]
    if len(sys.argv) > 3: rows = rows[::max(1, len(rows) // int(sys.argv[3]))]
    names = {x for r in rows for x in (r.split('\t')[0], r.split('\t')[3])}
    seqs = read_fasta(fa, names)
    bad = [(r[:80], e) for r, e in ((r, check(r, seqs)) for r in rows) if e]
    print(f'{bed}: {len(rows)} rows checked, {len(bad)} failing')
    for r, e in bad[:10]: print('  ', e, '|', r)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
