#!/usr/bin/env python3
"""Where does `utilities sd-scan` lose SEDEF's SDs? Pair-aware bp recall of a SEDEF table through each sd-scan stage table
(PREFIX.sd.{candidates,blocks,pairs,segments}.tsv; pairs also restricted to status ok), split by SEDEF identity, length,
strand and intra / inter chromosome.

A SEDEF pair (A, B) is covered at a base of A when a stage record links an interval over that base to an interval that
overlaps B (either orientation). Recall = covered A bases / A bases, over both sides of every pair. SEDEF's identity is
fracMatch: column 21 or 22, told from the first row as tools/sdcore.py does.

Usage: stage_recall.py SEDEF.bed SDSCAN_PREFIX [--min-id 0.90] [--min-len 1000] > report.tsv
"""
import argparse, bisect, os, sys
from collections import defaultdict


def load_stage(path, ok_only=False):
    """(chr_a, chr_b) -> sorted [(start_a, end_a, start_b, end_b)], both orientations. The pairs stage also reads the masked
    pass's kept pairs (PREFIX.sd.masked.pairs.tsv, sd-scan v6) when they are there."""
    by = defaultdict(list)
    extra = path.replace('.sd.pairs.tsv', '.sd.masked.pairs.tsv') if path.endswith('.sd.pairs.tsv') else None
    for p in [path] + ([extra] if extra and os.path.exists(extra) else []):
        with open(p) as fh:
            for l in fh:
                if l.startswith('#'):
                    continue
                f = l.rstrip('\n').split('\t')
                if ok_only and f[-1] != 'ok':
                    continue
                ca, sa, ea, cb, sb, eb = f[0], int(f[1]), int(f[2]), f[3], int(f[4]), int(f[5])
                by[(ca, cb)].append((sa, ea, sb, eb))
                by[(cb, ca)].append((sb, eb, sa, ea))
    idx = {}
    for k, v in by.items():
        v.sort()
        idx[k] = (v, [x[0] for x in v], max(x[1] - x[0] for x in v))
    return idx


def covered(idx, ca, sa, ea, cb, sb, eb):
    """Bases of [sa, ea) on ca linked by a record to something overlapping [sb, eb) on cb."""
    hit = idx.get((ca, cb))
    if not hit:
        return 0
    v, starts, maxlen = hit
    lo, hi = bisect.bisect_left(starts, sa - maxlen), bisect.bisect_left(starts, ea)
    iv = sorted((max(x[0], sa), min(x[1], ea)) for x in v[lo:hi] if x[1] > sa and x[0] < ea and x[3] > sb and x[2] < eb)
    tot, cs, ce = 0, None, None
    for s, e in iv:
        if cs is None or s > ce:
            tot += (ce - cs) if cs is not None else 0
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + ((ce - cs) if cs is not None else 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('sedef'); ap.add_argument('prefix')
    ap.add_argument('--min-id', type=float, default=0.90); ap.add_argument('--min-len', type=int, default=1000)
    a = ap.parse_args()
    rows, col = [], None
    with open(a.sedef) as fh:
        for l in fh:
            if l.startswith('#'):
                continue
            f = l.rstrip('\n').split('\t')
            if col is None:
                col = 20 if '.' in f[20] else 21
            ident = float(f[col])
            ca, sa, ea, cb, sb, eb = f[0], int(f[1]), int(f[2]), f[3], int(f[4]), int(f[5])
            if ident < a.min_id or min(ea - sa, eb - sb) < a.min_len:
                continue
            rows.append((ca, sa, ea, cb, sb, eb, f[9] if len(f) > 9 else '+', ident))
    print(f'# {len(rows)} SEDEF pairs >= {a.min_id} identity, >= {a.min_len} bp (identity column {col + 1})', file=sys.stderr)

    def bins(r):
        ca, sa, ea, cb, sb, eb, strand, ident = r
        ln = max(ea - sa, eb - sb)
        return {'all': 'all',
                'identity': '0.90-0.95' if ident < 0.95 else '0.95-0.98' if ident < 0.98 else '0.98-0.99' if ident < 0.99 else '>=0.99',
                'length': '1-5kb' if ln < 5000 else '5-20kb' if ln < 20000 else '20-100kb' if ln < 100000 else '>=100kb',
                'strand': 'same' if strand == '+' else 'opposite',
                'chroms': 'intra' if ca == cb else 'inter'}

    stages = [('candidates', False), ('blocks', False), ('pairs', False), ('pairs_ok', True), ('segments', False)]
    acc = defaultdict(lambda: [0, 0])  # (stage, split, bin) -> [covered, total]
    for name, ok in stages:
        p = f'{a.prefix}.sd.{"pairs" if name == "pairs_ok" else name}.tsv'
        if not os.path.exists(p):
            print(f'# no {p}', file=sys.stderr)
            continue
        idx = load_stage(p, ok)
        for r in rows:
            ca, sa, ea, cb, sb, eb = r[:6]
            c = covered(idx, ca, sa, ea, cb, sb, eb) + covered(idx, cb, sb, eb, ca, sa, ea)
            t = (ea - sa) + (eb - sb)
            for split, b in bins(r).items():
                x = acc[(name, split, b)]
                x[0] += c
                x[1] += t
        print(f'# {name} done', file=sys.stderr)
    print('stage\tsplit\tbin\tcovered_bp\ttotal_bp\trecall')
    for (st, sp, b), (c, t) in sorted(acc.items(), key=lambda kv: ([s for s, _ in stages].index(kv[0][0]), kv[0][1], kv[0][2])):
        print(f'{st}\t{sp}\t{b}\t{c}\t{t}\t{c / t:.4f}')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        idx = {('c1', 'c2'): ([(0, 50, 100, 150), (40, 120, 900, 950)], [0, 40], 80)}
        assert covered(idx, 'c1', 0, 100, 'c2', 100, 200) == 50  # only the first record links to B
        print('stage_recall selftest ok')
    else:
        main()
