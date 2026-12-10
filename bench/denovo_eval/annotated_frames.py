#!/usr/bin/env python3
"""Rows 2301 / 2302: annotated proteins against open frames of 100 amino acids in the protein tier, a parallel analysis
(docs/PREREG_annotated_frames_2026-12-10.md). A measure; the pipeline is run as it is, nothing is edited.

    annotated_frames.py gain BASE.hits.tsv ARM.hits.tsv MISSED_PAIRS.tsv     truth pairs gained / lost, gained by row 2284's cause
    annotated_frames.py verdict TABLE.tsv CANDIDATE [BASE=iso]              (TABLE.tsv: sample arm truth hit unrelated largest short_units)
    annotated_frames.py --selftest"""
import sys, csv, collections

def hits(path): return {tuple(sorted(l.split('\t')[:2])): tuple(sorted(l.rstrip('\n').split('\t')[2:4])) for l in open(path) if l.strip()}

def gain(base, arm, missed):
    b, a = hits(base), hits(arm); cause = {tuple(sorted((r['gene_a'], r['gene_b']))): r['cause'] for r in csv.DictReader(open(missed), delimiter='\t')}
    new = [a[k] for k in a if k not in b]; c = collections.Counter(cause.get(n, 'not in the list of missed pairs') for n in new)
    print(f'truth pairs gained {len(new)}, lost {sum(k not in a for k in b)}')
    for k, v in c.most_common(): print(f'gained\t{k}\t{v}')

def bars(R, cand, base='iso'):                                  # R: {sample: {arm: (truth, hit, unrelated, largest, short units)}}
    up = low = p2 = p3 = 0; lines = ['sample\trecall open frames > candidate\tunrelated\tlargest family\tprotein units under 100 amino acids']
    for s in sorted(R):
        u, c = R[s][base], R[s][cand]; d = c[1] / c[0] - u[1] / u[0]; up += d >= 0.010 - 1e-9; low += d < -1e-9; p2 += c[2] > 1.10 * u[2]; p3 += c[3] > 1.10 * u[3]
        lines.append(f'{s}\t{u[1] / u[0]:.3f} > {c[1] / c[0]:.3f}\t{u[2]} > {c[2]}\t{u[3]} > {c[3]}\t{u[4]} > {c[4]}')
    res = dict(P1=up >= 4 and not low, P2=not p2, P3=not p3); ok = lambda k: 'HOLDS' if res[k] else 'FAILS'
    return res, lines + [f'P1 recall +0.010 on {up} of {len(R)} samples, lower on {low}: {ok("P1")}', f'P2 unrelated false pairs above 1.10 x on {p2}: {ok("P2")}', f'P3 largest family above 1.10 x on {p3}: {ok("P3")}']

def verdict(path, cand, base='iso'):
    R = collections.defaultdict(dict)
    for f in csv.reader(open(path), delimiter='\t'): R[f[0]][f[1]] = tuple(int(x) for x in f[2:7])
    print('\n'.join(bars(R, cand, base)[1]))

def selftest():
    R = {f's{i}': {'iso': (1000, 800, 100, 50, 0), 'c': (1000, 812, 105, 52, 40)} for i in range(6)}
    assert bars(R, 'c')[0] == dict(P1=True, P2=True, P3=True)
    R['s0']['c'] = (1000, 799, 120, 60, 40); assert bars(R, 'c')[0] == dict(P1=False, P2=False, P3=False)
    print('annotated_frames selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a[:1] == ['gain'] and len(a) == 4: gain(*a[1:])
    elif a[:1] == ['verdict'] and len(a) in (3, 4): verdict(*a[1:])
    else: sys.exit(__doc__)
