#!/usr/bin/env python3
"""patterns.py make SET RUN_DIR TRUTH KEEP OUT.tsv   |   patterns.py score PATTERNS.tsv > score.SET.txt
make: every distinct intron chain of any arm or of the truth, reduced to WHICH arms hold it; one line per combination with its count.
A few kB per set, and enough to recompute every number of score.SET.txt (and any arm against any arm) without a GTF.
KEEP = '-' or the contig prefix of sets.tsv. An arm is read from x.final.gtf, or x.gtf where the final layers are off (ladder arms).
score: the table score.py writes from the GTFs, from the patterns alone."""
import collections, os, sys

OFF = 'floor1 dup0 gate_off snap_off jratio0 frac0 share0 ism0 ret0 tss_off trunc5_off sub_off cs_off ext_on frac_resc0 end_resc0 oneread0 fam0 longi0 endx0 frac2 own0 own3 shadow0 primed_end0'.split()
LAD = [f'L{i}' for i in range(8)] + ['csr', 'resc_off', 'base']


def gtf_of(run, arm):
    f = f'{run}/{arm}/x.final.gtf'
    return f if os.path.exists(f) else f'{run}/{arm}/x.gtf'


def make(name, run, truth, keep, out):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../../bench/famcmp'))
    from curve import load
    arms = [a for a in dict.fromkeys(OFF + LAD) if a != 'sub_off' and os.path.exists(gtf_of(run, a))]
    held = collections.Counter()
    for i, f in enumerate([truth] + [gtf_of(run, a) for a in arms]):
        for k in set(load(f)):
            if keep == '-' or k[0].startswith(keep):
                held[k] |= 1 << i
    n = collections.Counter(held.values())
    with open(out + '.tmp', 'w') as o:
        print('# ' + name, *(['truth'] + arms), sep='\t', file=o)
        for bits, c in sorted(n.items(), key=lambda x: (-x[1], x[0])):
            print(f'{bits:x}', c, sep='\t', file=o)
    os.replace(out + '.tmp', out)


def score(path):
    lines = open(path).read().splitlines()
    name, *cols = lines[0][2:].split('\t')
    rows = [(int(b, 16), int(c)) for b, c in (l.split('\t') for l in lines[1:])]
    bit = {a: 1 << i for i, a in enumerate(cols)}
    # chains held by every arm of `yes` and by none of `no`
    def n(yes, no=()):
        y, x = sum(bit[a] for a in yes), sum(bit[a] for a in no)
        return sum(c for b, c in rows if b & y == y and not b & x)
    nb, tb = n(['base']), n(['base', 'truth'])
    bp = tb / nb
    print(f'## {name}\ttruth {n(["truth"])}\nbase\t{nb}\t{tb}\t{bp:.4f}')
    print('arm\treported\tcorrect\tprecision\tprecision the decision adds\twrong it removes\tcorrect it loses\tcorrect it gains\tshare of correct it costs')
    for a in OFF:
        if a not in bit:
            print(a, 'MISSING', sep='\t')
            continue
        na, ta = n([a]), n([a, 'truth'])
        lost, gain = n([a, 'truth'], ['base']), n(['base', 'truth'], [a])
        wrong = n([a], ['truth', 'base']) - n(['base'], ['truth', a])
        print(a, na, ta, f'{ta / na:.4f}', f'{bp - ta / na:+.4f}', wrong, lost, gain, f'{(lost - gain) / ta:.4f}', sep='\t')
    print('ladder\treported\tcorrect\tprecision\trecall')
    for a in LAD:
        if a in bit:
            na, ta = n([a]), n([a, 'truth'])
            print(a, na, ta, f'{ta / na:.4f}', f'{ta / n(["truth"]):.4f}', sep='\t')


if __name__ == '__main__':
    if sys.argv[1:2] == ['make'] and len(sys.argv) == 7:
        make(*sys.argv[2:])
    elif sys.argv[1:2] == ['score'] and len(sys.argv) == 3:
        score(sys.argv[2])
    else:
        sys.exit(__doc__)
