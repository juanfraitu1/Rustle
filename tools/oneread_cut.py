#!/usr/bin/env python3
"""Keep the admitted one-read models whose one-read score reaches a cut (register 2250; driver: RUSTLE_ONEREAD_MIN_SCORE).

    oneread_cut.py PREFIX.oneread.gtf PREFIX.oneread.ranked.gtf CUT OUT.gtf   |   oneread_cut.py --selftest

PREFIX.oneread.gtf = models of rule S3b (tools/oneread.py); PREFIX.oneread.ranked.gtf carries oneread_score per one-read chain
(bench/famcmp/oneread_tier.py). A model is kept when the ranked file has its intron chain (contig + introns, strand ignored as
in oneread.py) with a score >= CUT; a model without a score is dropped. Kept transcript lines get oneread_score. Last stdout line = summary."""
import sys, re, os

def blocks(path):
    """-> [[transcript line, [exon lines]]] in file order"""
    out = []; by = {}
    for l in open(path):
        f = l.split('\t')
        if len(f) < 9 or f[2] not in ('transcript', 'exon'): continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if t not in by: by[t] = [None, []]; out.append(by[t])
        if f[2] == 'transcript': by[t][0] = l
        else: by[t][1].append(l)
    return out

def chain(ex):
    e = sorted((int(l.split('\t')[3]), int(l.split('\t')[4])) for l in ex)
    return (ex[0].split('\t')[0], tuple((a[1], b[0]) for a, b in zip(e, e[1:])))

def keep(models, ranked, cut):
    sc = {}
    for t, ex in ranked:
        m = t and re.search(r'oneread_score "([^"]+)"', t)
        if m and len(ex) > 1: sc[chain(ex)] = float(m.group(1))
    out = []
    for t, ex in models:
        s = sc.get(chain(ex)) if t and len(ex) > 1 else None
        if s is not None and s >= cut:
            out.append((t.rstrip('\n').rstrip(';') + f'; oneread_score "{s:.3f}";\n', ex))
    return out

def selftest():
    import tempfile
    d = tempfile.mkdtemp(); g = lambda t, ex, a='': f'c\tR\ttranscript\t{ex[0][0]}\t{ex[-1][1]}\t.\t+\t.\ttranscript_id "{t}";{a}\n' + ''.join(f'c\tR\texon\t{x}\t{y}\t.\t+\t.\ttranscript_id "{t}";\n' for x, y in ex)
    open(d + '/o', 'w').write(g('a', [(1, 10), (20, 30)]) + g('b', [(1, 10), (25, 30)]) + g('c', [(1, 10), (26, 30)]))
    open(d + '/r', 'w').write(g('x', [(1, 10), (20, 30)], ' oneread_score "0.2";') + g('y', [(1, 10), (25, 30)], ' oneread_score "0.1";'))
    k = keep(blocks(d + '/o'), blocks(d + '/r'), 0.15)
    assert len(k) == 1 and 'transcript_id "a"' in k[0][0] and 'oneread_score "0.200"' in k[0][0], k
    print('oneread_cut selftest ok')

if __name__ == '__main__':
    if '--selftest' in sys.argv: selftest(); sys.exit(0)
    one, ranked, cut, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
    m = blocks(one); k = keep(m, blocks(ranked), cut)
    with open(out + '.tmp', 'w') as w:
        for t, ex in k: w.write(t + ''.join(ex))
    os.replace(out + '.tmp', out)
    print(f'{len(k)} of {len(m)} one-read models kept (one-read score >= {cut:g})')
