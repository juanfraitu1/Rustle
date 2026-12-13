#!/usr/bin/env python3
"""Per-member repeat tag of the family stage: a reported column, never a filter (no member or family is removed).

    member_repeat_tag.py RM.bed OUT.tsv NAME=STAGE_PREFIX ...        (run from bench/denovo_eval, env as pairscore.py)
    member_repeat_tag.py --selftest

tag of a member (repeat families and the 0.5 share as `repeat_families.py`, joining alignment as `aligned_naming.py`):
  repeat_made    >= 0.5 of its exon bases lie in one interspersed repeat family;
  repeat_joined  else: >= 0.5 of the exon bases inside the part of its locus that aligns to other members of its family
                 lie in one repeat family (the member is in the family THROUGH the repeat; the rest of it is something else);
  -              neither (also: no alignment to a member in the stage's PAF, or under 50 exon bases in it).
join_exons = where the repeat bases of the joining part sit in the transcript, 5' to 3': first, last, inner, several,
single_exon. `repeat_joined` + `first` on a spliced member is a transcript that starts in the repeat (hand reading of the
HERV-H families on WTC11, 2026-12-05: element-started isoforms of TRDN, HHLA1, GUCY2C, IL34, ABHD12B, C4orf51, OR52A1)."""
import sys, csv, collections
sys.path.insert(0, '.'); sys.path.insert(0, '../copies_truth')
from repeat_families import top_share, KEEP

def where(order, hit):                                           # exons 5'->3', flags: exon has joining repeat bases
    k = [i for i, h in enumerate(hit) if h]
    if len(order) == 1: return 'single_exon'
    return '-' if not k else 'first' if k == [0] else 'last' if k == [len(order) - 1] else 'inner' if len(k) == 1 else 'several'

def tag(exons, strand, aligned, ivs, starts):                    # -> (rep, share, aligned bases, rep, share, join_exons, tag)
    m = []                                                       # aligned intervals merged: a locus can carry thousands
    for x, y in sorted(aligned):
        if m and x <= m[-1][1]: m[-1][1] = max(m[-1][1], y)
        else: m.append([x, y])
    part = lambda a, b: [(max(a, x), min(b, y)) for x, y in m if x < b and a < y]
    f, s = top_share(exons, ivs, starts); c = [p for a, b in exons for p in part(a, b)]
    n = sum(b - a for a, b in c); g, t = top_share(c, ivs, starts) if n >= 50 else ('-', 0.0)
    order = exons if strand != '-' else exons[::-1]
    hit = [any(top_share([p], ivs, starts)[0] == g for p in part(a, b)) for a, b in order] if t >= 0.5 else []
    return f, s, n, g, t, where(order, hit) if hit else '-', 'repeat_made' if s >= 0.5 else 'repeat_joined' if t >= 0.5 else '-'

def main(rmbed, out, *runs):
    from aligned_naming import joins
    rm = collections.defaultdict(list)
    for l in open(rmbed):
        f = l.rstrip('\n').split('\t')
        if f[6] in KEEP: rm[f[0]].append((int(f[1]), int(f[2]), f[7]))
    st = {}
    for c in rm: rm[c].sort(); st[c] = [x for x, _, _ in rm[c]]
    n = collections.Counter()
    with open(out, 'w') as w:
        w.write('sample\tfamily\ttid\tchrom\tstart\tend\tstrand\tn_exon\trepeat_family\trepeat_share\taligned_exon_bases\taligned_repeat_family\taligned_repeat_share\tjoin_exons\ttag\n')
        for run in runs:
            s, pre = run.split('=', 1); rows = list(csv.DictReader(open(pre + '.fam.copies.tsv'), delimiter='\t')); node, al = joins(pre, rows)
            for r, nd in zip(rows, node):
                ex = [tuple(map(int, x.split('-'))) for x in r['exons'].split(',')]
                f, sh, nb, g, t, je, tg = tag(ex, r['strand'], al.get(nd, []), rm.get(r['chrom'], []), st.get(r['chrom'], []))
                n[s, tg, je if tg == 'repeat_joined' else ''] += 1
                w.write(f"{s}\t{r['family_id']}\t{r['tid']}\t{r['chrom']}\t{r['start']}\t{r['end']}\t{r['strand']}\t{len(ex)}\t{f}\t{sh:.3f}\t{nb}\t{g}\t{t:.3f}\t{je}\t{tg}\n")
    for k, v in sorted(n.items()): print(*k, v, sep='\t')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        iv = [(900, 1200, 'ERV1')]; s = [900]
        assert tag([(1000, 1250), (2000, 3000)], '+', [(1000, 1250)], iv, s)[5:] == ('first', 'repeat_joined')      # starts in the repeat
        assert tag([(1000, 1250), (2000, 3000)], '-', [(1000, 1250)], iv, s)[5:] == ('last', 'repeat_joined')
        assert tag([(1000, 1250), (2000, 3000)], '+', [(2000, 3000)], iv, s)[5:] == ('-', '-')                      # joined by non-repeat exon
        assert tag([(1000, 1200), (2000, 2100)], '+', [(1000, 1200)], iv, s)[6] == 'repeat_made'
        assert tag([(1000, 1250), (2000, 3000)], '+', [], iv, s)[6] == '-'
        print('selftest ok')
    else: main(*sys.argv[1:])
