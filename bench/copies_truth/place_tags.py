#!/usr/bin/env python3
"""Can BAM tags stand in for a RepeatMasker BED in the `members` repeat filter? (register 1988, step 0)

    place_tags.py MEMBERS.tsv BAM PAIRS.tsv OUT.tsv

PAIRS.tsv = place_classes.py's pairs (band, class, place, source gene, place genes, repeat share, neighbour).
Per place, over the secondary records with >= 100 aligned bases on its footprint: medians of `rl` / read length (the
aligner's count of read bases under repetitive seeds), the read's number of secondaries, the share of the read the hit
leaves unaligned, `de`. Stdout: AUC of each for repeat rows (class 4) against relative rows (classes 1-3), then for each
feature the cut that keeps as many rows as the BED filter does, with the share at a relative and the relatives kept."""
import sys, os, bisect, collections, statistics
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'copies_families'))
FEATS = ['rl_share', 'secondaries', 'unaligned_share', 'de']

def index(mem, size=1024):
    """{(chrom, strand, bin): [(start, end, place)]} over footprint blocks; a place has one row per source, read once"""
    seen = set(); idx = collections.defaultdict(list)
    for l in list(open(mem))[1:]:
        f = l.rstrip('\n').split('\t')
        for b in f[12].split(','):
            a, e = map(int, b.split('-'))
            if (f[0], a, e) in seen: continue
            seen.add((f[0], a, e))
            for k in range(a // size, (e - 1) // size + 1): idx[(f[1], f[4], k)].append((a, e, f[0]))
    return idx

def hit_places(idx, key, blocks, min_bases=100, size=1024):
    """places whose footprint the blocks overlap by >= min_bases"""
    ov = collections.Counter()
    for a, b in blocks:
        got = set()
        for k in range(a // size, (b - 1) // size + 1): got.update(idx.get(key + (k,), ()))
        for s, e, p in got:
            if s < b and a < e: ov[p] += min(b, e) - max(a, s)
    return [p for p, n in ov.items() if n >= min_bases]

def main(mem, bam, pairs, out):
    import pysam; from tag_census import auc
    idx = index(mem); nsec = collections.Counter(); hits = collections.defaultdict(list)
    for r in pysam.AlignmentFile(bam, threads=4):
        if not r.is_secondary: continue
        nsec[r.query_name] += 1
        ps = hit_places(idx, (r.reference_name, '-' if r.is_reverse else '+'), r.get_blocks())
        if not ps: continue
        q = max(1, r.infer_read_length()); x = (r.get_tag('rl') / q, r.query_name, 1 - r.query_alignment_length / q, r.get_tag('de'))
        for p in ps: hits[p].append(x)
    F = {p: dict(rl_share=statistics.median(x[0] for x in v), secondaries=statistics.median(nsec[x[1]] for x in v),
                 unaligned_share=statistics.median(x[2] for x in v), de=statistics.median(x[3] for x in v), hits=len(v)) for p, v in hits.items()}
    with open(out, 'w') as o:
        o.write('place\thits\t' + '\t'.join(FEATS) + '\n')
        for p, d in sorted(F.items()): o.write(f"{p}\t{d['hits']}\t" + '\t'.join(f'{d[f]:.4g}' for f in FEATS) + '\n')
    rows = [l.rstrip('\n').split('\t') for l in open(pairs)]; rows = [r for r in rows if r[2] in F]
    rel = lambda r: r[1][0] in '123'; bed_keep = [r for r in rows if float(r[5]) < 0.5 or r[6] == '1']; nrel = sum(map(rel, rows))
    print(f'rows {len(rows)}, at a relative {nrel} ({nrel / len(rows):.3f}); BED filter keeps {len(bed_keep)}: at a relative {sum(map(rel, bed_keep)) / len(bed_keep):.3f}, relatives kept {sum(map(rel, bed_keep)) / nrel:.3f}')
    print('feature\tAUC repeat vs relative\tAUC not-relative vs relative\tcut\tat a relative\trelatives kept\tsame + neighbours kept: at a relative\trelatives kept')
    for f in FEATS:
        v = lambda sel: [F[r[2]][f] for r in rows if sel(r)]
        cut = sorted(F[r[2]][f] for r in rows)[len(bed_keep) - 1]; keep = [r for r in rows if F[r[2]][f] <= cut]; keep2 = [r for r in rows if F[r[2]][f] <= cut or r[6] == '1']
        print(f"{f}\t{auc(v(lambda r: r[1][0] == '4'), v(rel)):.3f}\t{auc(v(lambda r: not rel(r)), v(rel)):.3f}\t{cut:.4g}\t{sum(map(rel, keep)) / max(1, len(keep)):.3f}\t{sum(map(rel, keep)) / nrel:.3f}"
              f"\t{sum(map(rel, keep2)) / max(1, len(keep2)):.3f}\t{sum(map(rel, keep2)) / nrel:.3f}")

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        import tempfile; t = tempfile.NamedTemporaryFile('w', suffix='.tsv'); t.write('h\n' + '\t'.join(['A', 'c', '', '', '+'] + [''] * 7 + ['10-200']) + '\n' + '\t'.join(['B', 'c', '', '', '+'] + [''] * 7 + ['500-2900']) + '\n'); t.flush(); idx = index(t.name)
        assert hit_places(idx, ('c', '+'), [(50, 180)]) == ['A'] and hit_places(idx, ('c', '+'), [(150, 210), (450, 560)]) == [] and hit_places(idx, ('c', '-'), [(50, 180)]) == [] and hit_places(idx, ('c', '+'), [(2500, 2700)]) == ['B']
        print('ok'); sys.exit()
    main(*sys.argv[1:5])
