#!/usr/bin/env python3
"""A browser-like picture of one locus without a display: coverage, reads and annotation tracks (row 2103 follow-up).

    locus_view.py BAM CONTIG:START-END OUT.png LABEL=FILE [LABEL=FILE ...]     (python with pysam, matplotlib)
    locus_view.py --selftest

Tracks: GFF3 / GTF files with exon lines, one row per transcript (packed). Reads: one row per packed alignment,
thick = aligned block, thin = intron; grey = primary with MAPQ > 0, hollow = MAPQ 0 (placed equally well elsewhere),
orange = secondary, purple = supplementary. At most MAXREADS reads are drawn (the count is in the title).
shortcut: no base mismatches are drawn; add them from the MD tag when copies must be told apart by eye."""
import sys, re, collections
MAXREADS = 120

def pack(items):                                                # [(start, end, payload)] -> rows of non-overlapping items
    rows = []
    for it in sorted(items, key=lambda x: x[0]):
        for r in rows:
            if r[-1][1] < it[0]: r.append(it); break
        else: rows.append([it])
    return rows

def transcripts(path, ctg, a, b):                               # -> [(start, end, [exons])]
    T = collections.defaultdict(list)
    for l in open(path):
        c = l.split('\t')
        if len(c) > 8 and c[2] == 'exon' and c[0] == ctg and int(c[4]) > a and int(c[3]) - 1 < b:
            t = re.search(r'transcript_id "([^"]+)"|Parent=([^;\n]+)', c[8]); T[(t.group(1) or t.group(2)) if t else c[8]].append((int(c[3]) - 1, int(c[4])))
    return [(min(s for s, _ in e), max(x for _, x in e), sorted(e)) for e in T.values()]

def main(bam, region, out, tracks):
    import pysam, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    ctg, r = region.rsplit(':', 1); a, b = (int(x.replace(',', '')) for x in r.split('-'))
    B = pysam.AlignmentFile(bam); reads = []; cov = [0] * (b - a); n = collections.Counter()
    for x in B.fetch(ctg, a, b):
        kind = 'secondary' if x.is_secondary else 'supplementary' if x.is_supplementary else 'primary, MAPQ 0' if x.mapping_quality == 0 else 'primary'
        n[kind] += 1; bl = x.get_blocks()
        for s, e in bl:
            for i in range(max(s, a), min(e, b)): cov[i - a] += 1
        reads.append((x.reference_start, x.reference_end, (bl, kind)))
    T = [(lab, pack(transcripts(f, ctg, a, b))) for lab, f in tracks]; rows = pack(reads[:MAXREADS])
    h = [1.2] + [max(0.4, 0.22 * len(p)) for _, p in T] + [max(1, 0.12 * len(rows))]
    fig, ax = plt.subplots(len(h), 1, figsize=(14, sum(h) + 1), sharex=True, gridspec_kw={'height_ratios': h})
    ax[0].fill_between(range(a, b), cov, step='mid', color='0.5'); ax[0].set_ylabel('coverage')
    ax[0].set_title(f'{region}   reads: ' + ', '.join(f'{k} {v}' for k, v in n.items()) + (f'   (first {MAXREADS} drawn)' if len(reads) > MAXREADS else ''), fontsize=10)
    def draw(x, y, exons, **k):
        x.plot([exons[0][0], exons[-1][1]], [y, y], lw=0.5, color=k.get('edgecolor', k.get('color')))
        for s, e in exons: x.add_patch(plt.Rectangle((s, y - 0.35), e - s, 0.7, **k))
    for x, (lab, p) in zip(ax[1:], T):
        for y, row in enumerate(p):
            for _, _, ex in row: draw(x, y, ex, color='#1f4e9c')
        x.set_ylim(-0.7, max(1, len(p)) - 0.3); x.set_yticks([]); x.set_ylabel(lab, rotation=0, ha='right', va='center', fontsize=8)
    style = {'primary': dict(color='0.55'), 'primary, MAPQ 0': dict(facecolor='white', edgecolor='0.4', lw=0.5), 'secondary': dict(color='#e08a1e'), 'supplementary': dict(color='#7b3fa0')}
    for y, row in enumerate(rows):
        for _, _, (bl, kind) in row: draw(ax[-1], -y, bl, **style[kind])
    ax[-1].set_ylim(-len(rows) - 0.3, 0.7); ax[-1].set_yticks([]); ax[-1].set_ylabel('reads', rotation=0, ha='right'); ax[-1].set_xlim(a, b)
    ax[-1].ticklabel_format(style='plain', useOffset=False); fig.tight_layout(); fig.savefig(out, dpi=110)

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert [len(r) for r in pack([(0, 10, 1), (5, 15, 2), (11, 20, 3)])] == [2, 1]; print('locus_view selftest ok'); sys.exit()
    main(sys.argv[1], sys.argv[2], sys.argv[3], [x.split('=', 1) for x in sys.argv[4:]])
