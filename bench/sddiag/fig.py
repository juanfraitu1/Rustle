#!/usr/bin/env python3
"""Figure: diagonal class per relation class + one dot plot per shape. usage: fig.py OUT.png"""
import sys, csv, collections
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import sddiag as S
d = list(csv.DictReader(open('pairs.tsv'), delimiter='\t'))
C = ['long', 'gene', 'exon', 'partial', 'none']; COL = ['#1f4e79', '#5b9bd5', '#e69f00', '#bdbdbd', '#f0f0f0']
R = ['copy_of', 'paralog_recent', 'seq_lnc', 'pg_unprocessed', 'pg_processed', 'paralog_older']
fig = plt.figure(figsize=(15, 8)); gs = fig.add_gridspec(2, 4)
ax = fig.add_subplot(gs[:, :2]); left = [0] * len(R)
for c, col in zip(C, COL):
    v = [sum(r['cls'] == c for r in d if r['rel'] == k) / sum(r['rel'] == k for r in d) for k in R]
    ax.barh(R, v, left=left, color=col, edgecolor='0.4', lw=.5, label=c); left = [a + b for a, b in zip(left, v)]
ax.invert_yaxis(); ax.set_xlabel('share of pairs (600 per class, CHM13)'); ax.legend(ncol=5, loc='lower center', bbox_to_anchor=(.5, 1.0), frameon=False)
genes, exons = S.load(); S.setup()
pick = lambda rel, cls: next(r for r in d if r['rel'] == rel and r['cls'] == cls and int(r['n_exon_a']) >= 4 and 5000 < int(r['span_a']) < 40000)
for k, (rel, cls) in enumerate([('copy_of', 'long'), ('paralog_recent', 'gene'), ('pg_processed', 'exon'), ('paralog_older', 'partial')]):
    r = pick(rel, cls); a, b = r['a'], r['b']; A, B = genes[a], genes[b]; wa, wb = S.windows(genes, a, b)
    x = fig.add_subplot(gs[k // 2, 2 + k % 2])
    for al in S.nucmer(S.window(A, *wa), S.window(B, *wb)):
        x.plot([al[0] / 1e3, al[1] / 1e3], [al[3] / 1e3, al[2] / 1e3] if al[4] else [al[2] / 1e3, al[3] / 1e3], color='#c0392b' if al[4] else '#1f4e79', lw=1.6)
    x.axvspan((A['s'] - wa[0]) / 1e3, (A['e'] - wa[0]) / 1e3, color='0.88', zorder=0); x.axhspan((B['s'] - wb[0]) / 1e3, (B['e'] - wb[0]) / 1e3, color='0.88', zorder=0)
    x.set_xlim(0, (wa[1] - wa[0]) / 1e3); x.set_ylim(0, (wb[1] - wb[0]) / 1e3)
    x.set_title(f'{rel}: {cls}  (SEDEF row: {"yes" if r["sedef"] == "1" else "no"})', fontsize=10); x.set_xlabel(f'{a} +- 50 kb (kb)'); x.set_ylabel(f'{b} +- 50 kb (kb)')
fig.suptitle('nucmer, gene +- 50 kb against its relative, repeats masked. Grey bands = the two genes; blue = same strand, red = opposite', fontsize=10)
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=130)
