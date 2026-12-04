#!/usr/bin/env python3
"""Row 2123: do the proteins of tools/transcript_proteins.py reach the protein-supported copies of Yoo 2025
Table VIII.38 (`***` = over 80 % homologous to the human copy, `XXX` = ancestral; unmarked = the contrast)?

    yoo_proteins.py SPECIES.tsv TABLE_VIII.38.tsv HUMAN.gff3[.gz] DIR      (DIR/TAG.gtf, DIR/TAG.faa of the tool)

A copy = one gene row of the table. Its transcripts = assembled transcripts that overlap the row's interval by half
of the shorter of the two. Its protein = the longest protein among them; `full` when >= 0.90 of the longest human
RefSeq protein of the row's gene (LRPAP1-3 -> LRPAP1; JMJD7-PLA2G4B and PLA2G4B as named)."""
import sys, re, collections
sys.path.insert(0, __import__('os').path.dirname(__file__))
import codon_graph

def main(sp, yoo, hgff, d):
    G = {l.split('\t')[0]: l.split('\t')[1] for l in open(sp) if l.strip()}
    Y = [l.rstrip('\n').split('\t') + [''] * 30 for l in open(yoo)]; tags = {'panTro': 'PTR', 'panPan': 'PPA', 'gorGor': 'GGO'}
    gene = lambda nm: re.sub(r'-(anc|\d+)$', '', nm)
    want = {gene(y[j + 3]) for y in Y[3:] for j in range(0, 24, 6) if y[j].startswith('chr') and y[j + 3]}
    _, cds, _ = codon_graph.annotation(hgff, want)
    hlen = {g: max(sum(e - s for s, e in iv) for iv in cds[g].values()) // 3 - 1 for g in want if cds.get(g)}
    print('human protein lengths:', hlen)
    rows = []
    for t in sorted(set(tags.values())):
        cm = {'chr' + m.group(1): l[1:].split()[0] for l in open(G[t]) if l[0] == '>' for m in [re.search(r'chromosome (\w+),', l)] if m}
        plen, k = collections.Counter(), None
        for l in open(f'{d}/{t}.faa'):
            if l[0] == '>': k = l[1:].split()[0]
            else: plen[k] += len(l.strip().rstrip('.*'))
        tx = collections.defaultdict(list)
        for l in open(f'{d}/{t}.gtf'):
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'transcript':
                tx[f[0]].append((int(f[3]) - 1, int(f[4]), re.search(r'transcript_id "([^"]+)"', f[8]).group(1), re.search(r'frame_source "([^"]+)"', f[8]).group(1)))
        for j, h in enumerate(Y[1]):
            if not h or tags[h.split()[-1]] != t: continue
            for y in Y[3:]:
                if not y[j].startswith('chr') or not y[j + 1] or not y[j + 3]: continue
                a, b, g = int(float(y[j + 1])) - 1, int(float(y[j + 2])), gene(y[j + 3])
                hit = [x for x in tx[cm[y[j]]] if x[0] < b and a < x[1] and min(b, x[1]) - max(a, x[0]) >= 0.5 * min(b - a, x[1] - x[0])]
                best = max(hit, key=lambda x: plen[x[2]], default=None)
                rows.append((t, y[j + 3], g, y[j + 4].strip() or '-', len(hit), plen[best[2]] if best else 0, hlen[g], best[3] if best else '-', best[2] if best else '-'))
    with open(f'{d}/yoo_copies.tsv', 'w') as o:
        o.write('species\trow\tgene\tmark\ttranscripts\tbest_protein_aa\thuman_aa\tframe_source\ttranscript\n')
        for r in rows: o.write('\t'.join(map(str, r)) + '\n')
    full = lambda r: r[5] >= 0.9 * r[6]
    for name, sel in (('marked (*** or XXX)', [r for r in rows if r[3] != '-']), ('unmarked', [r for r in rows if r[3] == '-'])):
        n = len(sel); tr = [r for r in sel if r[4]]; f = [r for r in sel if full(r)]
        print(f'{name}: copies {n}, with a transcript {len(tr)}, full protein {len(f)} ({len(f) / max(1, n):.3f} of all, {len(f) / max(1, len(tr)):.3f} of those with a transcript); source of the full ones {dict(collections.Counter(r[7] for r in f))}')
        for k, v in sorted(collections.Counter((r[0], r[2], bool(r[4]), full(r)) for r in sel).items()): print('   ', k, v)

if __name__ == '__main__': main(*sys.argv[1:])
