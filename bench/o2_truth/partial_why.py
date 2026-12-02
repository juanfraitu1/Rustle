#!/usr/bin/env python3
"""Why are partial reads a larger share at genes than at the spike-ins? Measurement (follows register 1997).

    partial_why.py scan GTF BAM OUT.tsv [--threads 8] [--contigs REGEX]
    partial_why.py cmp  GENES.tsv SPIKE.tsv

scan: every spliced primary is classed as tools/partial_counts.py does (exact / partial / none), plus `loose` = a
contiguous piece of a chain whose ends leave the flanking exons (partial_reads.py counted these as partial). Counted per:
  len      spliced length of the read's transcript (the longest compatible one for a partial read)
  introns  its number of introns
  side     which end of that transcript the partial read lacks introns at (5p / 3p / both)
  recur    how many partial reads of the contig carry the same chain (1 = a one-off truncation; many = a shorter isoform)
OUT.tsv: table, key, class, reads.
cmp: partial / (exact + partial) in both, and the GENES share re-weighted to SPIKE's reads per len / introns bin."""
import sys, os, re, argparse, bisect, collections, multiprocessing
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tools'))
import partial_counts as PC
_G = {}
LEN = [500, 1000, 1500, 2000, 2500, 3000, 4000, 6000]; INT = [1, 2, 3, 5, 8, 12, 20]; REC = [1, 2, 5, 20]

def bin_of(x, cuts):
    """label of the bin holding x: cuts are lower edges after the first"""
    i = bisect.bisect_right(cuts, x); lo = cuts[i - 1] if i else 0
    return f'{lo}+' if i == len(cuts) else f'{lo}-{cuts[i] - 1}'

def side(i, n, total, strand):
    left, right = i > 0, i + n < total
    if left and right: return 'both'
    return '5p' if left == (strand != '-') else '3p'

def scan(contig):
    import pysam
    tx = _G['tx'][contig]; by = collections.defaultdict(list); n = collections.Counter(); parts = collections.defaultdict(list)
    for t, (_, c, _) in tx.items():
        for i, x in enumerate(c): by[x].append((t, i))
    key = lambda t: (bin_of(sum(b - a for a, b in tx[t][0]), LEN), bin_of(len(tx[t][1]), INT))
    for r in pysam.AlignmentFile(_G['bam']).fetch(contig):
        if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
        c = PC.read_chain(r)
        if not c: continue
        e, p = PC.compatible(c, r.reference_start, r.reference_end, tx, by, 10) if c[0] in by else ((), ())
        if e: l, k = key(e[0]); n['len', l, 'exact'] += 1; n['introns', k, 'exact'] += 1; n['all', 'all', 'exact'] += 1
        elif p: parts[c].append(max(p, key=lambda t: len(tx[t][1])))
        elif c[0] in by and PC.compatible(c, r.reference_start, r.reference_end, tx, by, 1 << 40)[1]: n['all', 'all', 'loose'] += 1
        else: n['all', 'all', 'none'] += 1
    for c, ts in parts.items():
        for t in ts:
            l, k = key(t); n['len', l, 'partial'] += 1; n['introns', k, 'partial'] += 1; n['all', 'all', 'partial'] += 1
            n['recur', bin_of(len(ts), REC), 'partial'] += 1
            n['side', side(tx[t][1].index(c[0]), len(c), len(tx[t][1]), _G['strand'].get(t, '+')), 'partial'] += 1
    return n

def main(a):
    import pysam
    tx = PC.models(a.gtf); _G.update(tx=tx, bam=a.bam, strand={})
    for l in open(a.gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon': _G['strand'][re.search(r'transcript_id "([^"]+)"', f[8]).group(1)] = f[6]
    contigs = [c for c in pysam.AlignmentFile(a.bam).references if c in tx and re.search(a.contigs, c)]
    with multiprocessing.get_context('fork').Pool(a.threads) as pool: n = sum(pool.map(scan, contigs, chunksize=1), collections.Counter())
    with open(a.out, 'w') as o:
        o.write('table\tkey\tclass\treads\n'); [o.write(f'{t}\t{k}\t{c}\t{v}\n') for (t, k, c), v in sorted(n.items())]

def load(p):
    d = collections.defaultdict(lambda: collections.Counter())
    for l in list(open(p))[1:]: t, k, c, v = l.split('\t'); d[t][k, c] += int(v)
    return d

def cmp(g, s):
    G, S = load(g), load(s); sh = lambda d, k: d[k, 'partial'] / max(1, d[k, 'partial'] + d[k, 'exact'])
    for nm, D in (('genes', G), ('spike', S)):
        a = D['all']; tot = sum(a.values())
        print(f"{nm}: spliced primaries {tot}; " + ', '.join(f"{c} {a['all', c] / tot:.3f}" for c in ('exact', 'partial', 'loose', 'none')) + f"; partial / (exact + partial) {sh(a, 'all'):.4f}")
    for t, cuts in (('len', LEN), ('introns', INT)):
        keys = [bin_of(x, cuts) for x in [0] + cuts]; keys = [k for i, k in enumerate(keys) if k not in keys[:i]]
        w = {k: S[t][k, 'partial'] + S[t][k, 'exact'] for k in keys}; ok = [k for k in keys if w[k] and G[t][k, 'partial'] + G[t][k, 'exact']]
        rw = sum(w[k] * sh(G[t], k) for k in ok) / max(1, sum(w[k] for k in ok))
        print(f"\nby {t}: genes {sh(G['all'], 'all'):.4f}, spike {sh(S['all'], 'all'):.4f}, genes re-weighted to the spike's reads per bin {rw:.4f}\nbin\tgenes reads\tgenes partial share\tspike reads\tspike partial share")
        for k in keys: print(f"{k}\t{G[t][k, 'partial'] + G[t][k, 'exact']}\t{sh(G[t], k):.4f}\t{w[k]}\t{sh(S[t], k):.4f}")
    for t in ('side', 'recur'):
        print(f'\n{t}: share of the partial reads\nkey\tgenes\tspike')
        for k in sorted({k for k, _ in list(G[t]) + list(S[t])}, key=lambda k: (int(re.match(r'\d+', k).group()) if k[0].isdigit() and k[1] != 'p' else 0, k)):
            print(f"{k}\t{G[t][k, 'partial'] / max(1, sum(G[t].values())):.3f}\t{S[t][k, 'partial'] / max(1, sum(S[t].values())):.3f}")

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert [bin_of(x, LEN) for x in (0, 499, 500, 5999, 6000)] == ['0-499', '0-499', '500-999', '4000-5999', '6000+'] and bin_of(1, REC) == '1-1' and bin_of(7, REC) == '5-19'
        assert side(1, 2, 3, '+') == '5p' and side(1, 2, 3, '-') == '3p' and side(0, 2, 3, '+') == '3p' and side(1, 1, 3, '-') == 'both'
        print('ok'); sys.exit()
    if sys.argv[1] == 'cmp': cmp(*sys.argv[2:4]); sys.exit()
    ap = argparse.ArgumentParser(); ap.add_argument('gtf'); ap.add_argument('bam'); ap.add_argument('out'); ap.add_argument('--threads', type=int, default=8); ap.add_argument('--contigs', default='.')
    main(ap.parse_args(sys.argv[2:]))
