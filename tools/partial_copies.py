#!/usr/bin/env python3
"""Partial copies of named genes located from the genes' own reads, and which of them are exons of other transcripts.

Whole reads of a gene are aligned again with minimap2 -s 0 -p 0.001 -N 10000. The -s 0 matters: when a read has two places within 10 % of each
other, minimap2 re-scores its hits with a mismatch penalty of up to 25 and drops those under -s, which removes diverged partial copies of duplicated
genes at any -p (register 2616). Rules and bars: registers 2614, 2616, 2617.

  partial_copies.py --bam SAMPLE.bam --fasta G.fa --annot A.gff3|gtf --genes HERC2,GTF2IRD2B --out PREFIX [--index G.splice.mmi] [--threads N]
  -> PREFIX.partialcopies.tsv (one row per place), PREFIX.partialcopies.summary.tsv (one row per gene)

place      blocks covered by >= 3 reads of the gene, joined within 10 kb, held by >= 3 and >= 10 % of the reads used
left out   repeats (no block with >= 100 bp in a row that is not soft-masked) and read-through (within 10 kb of the gene, or one alignment over both)
exon       >= 3 primaries of the whole sample (MAPQ >= 20, same strand, >= 50 bp in the blocks at >= 0.99 identity), half of them splicing within 5 bp
           of one block edge
background the exon rule on the same blocks moved by 20 and 50 kb to either side
A place is homologous sequence, not proof of a gene; `exon` says the piece is spliced into a transcript there, not what it does.
"""
import argparse, collections, hashlib, os, re, subprocess, sys, tempfile
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from expansions import merge, overlap, read_annot

READS, MIN_READS, SHARE, GAP, MIN_BP, PLAIN = 100, 3, 0.10, 10000, 50, 100
SHIFTS = (-50000, -20000, 20000, 50000)


def deep(blocks, k=MIN_READS):
    """regions covered by at least k of the blocks (one merged list per read, concatenated)"""
    d, a, out = 0, 0, []
    for x, v in sorted([(s, 1) for s, _ in blocks] + [(e, -1) for _, e in blocks]):
        was, d = d, d + v
        if was < k <= d:
            a = x
        elif d < k <= was and x > a:
            out.append((a, x))
    return merge(out)


def plain(seq):
    """longest run of bases that are not soft-masked"""
    return max(map(len, re.split('[a-z]+', seq)))


def group(regions):
    out = []
    for s, e in regions:
        if out and s <= out[-1][-1][1] + GAP:
            out[-1].append((s, e))
        else:
            out.append([(s, e)])
    return out


def own_reads(bam, g):
    """{name: sequence as sequenced}: primaries with at least half of their aligned bases in the gene, READS of them by md5 of the name"""
    got = {}
    for r in bam.fetch(g[0], g[1], g[2]):
        if not r.flag & 0x900 and r.query_sequence and 2 * r.get_overlap(g[1], g[2]) >= sum(e - s for s, e in r.get_blocks()):
            got[r.query_name] = r.get_forward_sequence()
    return {q: got[q] for q in sorted(got, key=lambda q: hashlib.md5(q.encode()).hexdigest())[:READS]}, len(got)


def places(recs, g, n):
    """recs: (contig, read, reverse, blocks) of one gene's reads -> places outside the gene"""
    by, over = collections.defaultdict(lambda: collections.defaultdict(list)), []
    for c, q, rev, b in recs:
        if c == g[0] and b[0][0] < g[2] and b[-1][1] > g[1]:
            over += [x for x in b if x[1] <= g[1] or x[0] >= g[2]]
        else:
            by[c][q].append((rev, b))
    out = []
    for c, reads in by.items():
        per = [merge([x for _, b in v for x in b]) for v in reads.values()]
        spans = [(b[0][0], b[-1][1], rev) for v in reads.values() for rev, b in v]
        for iv in group(deep([x for b in per for x in b])):
            s, e = iv[0][0], iv[-1][1]
            k = sum(sum(overlap(iv, *x) for x in b if x[1] > s and x[0] < e) >= MIN_BP for b in per)
            if k < max(MIN_READS, SHARE * n) or sum(y - x for x, y in iv) < MIN_BP:
                continue
            rev = [r for a, z, r in spans if a < e and z > s]
            out.append(dict(contig=c, start=s, end=e, blocks=iv, reads=k, rev=2 * sum(rev) > len(rev),
                            through=c == g[0] and (s < g[2] + GAP and e > g[1] - GAP or any(overlap(iv, *x) for x in over))))
    return out


def exon(job):
    """(sample reads on the blocks, reads splicing at the best block edge, exon?) or None off the contig"""
    import pysam
    path, c, iv, rev = job
    bam = pysam.AlignmentFile(path)
    if iv[0][0] < 0 or iv[-1][1] > bam.get_reference_length(c):
        return None
    seen, edges = set(), collections.Counter()
    for a, b in iv:
        for r in bam.fetch(c, a, b):
            if r.flag & 0x900 or r.mapping_quality < 20 or r.is_reverse != rev or r.query_name in seen:
                continue
            p, al, ma, introns = r.reference_start, 0, 0, []
            for op, n in r.cigartuples:
                if op in (2, 7, 8):
                    k = overlap(iv, p, p + n)
                    al += k
                    ma += k * (op == 7)
                elif op == 1 and any(s <= p < e for s, e in iv):
                    al += n
                elif op == 3:
                    introns.append((p, p + n))
                if op in (2, 3, 7, 8):
                    p += n
            if al < MIN_BP or ma < 0.99 * al:
                continue
            seen.add(r.query_name)
            edges.update({x for i, j in introns for s, e in iv for x, near in ((s, abs(j - s) <= 5), (e, abs(i - e) <= 5)) if near})
    n, t = len(seen), max(edges.values(), default=0)
    return n, t, n >= MIN_READS and 2 * t >= n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for o in ('--bam', '--fasta', '--annot', '--genes', '--out', '--index'):
        ap.add_argument(o)
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not (a.bam and a.fasta and a.annot and a.genes and a.out):
        ap.error('--bam, --fasta, --annot, --genes and --out are required')
    import pysam
    say = lambda s: print('[partialcopies] ' + s, file=sys.stderr)
    bam, fa = pysam.AlignmentFile(a.bam), pysam.FastaFile(a.fasta)
    if any(op == 0 for r in bam.head(1000) if r.cigartuples for op, _ in r.cigartuples):
        sys.exit(f'[partialcopies] {a.bam} has M in its CIGARs; the identity test needs =/X (minimap2 --eqx)')
    annot = read_annot(a.annot)[0]
    genes = {}
    for name in dict.fromkeys(x.strip() for x in a.genes.split(',') if x.strip()):
        ids = [i for i, g in annot.items() if g[4] == name and g[0] in bam.references]
        if not ids:
            say(f'WARNING: no gene named {name} in {a.annot} on a contig of the BAM')
        for i in ids:
            genes[f'{name}|{annot[i][0]}:{annot[i][1] + 1}-{annot[i][2]}'] = annot[i]
    if not genes:
        sys.exit('[partialcopies] none of the genes is in the annotation')
    ids, used, held, rows = list(genes), {}, {}, []
    recs = collections.defaultdict(list)
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(a.out))) as tmp:
        q = os.path.join(tmp, 'reads.fa')
        with open(q, 'w') as f:
            for i, g in enumerate(ids):
                got, held[g] = own_reads(bam, genes[g])
                used[g] = len(got)
                if held[g] < 20:
                    say(f'WARNING: {g} has {held[g]} reads; the rules were tested on genes with at least 20')
                for name, s in got.items():
                    f.write(f'>{i}|{name}\n{s}\n')
        if any(used.values()):
            sam = os.path.join(tmp, 'reads.sam')
            with open(sam, 'w') as f:
                subprocess.run(['minimap2', '-ax', 'splice:hq', '-uf', '--eqx', '--secondary=yes', '-s', '0', '-p', '0.001', '-N', '10000', '-I8G',
                                '-t', str(a.threads), a.index or a.fasta, q], stdout=f, check=True)
            for r in pysam.AlignmentFile(sam):
                if not r.is_unmapped:
                    i, name = r.query_name.split('|', 1)
                    recs[ids[int(i)]].append((r.reference_name, name, r.is_reverse, r.get_blocks()))
    summary, jobs, masked = [], [], False
    for g in ids:
        P = places(recs[g], genes[g], used[g])
        for p in P:
            seqs = [fa.fetch(p['contig'], s, e) for s, e in p['blocks']]
            masked |= any(c.islower() for s in seqs for c in s)
            p['repeat'] = max(map(plain, seqs)) < PLAIN
        keep = [p for p in P if not p['repeat'] and not p['through']]
        summary.append([g, held[g], used[g], len(P), sum(p['repeat'] for p in P), sum(p['through'] and not p['repeat'] for p in P), len(keep)])
        for p in keep:
            k = len(rows)
            rows.append((g, p))
            jobs.append((k, 0, (a.bam, p['contig'], p['blocks'], p['rev'])))
            for d in SHIFTS:
                s, e, w = p['start'] + d, p['end'] + d, genes[g]
                if not any(x['contig'] == p['contig'] and s < x['end'] and e > x['start'] for x in P) and not (w[0] == p['contig'] and s < w[2] and e > w[1]):
                    jobs.append((k, d, (a.bam, p['contig'], [(x + d, y + d) for x, y in p['blocks']], p['rev'])))
    if summary and any(s[3] for s in summary) and not masked:
        say(f'WARNING: {a.fasta} is not soft-masked, so NO repeat was left out: expect mostly repeats among the places')
    with ProcessPoolExecutor(a.threads) as pool:
        res = list(pool.map(exon, [j[2] for j in jobs]))
    at = {k: r for (k, d, _), r in zip(jobs, res) if d == 0}
    back = [r[2] for (_, d, _), r in zip(jobs, res) if d and r]
    names = collections.defaultdict(list)
    for v in annot.values():
        names[v[0]].append((v[1], v[2], v[4]))
    with open(a.out + '.partialcopies.tsv', 'w') as f:
        f.write('gene\tcontig\tstart\tend\tstrand\tpiece_bp\tblocks\tgene_reads\tsample_reads\tedge_reads\texon\tannotated_genes\n')
        for k, (g, p) in enumerate(rows):
            n, t, x = at[k]
            hit = sorted({m for s, e, m in names[p['contig']] if s < p['end'] and e > p['start']})
            f.write('\t'.join(map(str, (g, p['contig'], p['start'] + 1, p['end'], '-' if p['rev'] else '+', sum(e - s for s, e in p['blocks']),
                                        len(p['blocks']), p['reads'], n, t, 'yes' if x else 'no', ','.join(hit) or '.'))) + '\n')
    n_exon = collections.Counter(g for k, (g, _) in enumerate(rows) if at[k][2])
    with open(a.out + '.partialcopies.summary.tsv', 'w') as f:
        f.write('gene\treads\treads_used\tplaces\trepeat\tread_through\tkept\texon\n')
        for s in summary:
            f.write('\t'.join(map(str, s + [n_exon[s[0]]])) + '\n')
    say(f'{len(ids)} genes, {len(rows)} places kept, {sum(n_exon.values())} are exons of a transcript there '
        f'(background {sum(back)} of {len(back)} moved positions) -> {a.out}.partialcopies.tsv')


def selftest():
    import pysam
    assert deep([(0, 100), (10, 90), (20, 200), (300, 400)]) == [[20, 90]]
    assert plain('acgtACGaTTTTc') == 4 and plain('acg') == 0 and group([(0, 10), (5000, 5010), (20000, 20010)]) == [[(0, 10), (5000, 5010)], [(20000, 20010)]]
    g = ['c1', 1000, 2000, '+', 'G']
    rec = lambda c, s: [(c, f'r{i}', False, [(s, s + 200)]) for i in range(4)]
    P = places(rec('c2', 500) + rec('c1', 9000) + rec('c1', 90000), g, 4)
    assert [(p['contig'], p['start'], p['reads'], p['through']) for p in P] == [('c2', 500, 4, False), ('c1', 9000, 4, True), ('c1', 90000, 4, False)], P
    over = [('c1', f't{i}', False, [(1500, 1900), (90000, 90100)]) for i in range(3)]          # one alignment over gene and place
    assert all(p['through'] for p in places(over + rec('c1', 90000), g, 7))
    assert places(rec('c2', 500)[:2], g, 2) == [] and places(rec('c2', 500), g, 100) == []
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, 'x.bam')
        with pysam.AlignmentFile(path, 'wb', header={'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'c', 'LN': 9000}]}) as f:
            for i in range(4):                                                                   # exon 1000-1100, intron, exon 3000-3200
                r = pysam.AlignedSegment(f.header)
                r.query_name, r.reference_id, r.reference_start, r.mapping_quality = f'r{i}', 0, 1000, 60
                r.query_sequence, r.cigarstring = 'A' * 300, '100=1900N200='
                f.write(r)
        pysam.index(path)
        assert exon((path, 'c', [(3000, 3150)], False)) == (4, 4, True)
        assert exon((path, 'c', [(3040, 3150)], False)) == (4, 0, False)                         # reads, but no splice at the edge
        assert exon((path, 'c', [(3000, 3150)], True)) == (0, 0, False) and exon((path, 'c', [(8900, 9100)], False)) is None
    print('selftest ok')


if __name__ == '__main__':
    main()
