#!/usr/bin/env python3
"""Full and partial genomic copies of named genes, from the genome alone (DNA mode; no reads).

Port of the copy search of Ren 2026 (pangenome SD genes, workflow rule extract_sequence + best_mapping filter),
Guitart 2024 (TBC1D3), Ma 2026 (NPEPPS-TBC1D3) and Dishuck 2025 (NPIP): the genomic body of a gene is aligned to a
genome with minimap2 asm20 and every good hit is a copy. Added here: hits are merged into copies, and each copy says
which of the gene's exons it carries, so a partial expansion (a copy holding only some exons) is told from a full one.
Register row 2506.

  expansions.py --fasta G.fa --annot A.gff3|gtf --genes MAPKBP1,TBC1D3 --out PREFIX [--threads N]
  -> PREFIX.expansions.tsv (one row per copy), PREFIX.expansions.summary.tsv (one row per gene)
"""
import argparse, os, re, subprocess, sys, tempfile

MIN_ID, MIN_LEN, MIN_FRAC = 0.90, 1000, 0.10      # Ren 2026 (0.10 of the gene) + SD minimum 1 kbp
GAP, QOV, FULL, EXON_ON = 5000, 0.5, 0.90, 0.5
MM2 = ['-x', 'asm20', '-c', '--secondary=yes', '-N', '10000', '--eqx', '-r', '500']  # Ren's command, -p from --secondary-ratio


def attrs(s):
    if '=' in s.split(';')[0]:
        return dict(kv.split('=', 1) for kv in s.strip().strip(';').split(';') if '=' in kv)
    return {m.group(1): m.group(2) for m in re.finditer(r'(\S+) "([^"]*)"', s)}


def read_annot(path):
    """genes: id -> [contig, start0, end, strand, name]; exons: gene id -> [(s0, e)]. GFF3 or GTF."""
    genes, tx2gene, exons = {}, {}, {}
    rows = []
    with open(path) as f:
        for ln in f:
            if ln.startswith('#'):
                continue
            c = ln.rstrip('\n').split('\t')
            if len(c) < 9:
                continue
            a = attrs(c[8])
            if c[2] in ('gene', 'pseudogene'):
                gid = a.get('ID') or a.get('gene_id')
                genes[gid] = [c[0], int(c[3]) - 1, int(c[4]), c[6],
                              a.get('gene_name') or a.get('Name') or a.get('gene') or gid]
            elif c[2] == 'exon':
                rows.append((c, a))
            elif 'Parent' in a and 'ID' in a:                      # GFF3 transcript level (mRNA, transcript, ...)
                tx2gene[a['ID']] = a['Parent']
    for c, a in rows:
        g = a.get('gene_id')
        if g is None:
            p = a.get('Parent', '').split(',')[0]
            g = tx2gene.get(p, p)
        if g in genes:
            exons.setdefault(g, []).append((int(c[3]) - 1, int(c[4])))
    return genes, exons


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def overlap(iv, s, e):
    return sum(max(0, min(e, b) - max(s, a)) for a, b in iv)


def aligned_query_bases(qs, qe, strand, cigar):
    """Query positions (0-based, forward strand) covered by = / X operations of an --eqx CIGAR."""
    out, q = [], (qs if strand == '+' else qe)
    for n, op in re.findall(r'(\d+)([=XIDMNS])', cigar):
        n = int(n)
        if op in '=XM':
            out.append((q, q + n) if strand == '+' else (q - n, q))
        if op in '=XIMS':
            q = q + n if strand == '+' else q - n
    return merge(out)


def parse_paf(lines):
    hits = []
    for ln in lines:
        c = ln.rstrip('\n').split('\t')
        tags = dict(t.split(':', 2)[0::2] for t in c[12:])
        cg = tags.get('cg', '')
        ops = {k: 0 for k in '=XID'}
        for n, op in re.findall(r'(\d+)([=XID])', cg):
            ops[op] += int(n)
        den = sum(ops.values())
        hits.append(dict(q=c[0], ql=int(c[1]), qs=int(c[2]), qe=int(c[3]), st=c[4], t=c[5], ts=int(c[7]),
                         te=int(c[8]), ident=ops['='] / den if den else 0.0,
                         qcov=aligned_query_bases(int(c[2]), int(c[3]), c[4], cg)))
    return hits


def copies_of(hits, glen, min_id=MIN_ID):
    """Kept hits of one query merged into copies (same contig + strand, gap <= GAP, no repeat of the same part)."""
    keep = [h for h in hits if h['ident'] >= min_id and
            sum(b - a for a, b in h['qcov']) >= max(MIN_LEN, MIN_FRAC * glen)]
    keep.sort(key=lambda h: (h['t'], h['st'], h['ts']))
    copies = []
    for h in keep:
        c = copies[-1] if copies else None
        hl = sum(b - a for a, b in h['qcov'])
        if (c and c['t'] == h['t'] and c['st'] == h['st'] and h['ts'] - c['te'] <= GAP and
                sum(overlap(c['qcov'], a, b) for a, b in h['qcov']) < QOV * min(hl, sum(b - a for a, b in c['qcov']))):
            c['te'] = max(c['te'], h['te'])
            c['qcov'] = merge(c['qcov'] + h['qcov'])
            c['ident'] = min(c['ident'], h['ident'])
            c['n'] += 1
        else:
            copies.append(dict(t=h['t'], st=h['st'], ts=h['ts'], te=h['te'], qcov=list(h['qcov']), ident=h['ident'], n=1))
    return copies


def classify(copy, gene, exons_q, glen):
    """exons_q: the gene's exons in query coordinates, numbered 1.. in transcript order."""
    present = [i for i, (a, b) in enumerate(exons_q, 1) if overlap(copy['qcov'], a, b) >= EXON_ON * (b - a)]
    cover = sum(b - a for a, b in copy['qcov']) / glen
    if copy['t'] == gene[0] and copy['ts'] < gene[2] and copy['te'] > gene[1]:
        k = 'self'
    elif not present:
        k = 'no_exon'
    else:
        k = 'full' if cover >= FULL else 'partial'
    return k, cover, present


def ranges(nums):
    out, i = [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        out.append(str(nums[i]) if i == j else f'{nums[i]}-{nums[j]}')
        i = j + 1
    return ','.join(out) or '-'


def selftest():
    assert merge([(5, 9), (1, 3), (2, 6)]) == [[1, 9]]
    assert aligned_query_bases(10, 30, '+', '5=1X2I3D12=') == [[10, 16], [18, 30]]
    assert aligned_query_bases(10, 30, '-', '5=2I13=') == [[10, 23], [25, 30]]
    h = parse_paf(['q\t100\t0\t50\t+\tt\t1000\t10\t60\t48\t50\t0\tcg:Z:48=2X'])[0]
    assert abs(h['ident'] - 0.96) < 1e-9 and h['qcov'] == [[0, 50]]
    mk = lambda t, ts, qs, qe: dict(t=t, st='+', ts=ts, te=ts + qe - qs, qcov=[[qs, qe]], ident=0.95)
    # two pieces of one copy (gap 2 kb, different parts) merge; a repeat of the same part 3 kb on is a new copy
    cs = copies_of([mk('c', 0, 0, 4000), mk('c', 6000, 4000, 9000), mk('c', 12000, 0, 4000)], 10000)
    assert len(cs) == 2 and cs[0]['qcov'] == [[0, 9000]], cs
    gene = ['g', 50000, 60000, '+', 'G']
    ex = [(0, 500), (5000, 5500), (9500, 10000)]
    assert classify(cs[0], gene, ex, 10000)[0] == 'full' and classify(cs[1], gene, ex, 10000)[2] == [1]
    assert classify(dict(t='g', ts=49000, te=61000, qcov=[[0, 10000]]), gene, ex, 10000)[0] == 'self'
    assert classify(dict(t='c', ts=0, te=900, qcov=[[1000, 4000]]), gene, ex, 10000)[0] == 'no_exon'
    assert ranges([1, 2, 3, 5, 7, 8]) == '1-3,5,7-8'
    print('selftest ok')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--fasta'); ap.add_argument('--annot'); ap.add_argument('--genes')
    ap.add_argument('--out'); ap.add_argument('--threads', default='4')
    ap.add_argument('--secondary-ratio', default='0.001', help='minimap2 -p (default 0.001 = Ma 2026, keeps small partial copies; user 2026-12-19, row 2509; 0.3 = Ren 2026)')
    ap.add_argument('--min-identity', type=float, default=MIN_ID, help='hit identity floor (default 0.90; 0.80 reaches older copies)'); ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        return selftest()
    if not (a.fasta and a.annot and a.genes and a.out):
        ap.error('--fasta, --annot, --genes and --out are required')
    if not os.path.exists(a.fasta + '.fai'):
        sys.exit(f'[expansions] {a.fasta}.fai missing: run samtools faidx {a.fasta}')
    genes, exons = read_annot(a.annot)
    want = [g.strip() for g in a.genes.split(',') if g.strip()]
    q = {}                                              # query id -> (gene record, exons in query coordinates)
    for name in want:
        ids = [gid for gid, g in genes.items() if g[4] == name]
        if not ids:
            print(f'[expansions] WARNING: no gene named {name} in {a.annot}', file=sys.stderr)
        for gid in ids:
            g = genes[gid]
            qid = f'{name}|{g[0]}:{g[1] + 1}-{g[2]}'
            ex = [(s - g[1], e - g[1]) if g[3] != '-' else (g[2] - e, g[2] - s) for s, e in merge(exons.get(gid, []))]
            q[qid] = (g, sorted(ex))
    if not q:
        sys.exit('[expansions] none of the genes is in the annotation')
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(a.out))) as tmp:
        fa = os.path.join(tmp, 'q.fa')
        with open(fa, 'w') as f:
            for qid, (g, _) in q.items():
                seq = subprocess.run(['samtools', 'faidx', a.fasta, f'{g[0]}:{g[1] + 1}-{g[2]}'] +
                                     (['-i'] if g[3] == '-' else []), check=True, capture_output=True, text=True).stdout
                f.write(f'>{qid}\n' + ''.join(seq.split('\n')[1:]) + '\n')
        paf = subprocess.run(['minimap2', *MM2, '-p', a.secondary_ratio, '-t', a.threads, a.fasta, fa], check=True,
                             capture_output=True, text=True).stdout
    with open(a.out + '.expansions.paf', 'w') as f:      # kept: the decision step can be rerun without minimap2
        f.write(paf)
    hits = parse_paf(paf.splitlines())
    gl = [(g[0], g[1], g[2], g[4]) for g in genes.values()]
    rows, summ = [], []
    for qid, (g, ex) in q.items():
        glen = g[2] - g[1]
        cs = copies_of([h for h in hits if h['q'] == qid], glen, a.min_identity)
        n = {'self': 0, 'full': 0, 'partial': 0, 'no_exon': 0, 'unannotated': 0}
        for c in cs:
            k, cover, present = classify(c, g, ex, glen)
            over = sorted({nm for t, s, e, nm in gl if t == c['t'] and s < c['te'] and e > c['ts']})
            n[k] += 1
            n['unannotated'] += (k in ('full', 'partial') and not over)
            rows.append([g[4], qid, c['t'], c['ts'], c['te'], c['st'], k, f'{cover:.3f}', f'{c["ident"]:.4f}',
                         f'{len(present)}/{len(ex)}', ranges(present), c['n'], ','.join(over) or 'unannotated'])
        summ.append([g[4], qid, glen, len(ex), n['self'], n['full'], n['partial'], n['unannotated'], n['no_exon']])
    with open(a.out + '.expansions.tsv', 'w') as f:
        f.write('gene\tquery\tcontig\tstart\tend\tstrand\tclass\tquery_cover\tmin_identity\texons_present\texons'
                '\thits\tannotated_genes\n')
        for r in sorted(rows, key=lambda r: (r[0], r[1], r[2], r[3])):
            f.write('\t'.join(map(str, r)) + '\n')
    with open(a.out + '.expansions.summary.tsv', 'w') as f:
        f.write('gene\tquery\tgene_bp\texons\tself\tfull_copies\tpartial_copies\tunannotated_copies\tno_exon_fragments\n')
        for r in summ:
            f.write('\t'.join(map(str, r)) + '\n')
    print(f'[expansions] {len(q)} queries, {len(rows)} copies -> {a.out}.expansions.tsv', file=sys.stderr)


if __name__ == '__main__':
    main()
