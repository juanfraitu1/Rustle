#!/usr/bin/env python3
"""Do annotated proteins align to the unexplained places of places_repeats.py (register 2549)?

    places_proteins.py blocks REPEATS.tsv BAM OUT.blocks.tsv           aligned blocks of the secondary alignments inside each place (band > 50 ms)
    places_proteins.py repeats OUT.blocks.tsv RMSK.bed SD.bed[,SD.bed] [SATELLITE.bed]    repeat classes of row 2539 on the blocks, not the span
    places_proteins.py proteins REFSEQ.gff GENOME.fa OUT                -> OUT.faa (longest protein per gene), OUT.genes.tsv, OUT.cds.bed
    places_proteins.py mask REFSEQ.gff OUT RMSK.bed                     -> OUT.masked.faa: residues on RepeatMasker annotations become X (register 2549b)
    places_proteins.py fasta OUT.blocks.tsv GENOME.fa > targets.fa      unexplained places (P|...) and the spans 1 Mb downstream (C|...)
    places_proteins.py judge OUT.blocks.tsv HITS.paf OUT.genes.tsv OUT.cds.bed BAM HGNC.tsv OUT.hits.tsv > report
    places_proteins.py --selftest

HITS.paf: miniprot --outc 0 --outs 0 -N 1000 --outn 1000 targets.fa OUT.faa. Hit = >= 30 aligned amino acids, identity >= 0.50, coding
blocks overlapping the place's aligned blocks by >= 50 bases; best hit = highest ms. Intact = no frameshift and no in-frame stop;
full = >= 0.90 of the protein aligned."""
import sys, os, re, collections, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from places_repeats import Cover, ORDER, tracks
SHIFT = 1000000; MIN_AA, MIN_ID, MIN_OV, FULL = 30, 0.50, 50, 0.90

def merge(v):
    o = []
    for a, b in sorted(v):
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return o

def overlap(x, y): return sum(max(0, min(b, d) - max(a, c)) for a, b in x for c, d in y)   # shortcut: quadratic, fine for tens of blocks

def read_blocks(path):
    for l in list(open(path))[1:]:
        f = l.rstrip('\n').split('\t'); yield f[0], int(f[1]), int(f[2]), f[3], f[4], [tuple(map(int, x.split('-'))) for x in f[5].split(',') if x]

def blocks(rep, bam, out):
    import pysam
    B = pysam.AlignmentFile(bam)
    with open(out, 'w') as w:
        w.write('chrom\tstart\tend\tband\tclass\tblocks\n')
        for l in list(open(rep))[1:]:
            f = l.split('\t'); c, a, b = f[0], int(f[1]), int(f[2])
            if f[3] not in ('51-200', '>200'): continue
            v = [x for r in B.fetch(c, a, b) if r.flag & 0x904 == 0x100 and r.reference_start >= a and r.reference_end <= b for x in r.get_blocks()]
            w.write('\t'.join(f[:5]) + '\t' + ','.join(f'{x}-{y}' for x, y in merge(v)) + '\n')

def repeats(path, *tr):
    T, ends = tracks(*tr); n = collections.Counter(); ctl = collections.Counter(); nc = 0; cross = collections.Counter()
    def kl(c, bl):
        tot = max(1, sum(y - x for x, y in bl))
        return next((k for k in ORDER if sum(T[k].bases(c, x, y) for x, y in bl) / tot >= 0.5), 'unexplained')
    for c, a, b, band, k0, bl in read_blocks(path):
        if not bl: n['no_blocks'] += 1; continue
        k = kl(c, bl); n[k] += 1; cross[k0, k] += 1
        if b + SHIFT <= ends[c]: ctl[kl(c, [(x + SHIFT, y + SHIFT) for x, y in bl])] += 1; nc += 1
    N = sum(cross.values()); span = collections.Counter()
    for (k0, k), v in cross.items(): span[k0] += v
    print(f'## {path}: {N} unannotated places in band > 50 ms with blocks ({n["no_blocks"]} without)')
    print('class\tspan_share\tblock_share\tmove\tcontrol_block_share')
    for k in ORDER + ('unexplained',): print(f'{k}\t{span[k] / N:.3f}\t{n[k] / N:.3f}\t{(n[k] - span[k]) / N:+.3f}\t{ctl[k] / max(1, nc):.3f}')
    print(f'unexplained by span that stay unexplained on blocks: {cross["unexplained", "unexplained"]} of {span["unexplained"]}')

def attr(s, k):
    m = re.search(r'(?:^|;)' + k + r'=([^;\n]*)', s); return m.group(1) if m else ''

def proteins(gff, genome, out):
    T = {}                                                       # transcript -> [gene, protein, product, chrom, start, end]
    with open(out + '.cds.bed', 'w') as w:
        for l in open(gff):
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'CDS':
                w.write(f'{f[0]}\t{int(f[3]) - 1}\t{f[4]}\n'); t = T.setdefault(attr(f[8], 'Parent'), [attr(f[8], 'gene'), attr(f[8], 'protein_id'), attr(f[8], 'product').replace('%2C', ','), f[0], 1 << 60, 0])
                t[4] = min(t[4], int(f[3]) - 1); t[5] = max(t[5], int(f[4]))
    subprocess.run(['gffread', '-C', '-y', out + '.all.faa', '-g', genome, gff], check=True)
    best = {}; name = None
    for l in open(out + '.all.faa'):
        if l[0] == '>': name = l[1:].split()[0]; seq = best.setdefault('\0' + name, [])
        else: seq.append(l.strip())
    S = {k[1:]: ''.join(v).rstrip('.*') for k, v in best.items()}; best = {}
    for t, s in S.items():
        if t in T and T[t][0] and '.' not in s and '*' not in s and len(s) > len(best.get(T[t][0], ('', ''))[1]): best[T[t][0]] = (t, s)
    with open(out + '.faa', 'w') as w, open(out + '.genes.tsv', 'w') as g:
        g.write('id\tgene\tprotein\tproduct\tchrom\tstart\tend\tlength\n')
        for i, (gene, (t, s)) in enumerate(sorted(best.items())):
            w.write(f'>g{i}\n{s}\n'); g.write('\t'.join([f'g{i}'] + [str(x) for x in T[t]] + [str(len(s))]) + '\n')
    os.remove(out + '.all.faa'); print(f'{len(best)} genes with a protein', file=sys.stderr)

def mask_seq(seq, cds, strand, rep, chrom):
    """X for every residue whose codon's middle base lies in a repeat; None when the CDS length does not fit the protein"""
    pos = [x for a, b in sorted(cds) for x in range(a, b)]
    if strand == '-': pos.reverse()
    if not 0 <= len(pos) // 3 - len(seq) <= 1: return None        # the stop codon is in the CDS, not in the protein
    return ''.join('X' if rep.bases(chrom, pos[3 * i + 1], pos[3 * i + 1] + 1) else r for i, r in enumerate(seq))

def mask(gff, out, rmsk):                                        # OUT.faa + OUT.genes.tsv -> OUT.masked.faa (register 2549b)
    by = {f[0]: f for f in (l.rstrip('\n').split('\t') for l in list(open(out + '.genes.tsv'))[1:])}; rep = Cover(); cds = collections.defaultdict(list); strand = {}
    G = collections.defaultdict(list)                            # one protein id can serve several genes
    for f in by.values(): G[f[2]].append(f)
    for l in open(rmsk): f = l.split('\t'); rep.add(f[0], int(f[1]), int(f[2]))
    rep.done()
    for l in open(gff):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'CDS':
            for g in G.get(attr(f[8], 'protein_id'), ()):
                if g[4] == f[0] and int(g[5]) <= int(f[3]) - 1 and int(f[4]) <= int(g[6]): cds[g[0]].append((int(f[3]) - 1, int(f[4]))); strand[g[0]] = f[6]
    n = collections.Counter(); name = None
    with open(out + '.masked.faa', 'w') as w:
        for l in open(out + '.faa'):
            if l[0] == '>': name = l[1:].strip(); continue
            s = mask_seq(l.strip(), cds[name], strand.get(name, '+'), rep, by[name][4]); n['proteins'] += 1
            if s is None: n['length_misfit_dropped'] += 1; continue
            n['residues'] += len(s); n['masked'] += s.count('X'); n['any_masked'] += 'X' in s
            if len(s) - s.count('X') < MIN_AA: n['under_30_unmasked_dropped'] += 1; continue
            w.write(f'>{name}\n{s}\n'); n['kept'] += 1
    print(out, dict(n), file=sys.stderr)

def fasta(path, genome):
    import pysam
    F = pysam.FastaFile(genome)
    for c, a, b, band, k, bl in read_blocks(path):
        if k != 'unexplained' or not bl: continue
        print(f'>P|{c}|{a}|{b}\n{F.fetch(c, a, b)}')
        if b + SHIFT <= F.get_reference_length(c): print(f'>C|{c}|{a}|{b}\n{F.fetch(c, a + SHIFT, b + SHIFT)}')

def coding(tlen, ts, te, strand, cg):
    """miniprot cg -> (coding blocks in target coordinates, aligned amino acids); M / D 3 bases per unit, G / F / N / U / V 1"""
    bl = []; aa = 0; p = 0; ops = re.findall(r'(\d+)([MIDFGNUV])', cg)
    for n, o in ops:
        n = int(n); step = n * 3 if o in 'MD' else 0 if o == 'I' else n
        if o == 'M': aa += n; bl.append((p, p + step))
        elif o in 'UV': aa += 1
        p += step
    assert p == te - ts, (p, te - ts, cg)
    return merge([(ts + a, ts + b) if strand == '+' else (te - b, te - a) for a, b in bl]), aa

def judge(bpath, paf, genes, cds, bam, hgnc, out):
    import pysam
    P = {(c, a, b): bl for c, a, b, band, k, bl in read_blocks(bpath) if k == 'unexplained' and bl}
    G = {f[0]: f for f in (l.rstrip('\n').split('\t') for l in list(open(genes))[1:])}
    C = Cover()
    for l in open(cds): f = l.split('\t'); C.add(f[0], int(f[1]), int(f[2]))
    C.done(); grp = {}
    for l in list(open(hgnc))[1:]: f = l.split('\t'); grp[f[1]] = f[11].strip('"').split('|')[0]
    best = {}; nctl = 0; bad = 0
    for l in open(paf):
        f = l.rstrip('\n').split('\t')
        if len(f) < 12 or l[0] == '#': continue
        kind, c, a, b = f[5].split('|'); a = int(a); b = int(b); tag = dict(x.split(':', 2)[::2] for x in f[12:])
        try: bl, aa = coding(int(f[6]), int(f[7]), int(f[8]), f[4], tag['cg'])
        except AssertionError: bad += 1; continue
        if aa < MIN_AA or int(f[9]) / max(1, int(f[10])) < MIN_ID: continue
        bl = [(x + a, y + a) for x, y in bl]                      # the control's blocks are the place's, moved with the span, so local overlap is the same
        if overlap(bl, P[c, a, b]) < MIN_OV: continue
        key = (kind, c, a, b); ms = int(tag['ms'])
        if key not in best or ms > best[key][0]: best[key] = (ms, f[0], aa, int(tag.get('fs', 0)) + int(tag.get('st', 0)), int(f[9]) / int(f[10]))
    B = pysam.AlignmentFile(bam); prim = {}
    def primaries(g):                                            # >= 3 primary alignments on the gene's RefSeq locus
        if g not in prim:
            n = 0
            for r in B.fetch(G[g][4], int(G[g][5]), int(G[g][6])):
                n += not r.flag & 0x904
                if n >= 3: break
            prim[g] = n >= 3
        return prim[g]
    n = collections.Counter(); fam = collections.Counter(); sym = collections.Counter(); ctl_ok = 0
    with open(out, 'w') as w:
        w.write('chrom\tstart\tend\thit_gene\tprotein\tproduct\tfamily\taligned_aa\tprotein_cover\tidentity\tframe\trefseq_coding\tgene_primaries_elsewhere\tcontrol_hit\n')
        for (c, a, b), bl in sorted(P.items()):
            n['places'] += 1; rc = any(C.bases(c, x, y) for x, y in bl); n['refseq_coding'] += rc
            has_ctl = ('C', c, a, b) in best; h = best.get(('P', c, a, b)); row = ['', '', '', '', '', '', '', '', str(int(rc)), '', str(int(has_ctl))]
            if h:
                ms, g, aa, dis, idn = h; g = G[g]; cov = aa / int(g[7]); full = cov >= FULL; here = g[4] == c and int(g[5]) < b and a < int(g[6])
                el = (not here) and primaries(g[0]); f = grp.get(g[1]) or g[3]
                n['hit'] += 1; n['intact' if not dis else 'disrupted'] += 1; n['full' if full else 'partial'] += 1; n['candidate'] += (not dis) and full; n['candidate_not_refseq'] += (not dis) and full and not rc
                if not rc: n['hit_not_refseq'] += 1; n['elsewhere'] += el; n['partial_elsewhere'] += el and not full; fam[f] += 1; sym[g[1]] += 1
                row = [g[1], g[2], g[3], f, str(aa), f'{cov:.3f}', f'{idn:.3f}', 'disrupted' if dis else 'intact', str(int(rc)), str(int(el)), str(int(has_ctl))]
            w.write('\t'.join([c, str(a), str(b)] + row) + '\n')
    N = n['places']; sh = lambda x, y: f'{x} of {y} = {x / y:.3f}' if y else f'{x} of 0'
    nctl_all = sum(1 for l in open(paf.replace('.paf', '.fa')) if l.startswith('>C|')) if os.path.exists(paf.replace('.paf', '.fa')) else 0
    nctl = sum(k[0] == 'C' for k in best)
    print(f'## {bpath}: {N} unexplained places with blocks; {bad} PAF lines with an unreadable cg')
    print('protein hit\t' + sh(n['hit'], N)); print('control hit\t' + sh(nctl, nctl_all))
    print('no hit\t' + sh(N - n['hit'], N))
    print('intact frame\t' + sh(n['intact'], N)); print('frame disrupted\t' + sh(n['disrupted'], N))
    print('full (>= 0.90 of the protein)\t' + sh(n['full'], N)); print('partial\t' + sh(n['partial'], N))
    print('candidate (intact and full)\t' + sh(n['candidate'], N)); print('candidate off RefSeq CDS\t' + sh(n['candidate_not_refseq'], N))
    print('aligned blocks on a RefSeq CDS\t' + sh(n['refseq_coding'], N))
    print('hit gene has primaries elsewhere (hits off RefSeq CDS)\t' + sh(n['elsewhere'], n['hit_not_refseq']))
    print('  of which partial copies\t' + sh(n['partial_elsewhere'], n['elsewhere']))
    print('top families\t' + '; '.join(f'{k} {v}' for k, v in fam.most_common(15))); print('top genes\t' + '; '.join(f'{k} {v}' for k, v in sym.most_common(15)))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']:
        assert merge([(5, 9), (0, 6), (20, 30)]) == [[0, 9], [20, 30]] and overlap([(0, 10)], [(5, 20), (8, 9)]) == 6
        bl, aa = coding(1000, 100, 100 + 30 + 50 + 3 + 60 + 2, '+', '10M50N1D20M2F3I'); assert aa == 30 and bl == [[100, 130], [183, 243]], bl
        bl, aa = coding(1000, 100, 190, '-', '10M30U10M'); assert aa == 21 and bl == [[100, 130], [160, 190]], bl
        assert attr('ID=x;gene=AB1;product=a%2Cb', 'gene') == 'AB1' and attr('ID=x', 'gene') == ''
        c = Cover(); c.add('a', 3, 6); c.done()
        assert mask_seq('MKL', [(0, 12)], '+', c, 'a') == 'MXL' and mask_seq('MKL', [(0, 12)], '-', c, 'a') == 'MKX' and mask_seq('MKLAAAA', [(0, 12)], '+', c, 'a') is None
        print('places_proteins selftest ok')
    else: {'blocks': blocks, 'repeats': repeats, 'mask': mask, 'proteins': proteins, 'fasta': fasta, 'judge': judge}[a[0]](*a[1:])
