#!/usr/bin/env python3
"""xlift: an assembled transcriptome moved to another species' genome, and compared with that species' transcriptome
(register 2526; opt-in, changes no pipeline product). No annotation is read; built on minilift (= Liftoff's core),
bench/pan_graph/gene_graph.py and graph_compare.py.

    xlift.py lift A.gtf A.fa B.fa OUT [--threads N] [--index B.mmi] [--bin DIR] [--copies]
        -> OUT.lifted.gtf          A's transcripts in B's coordinates (attributes kept, + lifted_from / lift_coverage / lift_identity)
           OUT.lift.tsv            per transcript: lifted or not, is the intron chain kept, splice sites in A and at the lifted place
           OUT.lift.introns.tsv    per intron of A: its place in B, GT / GC .. AG in A and in B, reads using it, reads spanning it
           --copies (register 2530; needs the Rust minilift): every other placement of a gene reaching identity 0.9 too
           -> OUT.copies.gtf (transcripts named ID@N), OUT.copies.introns.tsv; the products above stay the first placement
    xlift.py compare OUT B.gtf [--bam B.bam] [--boundary A.gtf,A.fa,B.fa] [--threads N]   (after lift; B.gtf = B's own assembly; the two splice graphs in one coordinate system)
        -> OUT.xcmp.junctions.tsv  per lifted junction: shared | lacks | not_judged | no_site
           OUT.xcmp.transcripts.tsv, OUT.xcmp.summary.tsv
           --bam (register 2530; B's aligned reads, pysam): column b_primary_reads = primary alignments with exactly that intron
           (table kept as OUT.target_introns.tsv), and a `lacks` junction that the reads carry is no longer `lacks`:
           dropped (>= 2 reads: B's assembly left it out) | weak (1 read) | shifted (no read, >= 2 reads within 10 bases at both ends)
           --boundary (register 2536b; minimap2): each remaining `lacks` junction is checked against a spliced alignment of A's
           transcript (the one with the most reads that has the junction) to B's genome around its lift; column `boundary` =
           agrees | moved | no_intron | unaligned, and `lacks` becomes `moved` when the alignment puts the intron elsewhere or
           has none there: the lift's exon boundary, not B's splicing, made the call (34 of 573 well-supported calls on three ape pairs)
    xlift.py merge OUT PREFIX [PREFIX...] [--min K]   (register 2530; each PREFIX = the OUT of a lift from another species to the SAME genome)
        -> OUT.estimate.gtf: every multi-exon intron chain lifted whole with all its sites, once, with `sources "n"` = how many
           of the lifts carry it and `from "1,3"` = which (order of the arguments); --min K keeps chains with n >= K (default 1)
    xlift.py graphs A.gtf A.fa B.fa OUT [B.gtf] [--only GENE,...] [--max N] [--threads N]
        (after lift; minimap2, samtools, seqwish, vg on PATH) -> OUT.graphs/GENE/ = one variation graph of A's locus and
        the place the gene was lifted to in B, A's transcripts and B's assembled transcripts as paths: g2g.tsv = graph to graph;
        without B.gtf the B locus is a bare path and g2s.tsv / g2s.gtf carry A's junctions onto it = graph to genome.
        OUT.graphs.junctions.tsv: per junction of A where the graph carries it in B, and whether the lift put it at the same place.
        Default: the first 300 lifted multi-exon genes by md5 of the gene id (--max 0 = all).
    xlift.py famgraphs PREFIX A.fa TARGET.fa A.gtf OUT [TARGET.gtf] [--species SPECIES.tsv] [--only FAM,...] [--max-copies N] [--threads N]
        (after lift on the same PREFIX; minimap2, samtools, seqwish, vg on PATH; pysam) -> OUT.xlift.famgraphs/FAMILY/ =
        the family's copies (REF paths, whole isoforms as paths, `vg rna`), the places the family's genes lifted to in the
        target genome (TGT paths; with TARGET.gtf the target's own assembled transcripts inside each place join as paths)
        and, with PREFIX.hap.vcf, each copy's two haplotypes as exact-tied paths (HAP1: / HAP2:): the family graph of the
        `graph` stage turned into a transcriptome VG spanning both genomes. No read is aligned. Per family also:
        g2g.tsv (junction / chain carrying between every pair of copy, place and HAP paths; a HAP row's junction
        columns are 0 - an exact tie carries nothing), isoforms.tsv (each source isoform x each TGT place:
        junctions carried, chain kept), carried.tsv (each PSV / ALLELE / MIXED site of the copies x each TGT place: which
        allele the place spells) and places.tsv (each TGT place: best identity to each copy). Families above --max-copies
        (default 100; the pair tables grow with the square) keep a note and their places.tsv only.
        Reads PREFIX.fam.copies.tsv, PREFIX.hap.vcf (optional), PREFIX.xlift.lifted.gtf (+ .copies.gtf when lift ran
        --copies); changes no product of either run.
    xlift.py --selftest
lift, compare and merge run in `annot_utils xlift` (src/xlift.rs, same bytes, register 2551) when that binary is found
($RUSTLE_ANNOT_UTILS_BIN, --bin DIR, $RUSTLE_BIN, PATH; lift also needs the Rust minilift); RUSTLE_XLIFT_PYTHON=1 = this
script, which stays the readable reference and the fallback.

Depth rule of `compare` (register 2317, constant not refit): for a junction j of A with a GT / GC .. AG site at its place in B,
  share    = A's reads using j / A's reads of transcripts whose span contains the intron
  expected = share x B's reads of transcripts whose span contains the lifted intron
B `lacks` j only when expected >= 8; below that nothing is said (`not_judged`). Reads = the `reads` attribute of the
transcript lines (1 per transcript when a GTF has none).
shortcut: the lift places each gene once, so in a multi-copy family the place can be another copy; read `lacks` there as
"this copy", not "this species". Use minilift --copies + the families stage when copies are the question.
shortcut: DNA-level alignment of whole gene spans (minimap2), good to ape-like distance; a protein or spliced-alignment
lift is the upgrade for distant species.
shortcut: `graphs` scans a contig's exons per gene (gene_graph.locus); index them before running every gene of a genome."""
import sys, os, re, subprocess, collections, hashlib, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
E0, BIN = 8.0, 50000
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

def read_gtf(p):                                                # transcript -> dict(c, strand, gene, reads, attrs, ex [(start0, end)])
    T = {}
    for l in open(p):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('transcript', 'exon'): continue
        m = re.search(r'transcript_id "([^"]+)"', f[8])
        if not m: continue
        x = T.setdefault(m.group(1), dict(c=f[0], strand=f[6], gene=m.group(1), reads=1.0, attrs='', ex=[]))
        g = re.search(r'gene_id "([^"]+)"', f[8])
        if g: x['gene'] = g.group(1)
        if f[2] == 'exon': x['ex'].append((int(f[3]) - 1, int(f[4])))
        else:
            x['attrs'] = f[8]; r = re.search(r'reads "([^"]+)"', f[8])
            if r: x['reads'] = float(r.group(1))
    for x in T.values(): x['ex'].sort()
    return {t: x for t, x in T.items() if x['ex']}

def genes_of(T):                                                # gene key -> transcripts; a gene id on two contigs / strands is split
    G, place = collections.defaultdict(list), collections.defaultdict(list)
    for t, x in T.items():
        k = (x['c'], x['strand'])
        if k not in place[x['gene']]: place[x['gene']].append(k)
        i = place[x['gene']].index(k); G[x['gene'] if i == 0 else f"{x['gene']}.{i + 1}"].append(t)
    return G

introns = lambda ex: [(a[1], b[0]) for a, b in zip(ex, ex[1:])]

class Span:                                                     # reads of the transcripts whose span contains an interval, same strand
    def __init__(self, T):
        self.b = collections.defaultdict(list)
        for x in T.values():
            s, e = x['ex'][0][0], x['ex'][-1][1]
            for k in range(s // BIN, e // BIN + 1): self.b[(x['c'], x['strand'], k)].append((s, e, x['reads']))
    def depth(self, c, strand, s, e):
        return sum(r for a, b, r in self.b.get((c, strand, s // BIN), ()) if a <= s and b >= e)

def site(fa, c, strand, s, e):                                  # GT / GC .. AG at intron (start0, end)
    d, a = fa.fetch(c, s, s + 2).upper(), fa.fetch(c, e - 2, e).upper()
    ok = lambda d, a: d in ('GT', 'GC') and a == 'AG'
    rev = ok(a.translate(COMP)[::-1], d.translate(COMP)[::-1])
    return int(ok(d, a) if strand == '+' else rev if strand == '-' else ok(d, a) or rev)

def minilift_cmd(bindir):
    for p in ([os.path.join(bindir, 'minilift')] if bindir else []) + [os.path.join(os.environ.get('RUSTLE_BIN', ''), 'minilift'), shutil.which('minilift') or '']:
        if p and os.path.isfile(p) and os.access(p, os.X_OK): return [p]
    return [sys.executable, os.path.join(HERE, 'minilift.py')]  # the readable Python version, same output

def write(p, head, rows):
    with open(p + '.tmp', 'w') as f:
        f.write(head + '\n'); f.writelines('\t'.join(map(str, r)) + '\n' for r in rows)
    os.replace(p + '.tmp', p)

def to_gff3(T, G, path):                                        # numeric ids: any transcript name is safe in GFF3
    gid, tid = {}, {}
    with open(path, 'w') as f:
        for n, (g, ts) in enumerate(G.items()):
            x = T[ts[0]]; st = x['strand'] if x['strand'] in '+-' else '+'; gid[f'G{n}'] = g
            f.write(f"{x['c']}\txlift\tgene\t{min(T[t]['ex'][0][0] for t in ts) + 1}\t{max(T[t]['ex'][-1][1] for t in ts)}\t.\t{st}\t.\tID=G{n}\n")
            for t in ts:
                k = f'T{len(tid)}'; tid[k] = t; ex = T[t]['ex']
                f.write(f"{x['c']}\txlift\ttranscript\t{ex[0][0] + 1}\t{ex[-1][1]}\t.\t{st}\t.\tID={k};Parent=G{n}\n")
                for i, (s, e) in enumerate(ex): f.write(f"{x['c']}\txlift\texon\t{s + 1}\t{e}\t.\t{st}\t.\tID={k}.e{i};Parent={k}\n")
    return gid, tid

def from_gff3(path, tid):                                       # lifted GFF3 -> {transcript: (contig, strand, exons)}, {gene id G..: (coverage, identity)}; extra copies (minilift --copies: ids end _N) under (transcript, N)
    L, Q = {}, {}
    def key(p):
        if p in tid: return tid[p]
        b, _, n = (p or '').rpartition('_')
        return (tid[b], int(n)) if b in tid and n.isdigit() else None
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or l[0] == '#': continue
        a = dict(kv.split('=', 1) for kv in f[8].split(';') if '=' in kv)
        if f[2] == 'gene': Q[a['ID']] = (a.get('coverage', ''), a.get('sequence_ID', ''))
        elif f[2] == 'exon' and key(a.get('Parent')) is not None: L.setdefault(key(a['Parent']), (f[0], f[6], []))[2].append((int(f[3]) - 1, int(f[4])))
    for v in L.values(): v[2].sort()
    return L, Q

def lift(a_gtf, a_fa, b_fa, out, threads=4, index=None, bindir=None, copies=False):
    import pysam
    T = read_gtf(a_gtf); G = genes_of(T); gene = {t: g for g, ts in G.items() for t in ts}
    gid, tid = to_gff3(T, G, out + '.src.gff3'); gnum = {g: k for k, g in gid.items()}
    cmd = minilift_cmd(bindir) + ['lift', a_fa, out + '.src.gff3', b_fa, out + '.lifted.gff3', '--threads', str(threads)] + (['--index', index] if index else []) + (['--copies'] if copies else [])
    if copies and cmd[0] == sys.executable: sys.exit('xlift: --copies needs the Rust minilift (--bin DIR or RUSTLE_BIN)')
    r = subprocess.run(cmd, stdout=open(out + '.lift.log', 'w'), stderr=subprocess.STDOUT)
    if r.returncode: sys.exit(f'xlift: minilift failed (see {out}.lift.log)')
    L, Q = from_gff3(out + '.lifted.gff3', tid); A, B = pysam.FastaFile(a_fa), pysam.FastaFile(b_fa)
    span = Span(T); rows, I = [], {}
    def placed(x, c, raw, lx):                                  # -> B's strand, chain kept, [(A intron, B intron, site in B)]
        st = raw if x['strand'] in '+-' else '.'; ia, ib = introns(x['ex']), introns(lx)   # a gene can land on the other strand
        kept = int(len(lx) == len(x['ex']) and all(e > s for s, e in ib))
        flip = raw != (x['strand'] if x['strand'] in '+-' else '+')   # exon order along the genome is reversed
        pr = list(zip(ia, ib[::-1] if flip else ib)) if kept else []
        return st, kept, [(pa, pb, site(B, c, st, pb[0], pb[1])) for pa, pb in pr]
    X = {k: v for k, v in L.items() if isinstance(k, tuple)}
    if copies:
        crow = []
        with open(out + '.copies.gtf.tmp', 'w') as f:
            for (t, n), (c, raw, lx) in sorted(X.items()):
                x = T[t]; st, kept, pr = placed(x, c, raw, lx)
                f.write(f'{c}\txlift\ttranscript\t{lx[0][0] + 1}\t{lx[-1][1]}\t.\t{st}\t.\tgene_id "{gene[t]}@{n}"; transcript_id "{t}@{n}"; copy "{n}"; reads "{x["reads"]:g}"; chain_kept "{kept}"; sites_kept "{int(kept and all(q for _, _, q in pr))}";\n')
                for s, e in lx: f.write(f'{c}\txlift\texon\t{s + 1}\t{e}\t.\t{st}\t.\tgene_id "{gene[t]}@{n}"; transcript_id "{t}@{n}";\n')
                crow += [(x['c'], x['strand'], pa[0], pa[1], c, st, pb[0], pb[1], q, n, gene[t]) for pa, pb, q in pr]
        os.replace(out + '.copies.gtf.tmp', out + '.copies.gtf')
        write(out + '.copies.introns.tsv', 'a_contig\ta_strand\ta_start\ta_end\tb_contig\tb_strand\tb_start\tb_end\tsite_b\tcopy\ta_gene', sorted(set(crow)))
    with open(out + '.lifted.gtf.tmp', 'w') as f:
        for t, x in T.items():
            ex = x['ex']; src = f"{x['c']}:{ex[0][0] + 1}-{ex[-1][1]}:{x['strand']}"; ia = introns(ex); sa = [site(A, x['c'], x['strand'], s, e) for s, e in ia]
            if t not in L: rows.append((t, gene[t], src, f"{x['reads']:g}", 'unlifted', '', '', '', len(ex), 0, 0, sum(sa), '')); continue
            c, raw, lx = L[t]; cov, idy = Q.get(gnum[gene[t]], ('', '')); st, kept, pr = placed(x, c, raw, lx)
            pairs, sb = [(pa, pb) for pa, pb, _ in pr], [q for _, _, q in pr]
            for (pa, pb), qa, qb in zip(pairs, sa, sb):
                k = (x['c'], x['strand'], pa[0], pa[1], c, st, pb[0], pb[1])
                v = I.setdefault(k, [qa, qb, 0.0, span.depth(x['c'], x['strand'], pa[0], pa[1]), set()]); v[2] += x['reads']; v[4].add(gene[t])
            rows.append((t, gene[t], src, f"{x['reads']:g}", 'lifted', f'{c}:{lx[0][0] + 1}-{lx[-1][1]}:{st}', cov, idy, len(ex), len(lx), kept, sum(sa), sum(sb) if kept else ''))
            at = re.sub(r'gene_id "[^"]+"', f'gene_id "{gene[t]}"', x['attrs']) if 'gene_id "' in x['attrs'] else f'gene_id "{gene[t]}"; transcript_id "{t}";'
            at = at.rstrip().rstrip(';') + f'; lifted_from "{src}"; lift_coverage "{cov}"; lift_identity "{idy}"; chain_kept "{kept}";'
            f.write(f'{c}\txlift\ttranscript\t{lx[0][0] + 1}\t{lx[-1][1]}\t.\t{st}\t.\t{at}\n')
            for s, e in lx: f.write(f'{c}\txlift\texon\t{s + 1}\t{e}\t.\t{st}\t.\tgene_id "{gene[t]}"; transcript_id "{t}";\n')
    os.replace(out + '.lifted.gtf.tmp', out + '.lifted.gtf')
    write(out + '.lift.tsv', 'transcript\tgene\tsource\treads\tstatus\ttarget\tgene_coverage\tgene_identity\texons\texons_lifted\tchain_kept\tsites_source\tsites_target', rows)
    write(out + '.lift.introns.tsv', 'a_contig\ta_strand\ta_start\ta_end\tb_contig\tb_strand\tb_start\tb_end\tsite_a\tsite_b\ta_reads\ta_span_reads\ta_genes',
          [k + (v[0], v[1], f'{v[2]:g}', f'{v[3]:g}', ','.join(sorted(v[4]))) for k, v in sorted(I.items())])
    multi = [r for r in rows if r[8] > 1]; n = len(multi); kept = sum(r[10] for r in multi); ca = sum(v[0] for v in I.values()); cb = sum(v[0] and v[1] for v in I.values())
    if copies: print(f'xlift lift --copies: {len(X)} extra placements of {len({t for t, _ in X})} transcripts -> {out}.copies.gtf')
    print(f'xlift lift: {sum(r[4] == "lifted" for r in rows)} of {len(rows)} transcripts lifted; multi-exon with the chain kept {kept} of {n}'
          f' ({kept / max(n, 1):.3f}); introns with the site in A that have it in B {cb} of {ca} ({cb / max(ca, 1):.3f}) -> {out}.lifted.gtf')

def read_tsv(p):
    with open(p) as f:
        h = f.readline().rstrip('\n').split('\t')
        return [dict(zip(h, l.rstrip('\n').split('\t'))) for l in f]

def _bam_contig(a):
    import pysam
    bam, c, spans = a; I, S, E = collections.Counter(), [], []
    with pysam.AlignmentFile(bam) as f:
        for r in f.fetch(c):
            if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
            p = r.reference_start
            if spans: S.append(p); E.append(r.reference_end)
            for op, n in r.cigartuples:
                if op == 3: I[(p, p + n)] += 1
                if op in (0, 2, 3, 7, 8): p += n
    return c, I, sorted(S), sorted(E)

def bam_pass(bam, threads=8, spans=False):                      # primary alignments: {(contig, start0, end): reads with that intron} [, {contig: (sorted starts, sorted ends)}]
    import pysam, multiprocessing
    with pysam.AlignmentFile(bam) as f: cs = [x.contig for x in f.get_index_statistics() if x.mapped]
    R, P = {}, {}
    with multiprocessing.Pool(max(1, threads)) as pool:
        for c, I, S, E in pool.imap_unordered(_bam_contig, [(bam, c, spans) for c in cs]):
            R.update({(c, s, e): n for (s, e), n in I.items()}); P[c] = (S, E)
    return (R, P) if spans else R

def target_introns(out, bam, threads=8):                        # the BAM's intron table, made once per OUT
    p = out + '.target_introns.tsv'
    if not os.path.exists(p): write(p, 'contig\tstart\tend\tprimary_reads', [k + (n,) for k, n in sorted(bam_pass(bam, threads).items())])
    return {(r['contig'], int(r['start']), int(r['end'])): int(r['primary_reads']) for r in read_tsv(p)}

def read_class(kb, R, N):                                       # a junction B's assembly lacks, by B's reads -> (reads, dropped | weak | shifted | lacks)
    n = R.get((kb[0], kb[2], kb[3]), 0)
    if n: return n, 'dropped' if n >= 2 else 'weak'
    near = sum(m for d in range(-10, 11) for e, m in N.get((kb[0], kb[2] + d), ()) if abs(e - kb[3]) <= 10)
    return 0, 'shifted' if near >= 2 else 'lacks'

def intron_at(cg, strand, qs, qe, qlen, ts, q):                 # the target intron a spliced alignment (PAF cg) has at query offset q; None = aligned through; False = q not aligned
    if not qs < q < qe: return False
    qq, qp, p = (q, qs, ts) if strand == '+' else (qlen - q, qlen - qe, ts)
    for n, op in re.findall(r'(\d+)([MIDNSH=X])', cg):
        n = int(n)
        if op == 'N':
            if abs(qp - qq) <= 3: return (p, p + n)
            p += n
        elif op in 'M=X': qp += n; p += n
        elif op == 'I': qp += n
        elif op == 'D': p += n
    return None

def boundary_check(items, a_gtf, a_fa, b_fa, out, threads=8):   # [(A intron key, B intron key)] -> {B key: (agrees | moved | no_intron | unaligned, aligned intron)}
    import pysam, tempfile, concurrent.futures
    if not shutil.which('minimap2'): sys.exit('xlift compare --boundary needs minimap2 on PATH')
    S, Lg, byi = read_gtf(a_gtf), read_gtf(out + '.lifted.gtf'), collections.defaultdict(list)
    for t, x in S.items():
        for i in introns(x['ex']): byi[(x['c'],) + i].append(t)
    FA, FB, d, R = pysam.FastaFile(a_fa), pysam.FastaFile(b_fa), tempfile.mkdtemp(), {kb: ('unaligned', '') for _, kb in items}
    def one(j):
        n, kb, q, ql, w0 = j
        for l in subprocess.run(['minimap2', '-x', 'splice:hq', '-ub', '-c', '--secondary=no', f'{d}/{n}.t.fa', f'{d}/{n}.q.fa'], capture_output=True, text=True).stdout.splitlines():
            f = l.split('\t'); cg = [v[5:] for v in f[12:] if v.startswith('cg:Z:')]
            hit = intron_at(cg[0], f[4], int(f[2]), int(f[3]), ql, int(f[7]), q) if cg else False
            if hit is None: return kb, ('no_intron', '')
            if hit: hit = (hit[0] + w0, hit[1] + w0); return kb, ('agrees' if hit == kb[2:] else 'moved', f'{hit[0]}-{hit[1]}')
        return kb, ('unaligned', '')
    with concurrent.futures.ThreadPoolExecutor(max(1, threads)) as pool:
        for b0 in range(0, len(items), 64):                     # sequences are written in the main thread (pysam), a batch at a time
            jobs = []
            for n, (a, kb) in enumerate(items[b0:b0 + 64]):
                ka = (a[0], int(a[2]), int(a[3])); ts = [t for t in byi[ka] if t in Lg and Lg[t]['c'] == kb[0]]
                if not ts: continue
                x = S[max(ts, key=lambda t: S[t]['reads'])]; lx = Lg[max(ts, key=lambda t: S[t]['reads'])]; seq = ''.join(FA.fetch(x['c'], s, e) for s, e in x['ex'])
                w0, w1 = max(0, lx['ex'][0][0] - 20000), min(FB.get_reference_length(kb[0]), lx['ex'][-1][1] + 20000)
                open(f'{d}/{n}.q.fa', 'w').write(f'>q\n{seq}\n'); open(f'{d}/{n}.t.fa', 'w').write(f'>t\n{FB.fetch(kb[0], w0, w1)}\n')
                jobs.append((n, kb, sum(e - s for s, e in x['ex'] if e <= ka[1]), len(seq), w0))
            R.update(pool.map(one, jobs))
    shutil.rmtree(d); return R

def compare(out, b_gtf, bam=None, threads=8, boundary=None):
    R = target_introns(out, bam, threads) if bam else None; N = collections.defaultdict(list)
    for (c, s, e), n in (R or {}).items(): N[(c, s)].append((e, n))
    Bt = read_gtf(b_gtf); span = Span(Bt); use = collections.Counter(); chains = set()
    for x in Bt.values():
        ib = introns(x['ex'])
        for s, e in ib: use[(x['c'], x['strand'], s, e)] += x['reads']
        if ib: chains.add((x['c'], x['strand'], tuple(ib)))
    status, rows, lifted = {}, [], set()
    for r in read_tsv(out + '.lift.introns.tsv'):
        kb = (r['b_contig'], r['b_strand'], int(r['b_start']), int(r['b_end'])); lifted.add(kb)
        share = float(r['a_reads']) / max(float(r['a_span_reads']), float(r['a_reads'])); depth = span.depth(*kb); exp = share * depth
        s = 'shared' if kb in use else 'no_site' if r['site_b'] != '1' else 'lacks' if exp >= E0 else 'not_judged'
        nb = '' if R is None else R.get((kb[0], kb[2], kb[3]), 0)
        if R is not None and s == 'lacks': nb, s = read_class(kb, R, N)
        status[kb] = s if status.get(kb) != 'shared' else 'shared'
        rows.append((r['a_contig'], r['a_strand'], r['a_start'], r['a_end']) + kb + (r['site_b'], r['a_reads'], f'{share:.3f}', f'{depth:g}', f'{exp:.2f}', int(exp >= E0 and r['site_b'] == '1'), f'{use.get(kb, 0):g}', s, r['a_genes'], nb))
    head = 'a_contig\ta_strand\ta_start\ta_end\tb_contig\tb_strand\tb_start\tb_end\tsite_b\ta_reads\ta_share\tb_span_reads\texpected\tjudged\tb_reads\tstatus\ta_genes\tb_primary_reads'
    if boundary:
        bd = boundary_check([(r[:4], r[4:8]) for r in rows if r[15] == 'lacks'], *boundary, out, threads); head += '\tboundary'
        for i, r in enumerate(rows):
            b = bd[r[4:8]][0] if r[15] == 'lacks' else ''; mv = b in ('moved', 'no_intron'); rows[i] = r[:15] + ('moved' if mv else r[15],) + r[16:] + (b,)
            if mv: status[r[4:8]] = 'moved'
    write(out + '.xcmp.junctions.tsv', head, rows)
    L = read_gtf(out + '.lifted.gtf'); kept = {r['transcript']: r for r in read_tsv(out + '.lift.tsv')}; trows = []
    for t, r in kept.items():
        if r['status'] != 'lifted': c = 'unlifted'
        elif r['exons'] == '1': c = 'single_exon'
        elif r['chain_kept'] != '1': c = 'chain_broken'
        else:
            x = L[t]; ib = introns(x['ex']); st = [status.get((x['c'], x['strand'], s, e), 'not_judged') for s, e in ib]
            c = ('same_chain' if (x['c'], x['strand'], tuple(ib)) in chains else 'no_site' if 'no_site' in st else 'lacks' if 'lacks' in st else 'dropped' if {'dropped', 'weak', 'shifted'} & set(st)
                 else 'junctions_shared' if set(st) == {'shared'} else 'not_judged')
        trows.append((t, r['gene'], r['reads'], c))
    write(out + '.xcmp.transcripts.tsv', 'transcript\tgene\treads\tclass', trows)
    lspan = Span({t: x for t, x in L.items()})
    b_only = sum(1 for k in use if k not in lifted and lspan.depth(*k) > 0)
    J = collections.Counter(r[15] for r in rows); C = collections.Counter(r[3] for r in trows)
    jd = [r for r in rows if r[13] == 1]; low = [r for r in rows if r[13] == 0 and r[8] == '1']
    sm = [('junctions_lifted', len(rows))] + [(f'junctions_{k}', J[k]) for k in ('shared', 'lacks', 'not_judged', 'no_site') + (('dropped', 'weak', 'shifted') if R is not None else ()) + (('moved',) if boundary else ())] + [
        ('judged', len(jd)), ('judged_used', sum(r[15] == 'shared' for r in jd)), ('below_rule', len(low)), ('below_rule_used', sum(r[15] == 'shared' for r in low)),
        ('b_junctions_inside_lifted_spans_not_from_a', b_only)] + ([('shared_with_a_read', sum(1 for r in rows if r[15] == 'shared' and r[17]))] if R is not None else []) + [(f'transcripts_{k}', C[k]) for k in ('same_chain', 'junctions_shared', 'lacks', 'dropped', 'no_site', 'not_judged', 'chain_broken', 'single_exon', 'unlifted')]
    write(out + '.xcmp.summary.tsv', 'measure\tcount', sm); d = dict(sm)
    if boundary: print(f"xlift compare --boundary: of {J['lacks'] + J['moved']} lacks junctions, a spliced alignment of A's transcript puts {J['moved']} elsewhere (moved); {J['lacks']} stay lacks")
    if R is not None: print(f"xlift compare --bam: of {J['lacks'] + J['dropped'] + J['weak'] + J['shifted']} junctions B's assembly lacks, the reads carry {J['dropped']} (>= 2 reads), {J['weak']} (1 read), {J['shifted']} shifted; {J['lacks']} stay lacks")
    print(f"xlift compare: {len(rows)} lifted junctions: shared {J['shared']}, lacks {J['lacks']}, not judged {J['not_judged']}, no site {J['no_site']};"
          f" judged junctions B uses {d['judged_used']} of {d['judged']} ({d['judged_used'] / max(d['judged'], 1):.3f}), below the rule {d['below_rule_used']} of {d['below_rule']}"
          f" ({d['below_rule_used'] / max(d['below_rule'], 1):.3f}); transcripts with the same chain in B {C['same_chain']} -> {out}.xcmp.*.tsv")

def estimate_chains(prefix):                                    # a lift's estimate: {(contig, strand, introns): (exons, source reads)} of multi-exon transcripts lifted whole with every site
    ok = {r['transcript'] for r in read_tsv(prefix + '.lift.tsv') if r['chain_kept'] == '1' and r['exons'] != '1' and int(r['sites_target']) == int(r['exons']) - 1}
    C = {}
    for t, x in read_gtf(prefix + '.lifted.gtf').items():
        if t not in ok or x['strand'] not in '+-': continue
        k = (x['c'], x['strand'], tuple(introns(x['ex']))); C[k] = (C[k][0] if k in C else x['ex'], x['reads'] + (C[k][1] if k in C else 0))
    return C

def merge(out, prefixes, k=1):
    S = collections.defaultdict(list); ex = {}
    for i, p in enumerate(prefixes):
        for key, (e, _) in estimate_chains(p).items(): S[key].append(i + 1); ex.setdefault(key, e)
    n = collections.Counter(len(v) for v in S.values())
    with open(out + '.estimate.gtf.tmp', 'w') as f:
        for j, key in enumerate(sorted(x for x in S if len(S[x]) >= k)):
            e = ex[key]; a = f'gene_id "EST_{j + 1}"; transcript_id "EST_{j + 1}";'
            f.write(f'{key[0]}\txlift\ttranscript\t{e[0][0] + 1}\t{e[-1][1]}\t.\t{key[1]}\t.\t{a} sources "{len(S[key])}"; from "{",".join(map(str, S[key]))}";\n')
            for s, t in e: f.write(f'{key[0]}\txlift\texon\t{s + 1}\t{t}\t.\t{key[1]}\t.\t{a}\n')
    os.replace(out + '.estimate.gtf.tmp', out + '.estimate.gtf')
    print(f'xlift merge: {len(S)} chains from {len(prefixes)} lifts; by number of sources ' + ', '.join(f'{i}: {n[i]}' for i in sorted(n)) + f'; kept at >= {k}: {sum(v for i, v in n.items() if i >= k)} -> {out}.estimate.gtf')

def graphs(a_gtf, a_fa, b_fa, out, b_gtf=None, only=None, maxn=300, threads=8):
    from concurrent.futures import ThreadPoolExecutor
    sys.path[:0] = [HERE, os.path.join(HERE, '..', 'bench', 'pan_graph')]
    import gene_graph as gg, graph_compare as gc
    T = read_gtf(a_gtf); G = genes_of(T); L = read_gtf(out + '.lifted.gtf'); asm = gg.assembled(b_gtf) if b_gtf else {}
    ok = [g for g, ts in G.items() if T[ts[0]]['strand'] in '+-' and any(t in L and len(T[t]['ex']) > 1 for t in ts)]
    ok = [g for g in ok if g in only] if only else sorted(ok, key=lambda g: hashlib.md5(g.encode()).hexdigest())[:maxn or None]
    root = out + '.graphs'; os.makedirs(root, exist_ok=True)
    def one(g):
        d = os.path.join(root, re.sub(r'[^\w.-]', '_', g)); ts = G[g]
        ea = [(T[t]['c'], T[t]['strand'], s, e, t) for t in ts for s, e in T[t]['ex']]
        eb = [(L[t]['c'], L[t]['strand'], s, e, t) for t in ts if t in L for s, e in L[t]['ex']]
        if len({(x[0], x[1]) for x in eb}) != 1: return g, None, 'lifted transcripts on two contigs or strands'
        try: gg.build(d, {'A': gg.locus(a_fa, ea), 'B': gg.locus(b_fa, eb, asm)})
        except SystemExit as e: return g, None, str(e)[:120].replace('\n', ' ')
        X = gc.Graph(d); gc.write(os.path.join(d, 'g2g.tsv'), gc.G2G, gc.g2g(X)); rows, models = gc.g2s(X); gc.write(os.path.join(d, 'g2s.tsv'), gc.G2S, rows)
        fa, fb = gg.frame(a_fa, ea), gg.frame(b_fa, eb)
        with open(os.path.join(d, 'g2s.gtf'), 'w') as f:        # carried chains in B's GENOME coordinates
            for t, n, src, can, ex in models:
                if t == 'B':
                    for s, e in gc.to_genome(fb, ex): f.write(f'{fb[0]}\txlift\texon\t{s + 1}\t{e}\t.\t{fb[1]}\t.\tgene_id "{g}"; transcript_id "{g}|{n}"; canonical "{int(can)}";\n')
        J = []
        for e in sorted(X.junc.get('A', ()), key=str):
            (ia,) = gc.to_genome(fa, [X.carry(e, 'A')]) if X.carry(e, 'A') else [None]
            cb = X.carry_all(e, 'B') if 'B' in X.copies else []
            if ia: J.append((g, fa[0], fa[1], ia[0], ia[1], len(cb), ';'.join(f'{fb[0]}:{fb[1]}:{s}:{t}' for s, t in gc.to_genome(fb, cb)),
                             int(bool(cb) and all(X.canonical('B', i) for i in cb)), int(e in X.junc.get('B', ()))))
        ch = X.chains.get('A', ()); cc = [c for c in ch if X.carry_chain(c, 'B')] if 'B' in X.copies else []
        return g, J, (len(J), sum(1 for j in J if j[5]), sum(j[8] for j in J), len(ch), len(cc), sum(c in X.chains.get('B', ()) for c in cc), f"{X.share('A', 'B'):.4f}" if 'B' in X.copies else '0')
    with ThreadPoolExecutor(max(1, threads // 4)) as pool: R = list(pool.map(one, ok))
    lifted = collections.defaultdict(set)                       # A intron -> where the lift put it
    for r in read_tsv(out + '.lift.introns.tsv'): lifted[(r['a_contig'], r['a_strand'], int(r['a_start']), int(r['a_end']))].add(f"{r['b_contig']}:{r['b_strand']}:{r['b_start']}:{r['b_end']}")
    jr, both, same, only_g, only_l = [], 0, 0, 0, 0
    for g, J, s in R:
        for j in J or ():
            lp = lifted.get(tuple(j[1:5]), set()); gp = set(j[6].split(';')) - {''} if j[5] == 1 else set()
            a = '' if not (lp and gp) else int(bool(lp & gp)); both += a != ''; same += a == 1; only_g += bool(gp and not lp); only_l += bool(lp and not gp)
            jr.append(j + (';'.join(sorted(lp)), a))
    write(out + '.graphs.junctions.tsv', 'gene\ta_contig\ta_strand\ta_start\ta_end\tb_places\tb_introns\tsite_b\tb_uses\tlift_introns\tlift_agrees', jr)
    write(os.path.join(root, 'summary.tsv'), 'gene\ta_junctions\tcarried\tb_uses\ta_chains\tchains_carried\tb_has_chain\tshared_bases\tnote',
          [(g,) + (s + ('',) if J is not None else ('',) * 7 + (s,)) for g, J, s in R])
    built = [s for _, J, s in R if J is not None]
    print(f'xlift graphs: {len(built)} of {len(R)} gene graphs built; junctions of A {sum(s[0] for s in built)}, carried to B {sum(s[1] for s in built)}, B uses {sum(s[2] for s in built)};'
          f' chains of A {sum(s[3] for s in built)}, carried {sum(s[4] for s in built)}, B has {sum(s[5] for s in built)};'
          f' lift and graph put a junction at the same place {same} of {both} (graph only {only_g}, lift only {only_l}) -> {root}/, {out}.graphs.junctions.tsv')

def fam_tx(T, genes):                                           # the family's transcripts (a lift-split gene g.2 still matches g)
    return {t: x for t, x in T.items() if x['gene'] in genes or
            ('.' in x['gene'] and x['gene'].rsplit('.', 1)[0] in genes and x['gene'].rsplit('.', 1)[1].isdigit())}

def fam_locus(F, c, strand, a, b, T):                           # gg.locus from an open Fasta + a transcript set: turned sequence, local exons
    seq = F.fetch(c, a, b).upper()
    tx = {}
    for t, x in T.items():
        if x['ex'][0][0] >= a and x['ex'][-1][1] <= b:          # the whole isoform on the copy, like gene_graph's assembled()
            e = [(s - a, e - a) for s, e in x['ex']] if strand == '+' else [(b - e, b - s) for s, e in x['ex']]
            tx[t] = sorted(e)
    return (seq if strand == '+' else seq.translate(COMP)[::-1]), tx

def fam_haps(name, seq, V, c, strand, a, b):                    # vgstore.hap_locus on the TURNED locus sequence (copies turn '-' the gg.locus way)
    """{HAP1:name, HAP2:name: sequence} + exact full-length ties to path `name`; 0 phased sites -> nothing"""
    import bisect
    v = V.get(c, []); hits = v[bisect.bisect_left(v, (a,)):bisect.bisect_left(v, (b,))]
    if not hits: return {}, [], 0
    L = len(seq); extra, ties = {}, []; nhet = sum(g[0] != g[1] for *_, g in hits)
    loc = (lambda pos: pos - a) if strand != '-' else (lambda pos: b - 1 - pos)
    comp = (lambda x: x) if strand != '-' else (lambda x: x.translate(COMP))
    for h in (0, 1):
        q = list(seq); diff = []
        for pos, ref, alt, g in hits:
            i = loc(pos)
            if q[i] != comp(ref): sys.exit(f'xlift famgraphs: VCF REF {ref} at {c}:{pos + 1} is not the copy base')
            if g[h] == '1': q[i] = comp(alt); diff.append(i)
        if not diff: continue                                   # this haplotype spells the copy: no path of its own
        n = f'HAP{h + 1}:{name}'; extra[n] = ''.join(q); cg, t = [], 0
        for x in sorted(diff): cg += ([f'{x - t}='] if x > t else []) + ['1X']; t = x + 1
        if t < L: cg.append(f'{L - t}=')
        ties.append(f'{n}\t{L}\t0\t{L}\t+\t{name}\t{L}\t0\t{L}\t{L - len(diff)}\t{L}\t60\tcg:Z:{"".join(cg)}')
    return extra, ties, nhet

def hap_shares(seq, P, loci):
    """g2g rows for every HAP path x every copy / place path: shared_bases = graph_compare.share's exact
    definition (node bases shared by the two walks / the shorter path); the junction / chain columns are 0
    (a HAP path is an exact tie to its copy: it carries nothing of its own)"""
    def total(p): return sum(len(seq[n]) for n, _ in P[p])
    def nodes(p): return {n for n, _ in P[p]}
    rows = []
    for h in sorted(p for p in P if p.startswith('HAP1:') or p.startswith('HAP2:')):
        ns, ts = nodes(h), total(h)
        for t in loci:
            sh = sum(len(seq[n]) for n in ns & nodes(t)) / min(ts, total(t))
            rows += [(h, t, f'{sh:.4f}', 0, 0, 0, 0, 0, 0), (t, h, f'{sh:.4f}', 0, 0, 0, 0, 0, 0)]
    return rows

def fam_sites(seq, P, copies, tgts):                            # the copies' PSV / ALLELE / MIXED sites + the allele every path spells
    """-> rows (kind, where, alleles, {path: (node, base)}): where = (flankA, flankB) for PSV, (copy, offset) for ALLELE /
    MIXED; alleles = [(label, base)]. PSV: site_colors over copies and targets (a site = two or more copies on different
    allele nodes); ALLELE / MIXED: a copy's HAP path on another node than the copy (vgstore.sites rule: MIXED when the
    copy's node is a PSV allele or the HAP node is another copy's)."""
    import psv_colors
    spell = lambda x: seq[x[0]] if x[1] == '+' else seq[x[0]].translate(COMP)[::-1]
    col = psv_colors.site_colors(seq, {k: P[k] for k in copies + tgts})
    on = collections.defaultdict(set)
    for p, w in P.items():
        for n, _ in w: on[n].add(p)
    rows, psv_nodes = [], set()
    for (a, b), pb in sorted(col.items()):
        als = {p: next(iter(c)) for p, c in pb.items() if len(c) == 1 and (p in copies or p in tgts)}
        cal = {p: x for p, x in als.items() if p in copies}
        nodes = sorted({x[0] for x in cal.values()})
        if len(nodes) < 2: continue                             # no PSV between the copies (a target-only difference)
        psv_nodes |= set(nodes)
        rows.append(('PSV', (a, b), [(n, seq[n]) for n in nodes], {p: (x[0], spell(x)) for p, x in als.items()}))
    for cp in copies:
        hs = [p for p in P if p.startswith('HAP') and p.split(':', 1)[1] == cp]
        if not hs: continue
        offs = lambda w: [n for n, _ in w for _ in range(len(seq[n]))]
        o, rs = offs(P[cp]), ''.join(spell(x) for x in P[cp])
        for h in hs:
            ho, hsp = offs(P[h]), ''.join(spell(x) for x in P[h])
            for i, (x, y) in enumerate(zip(o, ho)):
                if x == y or rs[i] == hsp[i]: continue
                mixed = x in psv_nodes or bool(on.get(y, set()) - {cp, h})
                carried = {}
                for t in tgts:
                    w = P[t]; to = offs(w)
                    sp = ''.join(spell(z) for z in w)
                    carried[t] = (to[i], sp[i]) if i < len(to) else ('', '')
                rows.append(('MIXED' if mixed else 'ALLELE', (cp, i), [('ref', rs[i]), ('alt', hsp[i])],
                             {cp: (x, rs[i]), h: (y, hsp[i]), **carried}))
    return rows

def famgraphs(prefix, a_fa, b_fa, gtf, out, target_gtf=None, only=None, max_copies=100, threads=8, species=None, source_tag=None):
    """the family graphs of PREFIX turned into one transcriptome VG per family spanning this run and the genome its
    transcripts were lifted to (xlift lift on the same PREFIX first; lift --copies finds every copy's place). Docstring
    at the top of the file. Changes no product of either run.
    species: SPECIES.tsv (tag <tab> genome.fa <tab> LIFT_PREFIX [<tab> assembly.gtf], no header) replaces the single
    positional target: one set of TGT paths per row, named TAG:contig:start-end, so one family graph spans a whole
    panel (graph_tree averages the per-family path sharing into a tree). famgraphs.paths.tsv (path, species, family,
    kind, dir; kind = copy | place | hap) is written at the root of either mode: the HAP paths (the source copies'
    two haplotypes, when PREFIX.hap.vcf has phased hets in the locus) are in it, so a tree's closest-path pooling
    rides the haplotype that matches best across the panel."""
    import pysam
    sys.path.insert(0, os.path.join(HERE, '..', 'bench', 'pan_graph'))
    import gene_graph as gg, graph_compare as gc, psv_colors, vgstore
    T = read_gtf(gtf)
    srctag = source_tag or os.path.basename(prefix.rstrip('/')) or 'SRC'
    tgtspec = []                       # (tag, genome.fa, {lifted tx}, {copies tx}, asm or None)
    if species:
        for l in open(species):
            if not l.strip() or l.startswith('#'): continue
            f = (l.rstrip('\n').split('\t') + ['', ''])[:4]
            lt = read_gtf(f[2] + '.lifted.gtf')
            ct = read_gtf(f[2] + '.copies.gtf') if os.path.exists(f[2] + '.copies.gtf') else {}
            tgtspec.append((f[0], f[1], lt, ct, f[3] or None))
    else:
        lt = read_gtf(out + '.lifted.gtf')
        ct = read_gtf(out + '.copies.gtf') if os.path.exists(out + '.copies.gtf') else {}
        tgtspec.append(('TGT', b_fa, lt, ct, target_gtf))
    FB = {tag: pysam.FastaFile(fa) for tag, fa, _, _, _ in tgtspec}
    asm = {tag: gg.assembled(a_) if a_ else None for tag, _, _, _, a_ in tgtspec}
    vcf = f'{prefix}.hap.vcf'
    V = vgstore.vcf_index(vcf) if os.path.exists(vcf) else {}
    FA = pysam.FastaFile(a_fa)
    rows = read_tsv(f'{prefix}.fam.copies.tsv')
    fams = sorted({r['family_id'] for r in rows})
    if only: fams = [f for f in fams if f in only]
    root = out + '.famgraphs'; os.makedirs(root, exist_ok=True)
    def one(fam):
        d = os.path.join(root, re.sub(r'[^\w.-]', '_', fam))
        cr = [r for r in rows if r['family_id'] == fam]
        genes = {r['gene_id'] for r in cr}
        Tx = fam_tx(T, genes)
        loci, extra, ties, nhet = {}, {}, [], 0
        for r in cr:
            tag = f"{r['family_id']}.{r['copy_idx']}"; c, st = r['chrom'], r['strand']
            a, b = int(r.get('locus_start') or r['start']) - 1, int(r.get('locus_end') or r['end'])
            loci[tag] = fam_locus(FA, c, st, a, b, {t: x for t, x in Tx.items() if x['c'] == c and x['strand'] == st})
            e2, t2, n2 = fam_haps(tag, loci[tag][0], V, c, st, a, b)
            extra.update(e2); ties += t2; nhet += n2
        tg = []
        for tag, fa, lt, ct, a_ in tgtspec:
            lifted = {t: x for t, x in {**lt, **ct}.items() if x['gene'].split('@')[0] in genes or
                      ('.' in x['gene'] and x['gene'].rsplit('.', 1)[0] in genes and x['gene'].rsplit('.', 1)[1].isdigit())}
            if not lifted: continue
            bycs = collections.defaultdict(list)                # (contig, strand) -> lifted transcripts by span
            for t, x in lifted.items():
                bycs[(x['c'], x['strand'])].append((x['ex'][0][0], x['ex'][-1][1], t))
            places = []                                         # one place per lifted locus (a copy's transcripts cluster)
            for (c, st), v in sorted(bycs.items()):
                v.sort(); ce, cluster = -1, []
                for s, e, t in v:
                    if cluster and s > ce + gg.PAD:
                        places.append((c, st, cluster)); cluster = []
                    cluster.append((s, e, t)); ce = max(ce, e)
                if cluster: places.append((c, st, cluster))
            F = FB[tag]
            for c, st, cluster in places:
                ex = [(s_, e_, t) for _, _, t in cluster for s_, e_ in lifted[t]['ex']]
                a = max(0, min(s for s, _, _ in ex) - gg.PAD); b = min(F.get_reference_length(c), max(e for _, e, _ in ex) + gg.PAD)
                name = f'{tag}:{c}:{a}-{b}'
                loci[name] = gg.locus(fa, [(c, st, s, e, t) for s, e, t in ex], asm[tag]); tg.append((name, c, a, b, st, len({t for _, _, t in ex})))
        if not tg: return fam, None, 'no lifted place (the family did not lift to any target)'
        if len(cr) + len(tg) > max_copies:
            return fam, None, f'above --max-copies {max_copies} ({len(cr)} copies, {len(tg)} target places)'
        try:
            s = gg.build(d, loci, store=(extra, ties))
        except SystemExit as e: return fam, None, str(e)[:120].replace('\n', ' ')
        X = gc.Graph(d)
        seq, P = psv_colors.gfa(os.path.join(d, 'graph.gfa'))
        copies = [f"{r['family_id']}.{r['copy_idx']}" for r in cr]
        tgts = [x[0] for x in tg]
        gc.write(os.path.join(d, 'g2g.tsv'), gc.G2G, gc.g2g(X) + hap_shares(seq, P, copies + tgts))
        S = fam_sites(seq, P, copies, tgts)
        with open(os.path.join(d, 'carried.tsv'), 'w') as w:
            w.write('class\twhere\talleles\t' + '\t'.join(tgts) + '\n')
            for k, wh, al, ca in S:
                whs = f'{wh[0][0]}{wh[0][1]}..{wh[1][0]}{wh[1][1]}' if k == 'PSV' else f'{wh[0]}:{wh[1]}'
                w.write(f"{k}\t{whs}\t" + ','.join(f'{n}:{bb}' for n, bb in al) + '\t' +
                        '\t'.join((ca.get(t, ('', ''))[1] or '.') for t in tgts) + '\n')
        iso = []
        for tag in copies:
            for t, ex in loci[tag][1].items():
                ins = [(u[1], v[0]) for u, v in zip(ex, ex[1:]) if v[0] > u[1]]
                ch = tuple(X.key[(tag, i)] for i in ins)
                for t2 in tgts:
                    iso.append((t, tag, t2, len(ch), sum(bool(X.carry_all(e, t2)) for e in ch),
                                sum(e in X.junc[t2] for e in ch), '' if not ch else int(bool(X.carry_chain(ch, t2)))))
        gc.write(os.path.join(d, 'isoforms.tsv'), 'transcript\tcopy\ttarget\tjunctions\tcarried\tused\tchain_kept', iso)
        best = {}
        for l in open(os.path.join(d, 'loci.paf')):
            f = l.split('\t')
            if len(f) < 11: continue
            q, cp = (f[0], f[5]) if f[0] in tgts else ((f[5], f[0]) if f[5] in tgts else ('', ''))   # by name: --species places are TAG:..., not TGT:...
            if not q or q in best: continue
            try: best[q] = (int(f[9]) / max(1, int(f[10])), cp)
            except ValueError: continue
        gc.write(os.path.join(d, 'places.tsv'), 'place\tcontig\tstart\tend\tstrand\tlifted_tx\tbest_copy\tidentity',
                 [(q, c, a + 1, b, st, n, (best.get(q, ('', ''))[1] or '.'), f'{best[q][0]:.4f}' if q in best else '.')
                  for q, c, a, b, st, n in tg])
        kept = sum(1 for x in iso if x[6] == 1) + sum(1 for x in iso if x[3] == 0)
        prows = [(n, srctag, fam, 'copy', os.path.basename(d)) for n in copies] + \
                [(q, q.split(':', 1)[0], fam, 'place', os.path.basename(d)) for q, *_ in tg] + \
                [(n, srctag, fam, 'hap', os.path.basename(d)) for n in sorted(extra)]
        return fam, (s, S, iso, nhet, kept, len(tgts), prows), ''
    R = [one(f) for f in fams]
    sm, prows = [], []
    for fam, v, note in R:
        if v is None: sm.append((fam, '', '', 'skipped', '', '', '', '', '', '', '', note)); continue
        s, S, iso, nhet, kept, ntg, pr = v
        prows += pr
        k = collections.Counter(x[0] for x in S)
        sm.append((fam, s['species'] - ntg, ntg, 'graph', s['graph_bp'], len(iso), kept,
                   k['PSV'], k['ALLELE'], k['MIXED'], nhet, ''))
    with open(os.path.join(root, 'famgraphs.paths.tsv'), 'w') as w:
        w.write('path\tspecies\tfamily\tkind\tdir\n')
        w.writelines('\t'.join(r) + '\n' for r in prows)
    write(out + '.famgraphs.tsv', 'family\tcopies\ttarget_places\tstatus\tgraph_bp\tisoforms\tisoform_chains_kept\tPSV\tALLELE\tMIXED\thap_het_sites\tnote', sm)
    ok = [x for x in sm if x[3] == 'graph']
    print(f"xlift famgraphs: {len(ok)} of {len(R)} families on a cross-genome transcriptome graph; "
          f"{sum(int(x[1]) for x in ok)} copies, {sum(int(x[2]) for x in ok)} target places; "
          f"isoform chains kept {sum(int(x[6]) for x in ok)} of {sum(int(x[5]) for x in ok)}; "
          f"PSV {sum(int(x[7]) for x in ok)}, ALLELE {sum(int(x[8]) for x in ok)}, MIXED {sum(int(x[9]) for x in ok)}; "
          f"haplotype het sites {sum(int(x[10]) for x in ok)} -> {root}/, {out}.famgraphs.tsv")

def selftest():
    import tempfile
    d = tempfile.mkdtemp(); o = os.path.join(d, 'x')
    gtf = lambda rows: ''.join(f'{c}\tt\t{k}\t{s}\t{e}\t.\t{st}\t.\tgene_id "{g}"; transcript_id "{t}";' + (f' reads "{r}";' if k == 'transcript' else '') + '\n' for c, k, s, e, st, g, t, r in rows)
    open(o + '.a.gtf', 'w').write(gtf([('c1', 'transcript', 1, 100, '+', 'g', 't1', 30), ('c1', 'exon', 1, 10, '+', 'g', 't1', 0), ('c1', 'exon', 51, 100, '+', 'g', 't1', 0),
                                       ('c1', 'transcript', 1, 100, '+', 'g', 't2', 10), ('c1', 'exon', 1, 100, '+', 'g', 't2', 0), ('c2', 'exon', 5, 9, '-', 'g', 't3', 0)]))
    T = read_gtf(o + '.a.gtf'); G = genes_of(T)
    assert T['t1']['ex'] == [(0, 10), (50, 100)] and T['t1']['reads'] == 30 and T['t3']['reads'] == 1 and introns(T['t1']['ex']) == [(10, 50)]
    assert G == {'g': ['t1', 't2'], 'g.2': ['t3']} and Span(T).depth('c1', '+', 10, 50) == 40 and Span(T).depth('c1', '-', 10, 50) == 0
    gid, tid = to_gff3(T, G, o + '.gff3'); L, Q = from_gff3(o + '.gff3', tid)      # an unchanged GFF3 is the identity lift
    assert gid == {'G0': 'g', 'G1': 'g.2'} and {t: v[2] for t, v in L.items()} == {t: x['ex'] for t, x in T.items()} and L['t3'][:2] == ('c2', '-')
    class Fa:                                                   # GT..AG on + at (10, 50); the same intron read on - is CT..AC
        s = 'A' * 10 + 'GT' + 'A' * 36 + 'AG' + 'A' * 50 + 'CT' + 'A' * 6 + 'AC'
        def fetch(self, c, a, b): return self.s[a:b]
    assert site(Fa(), 'c', '+', 10, 50) == 1 and site(Fa(), 'c', '-', 10, 50) == 0 and site(Fa(), 'c', '-', 100, 110) == 1 and site(Fa(), 'c', '.', 100, 110) == 1
    # compare: four lifted junctions; B uses the first, has depth 20 (expected 15) at the second, depth 4 (expected 3) at the third, no site at the fourth
    write(o + '.lift.introns.tsv', 'a_contig\ta_strand\ta_start\ta_end\tb_contig\tb_strand\tb_start\tb_end\tsite_a\tsite_b\ta_reads\ta_span_reads\ta_genes',
          [('c1', '+', 10, 50, 'k', '+', 110, 150, 1, 1, 30, 40, 'g'), ('c1', '+', 60, 70, 'k', '+', 160, 170, 1, 1, 30, 40, 'g'),
           ('c1', '+', 80, 90, 'k', '+', 1080, 1090, 1, 1, 30, 40, 'g'), ('c1', '+', 95, 99, 'k', '+', 195, 199, 1, 0, 30, 40, 'g')])
    write(o + '.lift.tsv', 'transcript\tgene\tsource\treads\tstatus\ttarget\tgene_coverage\tgene_identity\texons\texons_lifted\tchain_kept\tsites_source\tsites_target',
          [('t1', 'g', '', 30, 'lifted', '', '', '', 2, 2, 1, 1, 1), ('t4', 'g', '', 30, 'lifted', '', '', '', 2, 2, 1, 1, 1), ('t2', 'g', '', 10, 'lifted', '', '', '', 1, 1, 0, 0, ''), ('t9', 'g', '', 1, 'unlifted', '', '', '', 2, 0, 0, 0, '')])
    open(o + '.lifted.gtf', 'w').write(gtf([('k', 'exon', 101, 110, '+', 'g', 't1', 0), ('k', 'exon', 151, 200, '+', 'g', 't1', 0), ('k', 'exon', 101, 160, '+', 'g', 't4', 0), ('k', 'exon', 171, 200, '+', 'g', 't4', 0), ('k', 'exon', 101, 200, '+', 'g', 't2', 0)]))
    open(o + '.b.gtf', 'w').write(gtf([('k', 'transcript', 101, 200, '+', 'h', 'b1', 20), ('k', 'exon', 101, 110, '+', 'h', 'b1', 0), ('k', 'exon', 151, 200, '+', 'h', 'b1', 0),
                                       ('k', 'transcript', 1001, 1200, '+', 'h', 'b2', 4), ('k', 'exon', 1001, 1200, '+', 'h', 'b2', 0)]))
    compare(o, o + '.b.gtf')
    assert [r['status'] for r in read_tsv(o + '.xcmp.junctions.tsv')] == ['shared', 'lacks', 'not_judged', 'no_site']
    assert {r['transcript']: r['class'] for r in read_tsv(o + '.xcmp.transcripts.tsv')} == {'t1': 'same_chain', 't4': 'lacks', 't2': 'single_exon', 't9': 'unlifted'}
    s = {r['measure']: int(r['count']) for r in read_tsv(o + '.xcmp.summary.tsv')}; assert s['judged'] == 2 and s['judged_used'] == 1 and s['below_rule'] == 1, s
    R = {('k', 160, 170): 3, ('k', 1083, 1088): 2}; N = collections.defaultdict(list)
    for (c, s_, e), n in R.items(): N[(c, s_)].append((e, n))
    assert read_class(('k', '+', 160, 170), R, N) == (3, 'dropped') and read_class(('k', '+', 1080, 1090), R, N) == (0, 'shifted') and read_class(('k', '+', 500, 600), R, N) == (0, 'lacks')
    # a spliced alignment: 10 query bases, intron of 40 at target 110, 20 more; the junction at query offset 10 (and 20 on the reverse strand)
    assert intron_at('10M40N20M', '+', 0, 30, 30, 100, 10) == (110, 150) and intron_at('10M40N20M', '-', 0, 30, 30, 100, 20) == (110, 150)
    assert intron_at('30M', '+', 0, 30, 30, 100, 10) is None and intron_at('10M40N20M', '+', 12, 30, 30, 100, 10) is False and intron_at('10M2I40N18M', '+', 0, 30, 30, 100, 10) == (110, 150)
    assert from_gff3(o + '.gff3', {'T0': 't1'})[0] == {'t1': ('c1', '+', [(0, 10), (50, 100)])}
    open(o + '.c.gff3', 'w').write('c9\tm\texon\t5\t9\t.\t-\t.\tID=T0.e0_2;Parent=T0_2\n'); assert from_gff3(o + '.c.gff3', {'T0': 't1'})[0] == {('t1', 2): ('c9', '-', [(4, 9)])}
    for p, ts in ((o, 't1 t4'), (o + '2', 't1')):               # two lifts to one genome: t1's chain in both, t4's in one
        write(p + '.lift.tsv', 'transcript\tstatus\texons\tchain_kept\tsites_target', [(t, 'lifted', 2, 1, 1) for t in ts.split()])
        if p != o: shutil.copy(o + '.lifted.gtf', p + '.lifted.gtf')
    merge(o, [o, o + '2'], 2); E = read_gtf(o + '.estimate.gtf'); assert len(E) == 1 and list(E.values())[0]['ex'] == [(100, 110), (150, 200)], E
    merge(o, [o, o + '2']); assert len(read_gtf(o + '.estimate.gtf')) == 2
    # famgraphs pieces (no tools): the family's transcripts, turned loci, haplotype paths on them, sites with target alleles
    assert set(fam_tx(read_gtf(o + '.a.gtf'), {'g'})) == {'t1', 't2', 't3'}
    class F:                                                    # fetch over the selftest genome Fa.s
        def fetch(self, c, a, b): return Fa.s[a:b]
    seq, tx = fam_locus(F(), 'c1', '+', 0, 100, {t: x for t, x in read_gtf(o + '.a.gtf').items() if x['c'] == 'c1'})
    assert seq == Fa.s[:100] and tx['t1'] == [(0, 10), (50, 100)] and 't3' not in tx
    s2, tx2 = fam_locus(F(), 'c1', '-', 0, 100, {t: x for t, x in read_gtf(o + '.a.gtf').items() if x['c'] == 'c1'})
    assert s2 == Fa.s[:100].translate(COMP)[::-1] and tx2['t1'] == [(0, 50), (90, 100)]
    alt = 'G' if Fa.s[30] != 'G' else 'T'
    open(o + '.h.vcf', 'w').write(f'##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\nc1\t31\t.\t{Fa.s[30]}\t{alt}\t.\tPASS\t.\tGT:PS\t0|1:31\n')
    sys.path.insert(0, os.path.join(HERE, '..', 'bench', 'pan_graph')); import vgstore, psv_colors
    V = vgstore.vcf_index(o + '.h.vcf')
    e, t, n = fam_haps('F.0', seq, V, 'c1', '+', 0, 100)
    assert n == 1 and set(e) == {'HAP2:F.0'} and e['HAP2:F.0'][30] == alt and t[0].split('\t')[5] == 'F.0', (n, e)
    e2, t2, n2 = fam_haps('F.9', s2, V, 'c1', '-', 0, 100)
    assert n2 == 1 and set(e2) == {'HAP2:F.9'} and e2['HAP2:F.9'][69] == alt.translate(COMP), e2
    g = os.path.join(d, 'g'); os.makedirs(g)
    open(g + '/graph.gfa', 'w').write('H\tVN:Z:1.0\nS\t1\tACGT\nS\t2\tA\nS\t3\tTT\nS\t4\tC\nS\t6\tAT\n'
                                      'P\tc1\t1+,2+,3+\nP\tc2\t1+,4+,3+\nP\tTGT:k\t1+,2+,3+\nP\tHAP1:c1\t1+,2+,6+\n')
    sq, P = psv_colors.gfa(g + '/graph.gfa')
    S = fam_sites(sq, P, ['c1', 'c2'], ['TGT:k'])
    psv = [r for r in S if r[0] == 'PSV']; al = [r for r in S if r[0] == 'ALLELE']
    assert len(psv) == 1 and psv[0][2] == [('2', 'A'), ('4', 'C')] and psv[0][3]['TGT:k'] == ('2', 'A'), psv
    assert len(al) == 1 and al[0][1] == ('c1', 5) and al[0][2] == [('ref', 'T'), ('alt', 'A')] and al[0][3]['TGT:k'][1] == 'T', al
    # hap_shares: graph_compare.share's definition (shared node bases / the shorter path), both directions
    sq2 = {'1': 'ACGT', '2': 'A', '6': 'AT'}
    P2 = {'c1': [('1', '+'), ('2', '+')], 'c2': [('1', '+'), ('6', '+')], 'HAP1:c1': [('1', '+'), ('6', '+')]}
    hr = hap_shares(sq2, P2, ['c1', 'c2'])
    assert [r[:3] for r in hr] == [('HAP1:c1', 'c1', '0.8000'), ('c1', 'HAP1:c1', '0.8000'),
                                   ('HAP1:c1', 'c2', '1.0000'), ('c2', 'HAP1:c1', '1.0000')], hr
    shutil.rmtree(d); print('selftest ok')

def _rust(bindir, *a):                                          # hand over to `annot_utils xlift`; False = not found, old, or it failed: the script runs
    if os.environ.get('RUSTLE_XLIFT_PYTHON') == '1': return False
    c = [os.path.join(d, 'annot_utils') for d in (bindir, os.environ.get('RUSTLE_BIN')) if d]
    exe = os.environ.get('RUSTLE_ANNOT_UTILS_BIN') or next((p for p in c if os.path.isfile(p) and os.access(p, os.X_OK)), None) or shutil.which('annot_utils')
    if not exe or subprocess.run([exe, 'xlift', '--help'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode: return False
    sys.stdout.flush(); return subprocess.run([exe, 'xlift', *map(str, a)]).returncode == 0

if __name__ == '__main__':
    a = sys.argv[1:]
    def opt(name, default=None):
        if name in a: i = a.index(name); v = a[i + 1]; del a[i:i + 2]; return v
        return default
    th, index, bindir, only, maxn, bam, mink = int(opt('--threads', 8)), opt('--index'), opt('--bin'), opt('--only'), int(opt('--max', 300)), opt('--bam'), int(opt('--min', 1))
    mxc = int(opt('--max-copies', 100))
    species, srctag = opt('--species'), opt('--source-tag')
    bnd = opt('--boundary'); bnd = bnd.split(',') if bnd else None
    if bnd and len(bnd) != 3: sys.exit('--boundary takes A.gtf,A.fa,B.fa')
    cp = '--copies' in a
    if cp: a.remove('--copies')
    if a == ['--selftest']: selftest()
    elif len(a) == 5 and a[0] == 'lift':
        m = minilift_cmd(bindir)[0]                             # the binary lifts with the Rust minilift only
        (m != sys.executable and _rust(bindir, *a, '--threads', th, '--bin', os.path.dirname(m) or '.', *(['--index', index] if index else []), *(['--copies'] if cp else []))) or lift(a[1], a[2], a[3], a[4], th, index, bindir, cp)
    elif len(a) == 3 and a[0] == 'compare':
        _rust(bindir, *a, '--threads', th, *(['--bam', bam] if bam else []), *(['--boundary', ','.join(bnd)] if bnd else [])) or compare(a[1], a[2], bam, th, bnd)
    elif len(a) >= 3 and a[0] == 'merge': _rust(bindir, *a, '--min', mink) or merge(a[1], a[2:], mink)
    elif len(a) in (5, 6) and a[0] == 'graphs': graphs(a[1], a[2], a[3], a[4], a[5] if len(a) == 6 else None, set(only.split(',')) if only else None, maxn, th)
    elif len(a) >= 6 and a[0] == 'famgraphs':
        famgraphs(a[1], a[2], a[3], a[4], a[5], a[6] if len(a) > 6 and not a[6].startswith('--') else None,
                  set(only.split(',')) if only else None, mxc, th, species, srctag)
    else: sys.exit(__doc__)
