#!/usr/bin/env python3
"""One variation graph per ortholog group, the species' transcripts laid on it as paths (2026-11-26, user: "lets start
making our own graph"). The graph is the shared coordinate system of the pan-transcriptome; no read is aligned to it.

    gene_graph.py SPECIES.tsv OUT_DIR GENE[,GENE...]      (tools of the pixi `graph` environment on PATH)
    gene_graph.py --selftest

SPECIES.tsv: tag <tab> genome.fa <tab> annotation.gff[.gz] [<tab> assembly.gtf], one line per species. Exon lines of
the annotation must carry `gene=SYMBOL` and `transcript_id=` or `Parent=` (RefSeq GFF, Liftoff GFF). The annotation
places the locus; with an assembly GTF the transcript paths are the assembled transcripts on the gene's strand that
lie whole inside the locus (the annotation's transcripts otherwise).
Per gene: each species' locus (the gene's exons +- PAD, turned to the gene's strand) is one path named by the tag ->
minimap2 between each pair of loci (asm20, primary chains only, so a repeat in an intron does not tie two places together) ->
seqwish -> `vg rna` adds every transcript as a path. A JUNCTION is an edge a transcript path uses that its own genome
path does not; two species share a junction when their transcripts use the same edge.
Writes OUT_DIR/GENE/{loci.fa,graph.gfa,tx.gtf,spliced.gfa,junctions.tsv} and OUT_DIR/summary.tsv.
junctions.tsv, per junction and species: `used` (a transcript uses the edge), `site` (no transcript uses it, both nodes
lie on the species' genome path) or `absent`.
DEFAULT since 2026-12-09 (user; registers 2260-2265): junctions.tsv holds junctions by their POSITION on each copy's path
(`graph_compare.py`: the introns of tx.gtf, `site` = carried to the copy), because node pairs merge or lose introns
where a copy folds; the node table above is kept as junctions.node.tsv. PAN_JUNCTIONS=node = the node table alone (the
default before), PAN_JUNCTIONS=near = two bases per intron end (`--near-ends`, opt-in).
PAN_CODON_LINKS=1 (opt-in, register 2274; needs parasail): besides the DNA alignments, seqwish gets the protein alignments
(BLOSUM62) of every two loci whose transcripts' longest open reading frames pass the family rule, written codon by codon
(`graph_names.orf_links`). Loci without transcripts get none. PAN_CODON_LINKS=unaligned (register 2275): only for pairs of
loci with no DNA alignment record between them.
The summary's `folded` = share of the loci's bases on a node that the same locus passes more than once (register 2260).
shortcut: an ortholog group = the same gene symbol in every annotation, on one contig and strand; use NCBI
gene_orthologs when genes without a shared symbol are wanted.
shortcut: `site` compares nodes, so an indel that touches the splice site reads as `absent`; add a base-level check of
the site before quoting gains and losses of splice sites."""
import sys, os, re, gzip, subprocess, collections, shutil
from concurrent.futures import ThreadPoolExecutor
PAD = 2000
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')

def sh(cmd, out=None, inp=None):
    # RUSTLE_GRAPH_TIMEOUT=S (unset = none): a tool call longer than S seconds stops the family (stage `graph` keeps it linear)
    try: r = subprocess.run(cmd, input=inp, stdout=open(out, 'w') if out else subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=float(os.environ.get('RUSTLE_GRAPH_TIMEOUT') or 0) or None)
    except subprocess.TimeoutExpired: sys.exit(f'{cmd[0]} timed out after {os.environ["RUSTLE_GRAPH_TIMEOUT"]} s')
    if r.returncode: sys.exit(f'{cmd[0]} failed: {r.stderr[-400:]}')
    return r.stdout

def exons_of(gff, genes):                                       # gene -> [(contig, strand, start0, end, transcript)]
    E = collections.defaultdict(list)
    for l in (gzip.open(gff, 'rt') if gff.endswith('.gz') else open(gff)):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        g = re.search(r'(?:^|;)gene=([^;]+)', f[8])
        if not g or g.group(1) not in genes: continue
        t = re.search(r'(?:^|;)transcript_id=([^;]+)', f[8]) or re.search(r'(?:^|;)Parent=([^;]+)', f[8])
        if t: E[g.group(1)].append((f[0], f[6], int(f[3]) - 1, int(f[4]), t.group(1)))
    return E

def assembled(gtf):                                             # contig -> [(strand, start0, end, transcript)]
    A = collections.defaultdict(list)
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon': A[f[0]].append((f[6], int(f[3]) - 1, int(f[4]), re.search(r'transcript_id "([^"]+)"', f[8]).group(1)))
    return A

def frame(genome, ex):                                          # -> contig, strand, start0, end of the locus (the exons +- PAD)
    c, strand = ex[0][0], ex[0][1]
    size = int(next(l.split('\t')[1] for l in open(genome + '.fai') if l.split('\t')[0] == c))
    return c, strand, max(0, min(e[2] for e in ex) - PAD), min(size, max(e[3] for e in ex) + PAD)

def locus(genome, ex, asm=None):                                # -> (sequence on the gene's strand, {transcript: local exons})
    c, strand, a, b = frame(genome, ex)
    seq = ''.join(sh(['samtools', 'faidx', genome, f'{c}:{a + 1}-{b}']).split('\n')[1:]).upper()
    T = collections.defaultdict(set)
    if asm is not None:                                         # shortcut: scans the contig's exons per gene, index them for a genome-wide run
        mine = [x for x in asm.get(c, ()) if x[0] == strand]; out = {x[3] for x in mine if x[1] < a or x[2] > b}
        ex = [(c, strand, s, e, t) for _, s, e, t in mine if t not in out and s < b]
    for _, _, s, e, t in ex: T[t].add((s - a, e - a) if strand == '+' else (b - e, b - s))
    return (seq if strand == '+' else seq.translate(COMP)[::-1]), {t: sorted(v) for t, v in T.items()}

def build(out, loci, links='', drop=(), store=None):           # loci: {tag: (sequence, {transcript: local exons})}; links: more PAF lines for seqwish; drop: frozenset pairs of tags whose DNA alignment is left out (their links replace it); store: ({name: sequence}, [PAF lines]) = vgstore paths (e.g. HAP1#tag) tied exactly, kept out of loci.fa / loci.paf so no reader of those sees them
    os.makedirs(out, exist_ok=True); p = lambda x: os.path.join(out, x)
    for tag, (seq, _) in loci.items(): open(p(tag + '.fa'), 'w').write(f'>{tag}\n{seq}\n')
    tags = list(loci); sh(['cat'] + [p(t + '.fa') for t in tags], p('loci.fa'))
    with open(p('tx.gtf'), 'w') as f:
        for tag, (_, T) in loci.items():
            for t, ex in T.items():
                for s, e in ex: f.write(f'{tag}\tpan\texon\t{s + 1}\t{e}\t.\t+\t.\tgene_id "g"; transcript_id "{tag}|{t}";\n')
    with open(p('loci.paf'), 'w') as f:                         # pair by pair: with all loci in one run every hit beside the self hit is a secondary
        rest = lambda i: ''.join(f'>{t}\n{loci[t][0]}\n' for t in tags[i + 1:])
        with ThreadPoolExecutor(max(1, len(os.sched_getaffinity(0)) // 4)) as pool:   # one call per target, the later loci as its queries on stdin: a query maps alone against a one-locus index, so the output is the pair-by-pair one byte for byte (checked 2026-12-11 on 46 / 101 / 197 copies) without a process per pair
            for o in pool.map(lambda i: sh(['minimap2', '-c', '-x', 'asm20', '--secondary=no', '-t', '4', p(tags[i] + '.fa'), '-'], inp=rest(i)), range(len(tags) - 1)): f.write(o if not drop else ''.join(l + '\n' for l in o.splitlines() if frozenset((l.split('\t')[0], l.split('\t')[5])) not in drop))
    mode = os.environ.get('PAN_CODON_LINKS', '0')
    if not links and mode in ('1', 'unaligned'):                # opt-in (register 2274): proteins of the transcripts' open reading frames, aligned, codon by codon
        skip = {frozenset((c[0], c[5])) for c in (l.split('\t') for l in open(p('loci.paf')))} if mode == 'unaligned' else ()   # register 2275: only pairs the DNA alignment leaves apart
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import graph_names; links = graph_names.orf_links(loci, skip)[0]
    if links: open(p('loci.paf'), 'a').write(links)             # e.g. protein alignments written codon by codon (graph_names.py, register 2273)
    if store and store[0]:
        open(p('store.fa'), 'w').write(open(p('loci.fa')).read() + ''.join(f'>{n}\n{q}\n' for n, q in store[0].items()))
        open(p('store.paf'), 'w').write(open(p('loci.paf')).read() + ''.join(l + '\n' for l in store[1]))
        sh(['seqwish', '-s', p('store.fa'), '-p', p('store.paf'), '-g', p('graph.gfa')])
    else: sh(['seqwish', '-s', p('loci.fa'), '-p', p('loci.paf'), '-g', p('graph.gfa')])
    sh(['vg', 'convert', '-g', p('graph.gfa'), '-p'], p('graph.pg'))
    sh(['vg', 'rna', '-n', p('tx.gtf'), '-r', '-c', 'no', '-i', p('tx.info.tsv'), p('graph.pg')], p('spliced.pg'))
    sh(['vg', 'convert', '-f', p('spliced.pg')], p('spliced.gfa'))
    of = {}                                                     # transcript path -> species (the reference path it lies on)
    for l in list(open(p('tx.info.tsv')))[1:]:
        c = l.rstrip('\n').split('\t'); of[c[0]] = c[3]
    P, bp, L = {}, 0, {}
    for l in open(p('spliced.gfa')):
        c = l.rstrip('\n').split('\t')
        if c[0] == 'S': bp += len(c[2]); L[c[1]] = len(c[2])
        if c[0] == 'P': P[c[1]] = c[2].split(',')
    edges = {t: set(zip(P[t], P[t][1:])) for t in loci}; nodes = {t: {x[:-1] for x in P[t]} for t in loci}
    J = collections.defaultdict(collections.Counter)            # junction edge -> species -> transcripts using it
    for name, steps in P.items():
        if name in loci or name not in of: continue               # a store path (vgstore HAP1#tag / xlift famgraphs HAP1:tag): no transcript
        for e in set(zip(steps, steps[1:])) - edges[of[name]]: J[e][of[name]] += 1
    with open(p('junctions.tsv'), 'w') as f:
        f.write('from\tto\tspecies_using\t' + '\t'.join(loci) + '\n')
        for (x, y), u in sorted(J.items(), key=lambda kv: (int(kv[0][0][:-1]), int(kv[0][1][:-1]))):
            st = ['used' if u[t] else 'site' if x[:-1] in nodes[t] and y[:-1] in nodes[t] else 'absent' for t in loci]
            f.write(f'{x}\t{y}\t{len(u)}\t' + '\t'.join(st) + '\n')
    n = collections.Counter(len(u) for u in J.values()); mode = os.environ.get('PAN_JUNCTIONS', 'position')
    folded = sum(L[x] * k for t in loci for x, k in collections.Counter(s[:-1] for s in P[t]).items() if k > 1) / sum(L[s[:-1]] for t in loci for s in P[t])
    if mode != 'node':                                          # default (register 2264): junctions.tsv by position on each copy's path, see graph_compare.py
        if mode not in ('position', 'near'): sys.exit(f'PAN_JUNCTIONS={mode}: node, position or near')
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import graph_compare
        os.replace(p('junctions.tsv'), p('junctions.node.tsv'))
        rust = None if os.environ.get('RUSTLE_GRAPH_COMPARE_PYTHON') == '1' else os.environ.get('RUSTLE_GRAPH_COMPARE_BIN') or shutil.which('graph_compare')
        if rust:                                                # the same table from src/graph_compare.rs (register 2359), about 6 x faster
            sh([rust, 'junctions', out, p('junctions.tsv')] + ['--near-ends'] * (mode == 'near'))
            rows = [(c[0], c[1], int(c[2])) for c in (l.split('\t') for l in list(open(p('junctions.tsv')))[1:])]
        else: rows = graph_compare.junction_table(out, p('junctions.tsv'), mode == 'near')
        J = {r[:2]: None for r in rows}; n = collections.Counter(r[2] for r in rows)
    return {'species': len(loci), 'graph_bp': bp, 'longest_locus': max(len(s) for s, _ in loci.values()),
            'transcripts': len(P) - len(loci), 'junctions': len(J), 'used_by_all': n[len(loci)], 'used_by_one': n[1], 'folded': round(folded, 4)}

def selftest():
    import random, tempfile
    random.seed(7); r = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
    mut = lambda s, k: ''.join(random.choice('ACGT') if random.random() < k else c for c in s)
    e1, i1, e2, i2, e3 = r(300), r(700), r(250), r(900), r(400)
    A = e1 + i1 + e2 + i2 + e3
    B = mut(e1, .02) + mut(i1, .03)[:500] + mut(e2, .02) + mut(i2, .03)[:800] + mut(e3, .02)
    a = [(0, 300), (1000, 1250), (2150, 2550)]; b = [(0, 300), (800, 1050), (1850, 2250)]
    with tempfile.TemporaryDirectory() as d:
        s = build(d, {'spA': (A, {'full': a, 'skip': [a[0], a[2]]}), 'spB': (B, {'full': b})})
        rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(d, 'junctions.tsv'))][1:]
    assert s['transcripts'] == 3 and s['junctions'] == 3 and s['used_by_all'] == 2, s
    assert sorted(x[3:] for x in rows) == [['used', 'site'], ['used', 'used'], ['used', 'used']], rows   # the skip junction: B has the site, no transcript
    assert s['graph_bp'] < 1.2 * len(A) and s['folded'] == 0, s                      # the two loci were merged, not laid side by side
    assert os.environ.get('PAN_JUNCTIONS') is None              # the run above = the default, by position
    for mode in ('node', 'near'):                               # the same three junctions as node pairs and with two-base ends
        os.environ['PAN_JUNCTIONS'] = mode
        with tempfile.TemporaryDirectory() as d:
            s2 = build(d, {'spA': (A, {'full': a, 'skip': [a[0], a[2]]}), 'spB': (B, {'full': b})})
            rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(d, 'junctions.tsv'))][1:]; assert os.path.exists(os.path.join(d, 'junctions.node.tsv')) == (mode != 'node')
        assert sorted(x[3:] for x in rows) == [['used', 'site'], ['used', 'used'], ['used', 'used']] and s2 == s, (mode, rows, s2)
    del os.environ['PAN_JUNCTIONS']
    with tempfile.TemporaryDirectory() as d:                    # an assembly GTF replaces the annotation's transcripts; minus strand is turned
        fa = os.path.join(d, 'g.fa'); open(fa, 'w').write('>c\n' + r(9000) + '\n'); sh(['samtools', 'faidx', fa])
        asm = {'c': [('-', 3100, 3200, 'in'), ('-', 3900, 4000, 'in'), ('-', 3100, 3200, 'out'), ('-', 8000, 8100, 'out'), ('+', 3100, 3200, 'plus')]}
        seq, T = locus(fa, [('c', '-', 3000, 3300, 'ann'), ('c', '-', 3800, 4000, 'ann')], asm)
    assert len(seq) == 5000 and T == {'in': [(2000, 2100), (2800, 2900)]}, T
    print('selftest ok', s)

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    table, out, genes = sys.argv[1], sys.argv[2], sys.argv[3].split(',')
    sp = [(l.rstrip('\n').split('\t') + [''])[:4] for l in open(table) if l.strip() and not l.startswith('#')]
    E = {x[0]: exons_of(x[2], set(genes)) for x in sp}; A = {x[0]: assembled(x[3]) if x[3] else None for x in sp}
    os.makedirs(out, exist_ok=True); first = True
    with open(os.path.join(out, 'summary.tsv'), 'w') as S:
        for g in genes:
            bad = [x[0] for x in sp if len({e[:2] for e in E[x[0]][g]}) != 1]
            if bad: print(f'{g}: skipped, not on exactly one contig and strand in {",".join(bad)}'); continue
            s = build(os.path.join(out, g), {x[0]: locus(x[1], E[x[0]][g], A[x[0]]) for x in sp})
            if first: S.write('gene\t' + '\t'.join(s) + '\n'); first = False
            S.write(g + '\t' + '\t'.join(str(v) for v in s.values()) + '\n'); S.flush()
            print(g, s, flush=True)
