#!/usr/bin/env python3
"""Row 2569: the family variation graph as the place every stage's result is written (an aggregator, not an engine).

    graph_aggregate.py aggregate PREFIX GRAPH_DIR      -> per family GRAPH_DIR/FAMILY/{paths.tsv, reads.tsv.gz, family.gfa,
                                                          family.sites.tsv} + GRAPH_DIR/aggregate.tsv
    graph_aggregate.py --selftest

GRAPH_DIR is made by `graph_compare.py stage` (driver stage `graph`): per family spliced.gfa = the copies (paths
FAMILY.i), their assembled transcripts (paths FAMILY.i|TRANSCRIPT_R1, `vg rna`) and, with RUSTLE_GRAPHCMP_VCF, each
copy's two haplotypes (walks HAP1 / HAP2). Nothing is computed again: the other stages' tables of PREFIX are joined onto
those paths, each one optional (a missing table leaves its columns `.`):
  copies    PREFIX.fam.copies.tsv + .fam.copy_label.tsv (by gene id), .copies.psv.tsv (PSV label), .copies.em.tsv
            (EM status and reads), .copies.copies.tsv (in_array), .flag.missing_copy.tsv (`missing`: verdict of fired rows)
  reads     PREFIX.copies.ties.tsv.gz (primary copy, tied copies), .provenance.family_reads.tsv.gz (transcript),
            .hap.reads.tsv.gz (haplotype 0 = HAP1, the VCF's left allele; 1 = HAP2), .placed.reads.tsv.gz (placed sequence)
  placed    stage `placed` (opt-in): each sequence PLACED_i a row of kind `placed` (its call and pull) on the copy holding
            >= half of the locus it was cut from; with RUSTLE_GRAPHCMP_PLACED graph_compare has put it on the graph as path
            PLACED#PLACED_i (`placed_off_graph` when minimap2 found no record on that copy)
A table keyed by another assembly's locus id (the copies stage's multicopy loci, split loci) is joined by the genome:
its locus span (from PREFIX.final.gtf / .multicopy.gtf / .copies.gtf / .gtf) onto the family copy holding >= half of it.
Reads are joined from the linear alignments (minimap2); no read is aligned to the graph (rows 2304 / 2497: no gain).
family.gfa = spliced.gfa with the haplotype walks written as paths HAP1#FAMILY.i and every path line tagged with its
paths.tsv row (GFA tags, ignored by vg / Bandage); family.sites.tsv = vgstore.sites on family.gfa (PSV / ALLELE / MIXED,
node ids of family.gfa). A family graph_compare skipped or failed (above --max-copies, RUSTLE_GRAPH_TIMEOUT) keeps the
same paths.tsv / reads.tsv.gz in genome coordinates and status `linear` in aggregate.tsv."""
import sys, os, re, io, csv, gzip, collections, bisect
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'pan_graph'))

COLS = ['path', 'kind', 'copy', 'gene_id', 'locus', 'copy_label', 'partner', 'psv_label', 'em_status', 'em_reads',
        'in_array', 'missing', 'reads_primary', 'reads_tied', 'reads', 'placed_call', 'pull']
TAG = dict(zip(COLS[1:], ['KD', 'CP', 'GI', 'LC', 'CL', 'PN', 'PV', 'ES', 'ER', 'IA', 'MS', 'RP', 'RT', 'RD', 'PC', 'PU']))

def table(p):
    if not os.path.exists(p): return []
    f = (gzip.open if p.endswith('.gz') else open)(p, 'rt')
    return csv.DictReader((l for l in f if l[0] != '#'), delimiter='\t')   # the tie table opens with a `#tie_table` key line

def spans(prefix):                                              # id (gene or transcript) -> (contig, start0, end) over the run's GTFs
    S = {}
    for g in ('final.gtf', 'multicopy.gtf', 'copies.gtf', 'gtf'):
        if not os.path.exists(f'{prefix}.{g}'): continue
        for l in open(f'{prefix}.{g}'):
            f = l.split('\t', 9)
            if len(f) < 9 or f[2] != 'exon': continue
            s, e = int(f[3]) - 1, int(f[4])
            for k in (re.search(r'gene_id "([^"]+)"', f[8]).group(1), re.search(r'transcript_id "([^"]+)"', f[8]).group(1)):
                o = S.get(k); S[k] = (f[0], min(s, o[1]), max(e, o[2])) if o and o[0] == f[0] else (f[0], s, e)
    return S

class Copies:
    """the family copies of PREFIX.fam.copies.tsv; `of(id)` = the copy holding >= half of that id's span"""
    def __init__(self, prefix):
        self.row, self.by_gene, C = {}, {}, collections.defaultdict(list)
        for r in table(f'{prefix}.fam.copies.tsv'):
            n = f"{r['family_id']}.{r['copy_idx']}"; a, b = int(r.get('locus_start') or r['start']) - 1, int(r.get('locus_end') or r['end'])
            self.row[n] = dict(family=r['family_id'], gene_id=r['gene_id'], locus=f"{r['chrom']}:{a + 1}-{b}{r['strand']}")
            self.by_gene[r['gene_id']] = n; C[r['chrom']].append((a, b, n))
        self.C = {c: (sorted(v), [x[0] for x in sorted(v)]) for c, v in C.items()}; self.S = spans(prefix); self.memo = {}
    def of(self, k):
        if k in self.by_gene: return self.by_gene[k]
        if k not in self.memo: self.memo[k] = self.at(self.S.get(k))
        return self.memo[k]
    def at(self, s):
        """(contig, start0, end) -> the copy holding >= half of it; of several (nested loci of two families), the one fitting
        it best (overlap / union; row 2569 amendment 1: by first start a locus went to the larger copy around it)"""
        best, bj = None, 0
        if s and s[0] in self.C:
            v, starts = self.C[s[0]]
            for a, b, n in v[:bisect.bisect_left(starts, s[2])]:
                o = min(b, s[2]) - max(a, s[1])
                if o >= 0.5 * (s[2] - s[1]) and o > 0 and (o / (max(b, s[2]) - min(a, s[1])), n) > (bj, best or ''): best, bj = n, o / (max(b, s[2]) - min(a, s[1]))
        return best

def placed_rows(prefix, K):
    """stage `placed` -> {PLACED#PLACED_i: (copy, call, pull)}: the copy holding >= half of the span of the locus the sequence
    was cut from (PREFIX.placed.d/contigs.bed, as graph_compare.placed_by_copy)"""
    if not os.path.exists(f'{prefix}.placed.d/contigs.bed'): return {}
    span = {f[3]: (f[0], int(f[1]), int(f[2])) for f in (l.rstrip('\n').split('\t') for l in open(f'{prefix}.placed.d/contigs.bed'))}
    tab = {r['contig']: r for r in table(f'{prefix}.placed.tsv')}; out = {}
    for r in table(f'{prefix}.placed.d/contigs.tsv'):
        n = K.at(span.get(r['locus']))
        if n: t = tab.get(r['contig'], {}); out[f"PLACED#{r['contig']}"] = (n, t.get('call', '.'), t.get('pull', '.'))
    return out

def copy_columns(prefix, K):                                    # copy -> {column: value} from the copy-level tables
    A = collections.defaultdict(lambda: collections.defaultdict(set))
    for r in table(f'{prefix}.fam.copy_label.tsv'):
        n = K.by_gene.get(r['gene_id'])
        if n: A[n]['copy_label'].add(r['copy_label']); A[n]['partner'].add(r['partner'])
    for p, key, cols in ((f'{prefix}.copies.psv.tsv', 'locus', {'psv_label': 'psv_label'}),
                         (f'{prefix}.copies.em.tsv', 'locus', {'em_status': 'status', 'em_reads': 'em'}),
                         (f'{prefix}.copies.copies.tsv', 'gene_id', {'in_array': 'in_array'})):
        for r in table(p):
            n = K.of(r[key])
            if n:
                for c, src in cols.items(): A[n][c].add(r[src])
    for r in table(f'{prefix}.flag.missing_copy.tsv'):
        n = K.of(r['locus'])
        if n and r['status'] == 'fired': A[n]['missing'].add(r['verdict'])
    out = {}
    for n, d in A.items():
        out[n] = {c: (f'{sum(float(x) for x in v):.2f}' if c == 'em_reads' else ','.join(sorted(v - {'', '.'})) or '.') for c, v in d.items()}
    return out

def read_rows(prefix, K, fams, PL=None):
    """-> {family: {read: [primary copy, set of tied copies, transcript, haplotype path]}} from the read tables"""
    R = collections.defaultdict(dict)
    def rec(f, q): return R[f].setdefault(q, ['.', set(), '.', '.', '.'])
    for r in table(f'{prefix}.copies.ties.tsv.gz'):
        n = K.of(r['locus']) if r['locus'] != 'outside' else None
        if not n or K.row[n]['family'] not in fams: continue
        x = rec(K.row[n]['family'], r['read'])
        if r['primary'] == '1': x[0] = n
        else: x[1].add(n)
    for r in table(f'{prefix}.provenance.family_reads.tsv.gz'):
        if r['transcript'] == '.': continue
        n = K.of(r['transcript']) or K.of(r['gene'])
        if n and K.row[n]['family'] in fams: rec(K.row[n]['family'], r['read'])[2] = f"{n}|{r['transcript']}"
    for r in table(f'{prefix}.hap.reads.tsv.gz'):
        n = K.of(r['gene'])
        if n and K.row[n]['family'] in fams: rec(K.row[n]['family'], r['read'])[3] = f"HAP{int(r['haplotype']) + 1}#{n}"
    for r in table(f'{prefix}.placed.reads.tsv.gz'):
        p = f"PLACED#{r['contig']}"; n = (PL or {}).get(p, (None,))[0]
        if n and K.row[n]['family'] in fams: rec(K.row[n]['family'], r['read'])[4] = p
    return R

def walk_to_path(w):                                            # GFA W walk `>1<2` -> P segment list `1+,2-`
    return ','.join(n + ('+' if o == '>' else '-') for o, n in re.findall(r'([<>])([^<>]+)', w))

def write_family(d, fam, copies, cols, reads, graph, placed=None):
    """paths.tsv + reads.tsv.gz (+ family.gfa + family.sites.tsv when graph) for one family -> aggregate.tsv row values"""
    tx_of, hap_paths, lines = {}, [], []
    if graph:
        for l in open(os.path.join(d, 'tx.info.tsv')):
            f = l.rstrip('\n').split('\t')
            if f[0] != 'Name': tx_of[f[0]] = f[2]                 # vg rna path name -> COPY|TRANSCRIPT
        for l in open(os.path.join(d, 'spliced.gfa')):
            f = l.rstrip('\n').split('\t')
            if f[0] == 'W': n = f'{f[1]}#{f[3]}'; hap_paths.append(n); lines.append(['P', n, walk_to_path(f[6]), '*'])
            else: lines.append(f)
    tx = sorted({tx_of.get(f[1], f[1]) for f in lines if f[0] == 'P' and '|' in f[1]}) if graph else sorted({x[2] for x in reads.values() if x[2] != '.'})
    hap = sorted(n for n in hap_paths if n.startswith('HAP')) if graph else sorted({x[3] for x in reads.values() if x[3] != '.'})
    placed = placed or {}; on_graph = {n for n in hap_paths if n.startswith('PLACED#')}
    cnt = collections.defaultdict(collections.Counter)
    for x in reads.values():
        if x[0] != '.': cnt[x[0]]['reads_primary'] += 1
        for n in x[1] - {x[0]}: cnt[n]['reads_tied'] += 1
        for n in {x[0]} | x[1] | {x[2], x[3], x[4]}: cnt[n]['reads'] += 1
    rows = {}
    for n in copies:
        r = dict(path=n, kind='copy', copy=n, **{k: copies[n][k] for k in ('gene_id', 'locus')}, **cols.get(n, {}))
        rows[n] = r
    for t in tx: rows[t] = dict(path=t, kind='transcript', copy=t.split('|')[0], gene_id=t.split('|', 1)[1])
    for h in hap: rows[h] = dict(path=h, kind='haplotype', copy=h.split('#', 1)[1])
    for p, (n, call, pull) in sorted(placed.items()): rows[p] = dict(path=p, kind='placed' if p in on_graph or not graph else 'placed_off_graph', copy=n, placed_call=call, pull=pull)
    for n, r in rows.items():
        for k in COLS: r.setdefault(k, str(cnt[n][k]) if k.startswith('reads') else '.')
    with open(os.path.join(d, 'paths.tsv'), 'w') as w:
        w.write('\t'.join(COLS) + '\n' + ''.join('\t'.join(r[k] for k in COLS) + '\n' for r in rows.values()))
    with io.TextIOWrapper(gzip.GzipFile(os.path.join(d, 'reads.tsv.gz'), 'wb', mtime=0)) as w:   # mtime 0: a rerun writes the same bytes
        w.write('read\tprimary_copy\ttied_copies\ttranscript\thaplotype\tplaced\n')
        for q in sorted(reads):
            x = reads[q]; w.write(f"{q}\t{x[0]}\t{','.join(sorted(x[1] - {x[0]})) or '.'}\t{x[2]}\t{x[3]}\t{x[4]}\n")
    sites = collections.Counter()
    if graph:
        with open(os.path.join(d, 'family.gfa'), 'w') as w:
            for f in lines:
                if f[0] == 'P':
                    r = rows.get(tx_of.get(f[1], f[1]))
                    if r: f = f[:4] + [f'{TAG[k]}:Z:{r[k]}' for k in COLS[1:] if r[k] not in ('.', '0')]
                w.write('\t'.join(f) + '\n')
        sites = collections.Counter(x[0] for x in write_sites(d, set(copies)))
    return [len(copies), len(tx), len(hap), sites['PSV'], sites['ALLELE'], sites['MIXED'], len(reads),
            sum(x[3] != '.' for x in reads.values()), sum(1 for n in copies if rows[n]['missing'] != '.'), len(placed), len(on_graph)]

def write_sites(d, copies):
    """family.sites.tsv: class, copy, offset (0-based on the copy's path), alleles, copies whose haplotypes differ there.
    Bubbles are found on graph.gfa (seqwish's graph, as graphcmp does): `vg rna` splits nodes at exon ends, which can
    join two neighbouring PSV bubbles (row 2569 panel, 1 of 40 families); a copy position is the same in family.gfa."""
    import vgstore, psv_colors
    rows = vgstore.sites(d, os.path.join(d, 'graph.gfa'), copies, 'graph.sites.tsv')
    seq, P = psv_colors.gfa(os.path.join(d, 'graph.gfa')); occ = steps(seq, P, copies)
    out = []
    for a, b, k, n, het in rows:
        c, off = psv_position(occ, copies, a, b) if k == 'PSV' else (het[0], int(b[0]))
        out.append((k, c, off, n, ','.join(het) or '.'))
    with open(os.path.join(d, 'family.sites.tsv'), 'w') as w:
        w.write('class\tcopy\toffset\talleles\thaplotype_copies\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in out))
    return out

def steps(seq, P, copies):                                   # -> {(copy, (node, orientation)): [(step index, start, end)]}
    occ = collections.defaultdict(list)
    for c in copies:
        t = 0
        for i, (n, o) in enumerate(P[c]): occ[(c, (n, o))].append((i, t, t + len(seq[n]))); t += len(seq[n])
    return occ

def psv_position(occ, copies, a, b):
    """-> (copy, offset of the first allele base, in the copy's own direction) on the first copy (by name) that passes a and then
    b, nearest pair (row 2569 follow-up: a copy passing a alone may leave by another route, 10 of 23 PSVs off a bubble)"""
    flip = lambda x: (x[0], '-' if x[1] == '+' else '+')
    for c in sorted(copies):
        best = None
        for i, _, e in occ.get((c, a), ()):                    # forward: a, alleles, b
            j = [x[0] for x in occ.get((c, b), ()) if x[0] > i]
            if j and (best is None or min(j) - i < best[0]): best = (min(j) - i, e)
        for i, _, _ in occ.get((c, flip(a)), ()):              # the copy runs the other way: flip(b), alleles, flip(a)
            j = [x for x in occ.get((c, flip(b)), ()) if x[0] < i]
            if j and (best is None or i - max(j)[0] < best[0]): best = (i - max(j)[0], max(j)[2])
        if best: return c, best[1]
    raise ValueError(f'no copy passes {a} then {b}')

_ONE = None
def _one(f): return _ONE(f)                                     # worker side of aggregate's pool: the family closure, inherited by fork

def aggregate(prefix, gdir):
    status = {r['family']: r['status'] for r in table(os.path.join(gdir, 'summary.tsv'))}
    K = Copies(prefix); cols = copy_columns(prefix, K); PL = placed_rows(prefix, K); R = read_rows(prefix, K, set(status), PL)
    pf = collections.defaultdict(dict)
    for p, v in PL.items(): pf[K.row[v[0]]['family']][p] = v
    byfam = collections.defaultdict(dict)
    for n, r in K.row.items(): byfam[r['family']][n] = r
    def one(f):
        d = os.path.join(gdir, f); graph = status[f] == 'ok' and os.path.exists(os.path.join(d, 'spliced.gfa'))
        os.makedirs(d, exist_ok=True)
        return [f, 'graph' if graph else f'linear: {status[f]}'] + write_family(d, f, byfam[f], cols, R.get(f, {}), graph, pf.get(f))
    fams = sorted(status, key=lambda x: (len(x), x))
    # families side by side (2026-12-21), as graph_compare: RUSTLE_GRAPH_JOBS forked workers (unset = a quarter of the CPUs; 1 = here)
    jobs = int(os.environ.get('RUSTLE_GRAPH_JOBS') or max(1, len(os.sched_getaffinity(0)) // 4))
    if jobs > 1 and len(fams) > 1:
        global _ONE; _ONE = one
        import multiprocessing; from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(min(jobs, len(fams)), mp_context=multiprocessing.get_context('fork')) as pool:
            out = list(pool.map(_one, fams, chunksize=4))
    else: out = [one(f) for f in fams]
    with open(os.path.join(gdir, 'aggregate.tsv'), 'w') as w:
        w.write('family\tstatus\tcopies\ttranscript_paths\thaplotype_paths\tPSV\tALLELE\tMIXED\treads\treads_on_haplotype\tcopies_missing_fired\tplaced\tplaced_on_graph\n')
        w.write(''.join('\t'.join(map(str, r)) + '\n' for r in out))
    g = [r for r in out if r[1] == 'graph']
    print(f"{len(g)} of {len(out)} families on a graph ({len(out) - len(g)} linear); reads {sum(r[8] for r in g)} on graphs, "
          f"{sum(r[8] for r in out) - sum(r[8] for r in g)} linear -> {os.path.join(gdir, 'aggregate.tsv')}")

def selftest():
    import tempfile
    with tempfile.TemporaryDirectory() as t:
        P = f'{t}/g'; G = f'{t}/graph'; os.makedirs(f'{G}/F1'); os.makedirs(f'{G}/F2')
        open(f'{P}.fam.copies.tsv', 'w').write('family_id\tcopy_idx\tgene_id\tchrom\tstart\tend\tstrand\tlocus_start\tlocus_end\n'
            'F1\t0\tgA\tc1\t1\t100\t+\t1\t100\nF1\t1\tgB\tc1\t201\t300\t+\t201\t300\nF2\t0\tgC\tc2\t1\t50\t+\t1\t50\nF2\t1\tgD\tc2\t101\t150\t+\t101\t150\n')
        open(f'{P}.final.gtf', 'w').write('c1\tx\texon\t1\t40\t.\t+\t.\tgene_id "gA"; transcript_id "tA";\nc1\tx\texon\t61\t100\t.\t+\t.\tgene_id "gA"; transcript_id "tA";\n'
                                          'c1\tx\texon\t205\t300\t.\t+\t.\tgene_id "MC_gB"; transcript_id "tB";\n')
        open(f'{P}.fam.copy_label.tsv', 'w').write('gene_id\tfamily_id\tcopy_label\tpartner\ngA\tF1\tcopy\tgB\ngB\tF1\tcopy\tgA\n')
        open(f'{P}.copies.em.tsv', 'w').write('locus\tplaced\tmax\tem\tkept\tstatus\nMC_gB\t3\t3\t2.5\t1\texpressed\n')
        open(f'{P}.flag.missing_copy.tsv', 'w').write('locus\tstatus\tverdict\ngA\tfired\tscattered\ngB\tquiet\tx\n')
        with gzip.open(f'{P}.copies.ties.tsv.gz', 'wt') as w:
            w.write('#tie_table\t[]\nread\tlocus\tgap\tbest_ms\tprimary\nr1\tgA\t0\t9\t1\nr1\tMC_gB\t0\t9\t0\nr2\tMC_gB\t0\t9\t1\nr3\toutside\t0\t9\t1\nr4\tgC\t0\t9\t1\n')
        with gzip.open(f'{P}.provenance.family_reads.tsv.gz', 'wt') as w: w.write('read\ttranscript\tgene\nr1\ttA\tgA\nr3\t.\t.\n')
        with gzip.open(f'{P}.hap.reads.tsv.gz', 'wt') as w: w.write('gene\tread\thaplotype\ngA\tr1\t1\n')
        open(f'{G}/summary.tsv', 'w').write('family\tcopies\tstatus\nF1\t2\tok\nF2\t2\tskipped: above --max-copies\n')
        open(f'{G}/F1/tx.info.tsv', 'w').write('Name\tLength\tTranscripts\tHaplotypes\nF1.0|tA_R1\t80\tF1.0|tA\tF1.0\n')
        # copy F1.0 = 1 2 3, F1.1 = 1 4 3 (a PSV: node 2 v 4), HAP2 of F1.0 = 1 5 3 (third base at that PSV: MIXED), transcript = 1 3
        open(f'{G}/F1/spliced.gfa', 'w').write('H\tVN:Z:1.1\nS\t1\tACGTACGTAC\nS\t2\tA\nS\t3\tGGGGTTTTCC\nS\t4\tC\nS\t5\tT\n'
            'P\tF1.0\t1+,2+,3+\t*\nP\tF1.1\t1+,4+,3+\t*\nP\tF1.0|tA_R1\t1+,3+\t*\nW\tHAP1\t0\tF1.0\t0\t21\t>1>2>3\nW\tHAP2\t0\tF1.0\t0\t21\t>1>5>3\n'
            'W\tPLACED\t0\tPLACED_0\t0\t21\t>1>4>3\n')
        os.makedirs(f'{P}.placed.d')                            # stage `placed`: PLACED_0 cut at gA (copy F1.0), PLACED_1 at a locus outside the families
        open(f'{P}.placed.d/contigs.bed', 'w').write('c1\t0\t100\tgA\nc9\t0\t100\tgZ\n')
        open(f'{P}.placed.d/contigs.tsv', 'w').write('contig\tgroup\tlocus\tread\tlength\nPLACED_0\tgA\tgA\t.\t21\nPLACED_1\tgZ\tgZ\t.\t21\n')
        open(f'{P}.placed.tsv', 'w').write('contig\tpull\tcall\nPLACED_0\t0.002\tapart\nPLACED_1\t0.5\tpulls_locus\n')
        with gzip.open(f'{P}.placed.reads.tsv.gz', 'wt') as w: w.write('read\tcontig\tms_lead\nr2\tPLACED_0\t40\nr9\tPLACED_1\t40\n')
        open(f'{G}/F1/graph.gfa', 'w').write('H\tVN:Z:1.0\nS\t1\tACGTACGTAC\nS\t2\tA\nS\t3\tGGGGTTTTCC\nS\t4\tC\nS\t5\tT\n'
            'P\tF1.0\t1+,2+,3+\t*\nP\tF1.1\t1+,4+,3+\t*\nP\tHAP1#F1.0\t1+,2+,3+\t*\nP\tHAP2#F1.0\t1+,5+,3+\t*\n')
        # psv_position: F.0 passes flank 1 but leaves by node 9; F.1 / F.2 run 1 -> allele -> 3 (F.2 the other way round)
        S0 = {'1': 'AC', '2': 'G', '4': 'T', '3': 'TT', '9': 'CCC'}
        P0 = {'F.0': [('1', '+'), ('9', '+')], 'F.1': [('9', '+'), ('1', '+'), ('2', '+'), ('3', '+')], 'F.2': [('3', '-'), ('4', '-'), ('1', '-')]}
        o = steps(S0, P0, P0)
        assert psv_position(o, P0, ('1', '+'), ('3', '+')) == ('F.1', 5), psv_position(o, P0, ('1', '+'), ('3', '+'))
        assert psv_position(o, {'F.0': 1, 'F.2': 1}, ('1', '+'), ('3', '+')) == ('F.2', 2)
        aggregate(P, G)
        A = {r['family']: r for r in table(f'{G}/aggregate.tsv')}
        assert A['F1']['status'] == 'graph' and A['F2']['status'].startswith('linear'), A
        assert (A['F1']['PSV'], A['F1']['MIXED'], A['F1']['transcript_paths'], A['F1']['haplotype_paths'], A['F1']['reads']) == ('1', '1', '1', '2', '2'), A['F1']
        assert A['F2']['reads'] == '1' and not os.path.exists(f'{G}/F2/family.gfa')
        assert (A['F1']['placed'], A['F1']['placed_on_graph'], A['F2']['placed']) == ('1', '1', '0'), A
        p = {r['path']: r for r in table(f'{G}/F1/paths.tsv')}
        assert p['F1.0']['missing'] == 'scattered' and p['F1.1']['missing'] == '.' and p['F1.1']['em_reads'] == '2.50', p['F1.1']   # MC_gB joined by span
        assert (p['F1.0']['reads_primary'], p['F1.1']['reads_primary'], p['F1.1']['reads_tied']) == ('1', '1', '1'), p
        assert p['F1.0|tA']['reads'] == '1' and p['HAP2#F1.0']['reads'] == '1' and p['HAP1#F1.0']['reads'] == '0'
        assert (p['PLACED#PLACED_0']['kind'], p['PLACED#PLACED_0']['copy'], p['PLACED#PLACED_0']['placed_call'], p['PLACED#PLACED_0']['reads']) == ('placed', 'F1.0', 'apart', '1')
        r = {x['read']: x for x in table(f'{G}/F1/reads.tsv.gz')}
        assert r['r1']['primary_copy'] == 'F1.0' and r['r1']['tied_copies'] == 'F1.1' and r['r1']['haplotype'] == 'HAP2#F1.0' and r['r1']['transcript'] == 'F1.0|tA'
        assert r['r2']['placed'] == 'PLACED#PLACED_0' and r['r1']['placed'] == '.'
        gfa = open(f'{G}/F1/family.gfa').read()
        assert open(f'{G}/F1/family.sites.tsv').read().splitlines()[1:] == ['PSV\tF1.0\t10\t2\t.', 'MIXED\tF1.0\t10\t1\tF1.0'], open(f'{G}/F1/family.sites.tsv').read()
        assert 'P\tHAP2#F1.0\t1+,5+,3+\t*' in gfa and 'P\tPLACED#PLACED_0\t1+,4+,3+\t*\tKD:Z:placed' in gfa and 'MS:Z:scattered' in gfa and '\tKD:Z:transcript' in gfa
    print('graph_aggregate selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[:1] == ['aggregate'] and len(a) == 3: aggregate(a[1], a[2])
    elif a[:1] == ['--selftest']: selftest()
    else: sys.exit(__doc__)
