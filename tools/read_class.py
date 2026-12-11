#!/usr/bin/env python3
"""Per read with a near-tied alignment at another locus: is it SHARED (nothing in the read tells the places apart) or
CONTESTED (the places differ in at least one base, indel or intron position)? Register rows 2090 / 2091.

    read_class.py ASSEMBLY.gtf BAM TIES.tsv.gz OUT_PREFIX [--threads N]
    read_class.py --selftest

TIES.tsv.gz is the shared tie table (tools/tie_table.py: read, locus, ms gap). For every read it lists at two or more loci,
the best-`ms` record at each locus is read from the BAM (needs `--eqx`, as the pipeline's `map` stage writes). Two
alignments of one read have the same SHAPE when their CIGARs are equal in the read's own orientation with intron lengths
dropped: then they differ in no matched or mismatched base, no indel, no clipped base and no intron position.
Against the read's primary, every other locus within 10 `ms` of it is `identical` (same shape) or `different`.
  shared            identical loci only: the read belongs to every one of those places
  contested         different loci only: the primary is kept; measured on HG002 it is right about 7 times in 10 there,
                    and no rule tried places these reads better (rows 2089, 2090)
  shared_contested  both: the read belongs to its identical places, and a place that differs is near-tied as well
                    (the first version called these `contested` and hid the sharing: row 2091, V1)
Reads with no rival locus are CLEAR and are not listed.

OUT_PREFIX.read_class.tsv.gz   read, class, primary_locus, identical_loci, different_loci
OUT_PREFIX.read_class.loci.tsv locus, reads_shared (reads with an identical locus), reads_contested (reads with a different
                               locus); a shared_contested read counts in both; counted at the primary's locus
--placed PREFIX.placed (the tables of stage `placed`; register 2154): the same two tables also say which reads sit on a
sequence the reference lacks at their locus. Column placed_sequence = PLACED_i:call (apart / pulls_locus / alone) for a
read whose primary, aligned again, is on that sequence ahead of the genome; such a read with no near-tied rival is listed
with class `clear`. Loci table: reads_on_placed. A mark beside the class, never a class of its own (a contested read can
carry it). The sequence is a copy OR an allele the reference lacks; `apart` is not a proof of a copy."""
import sys, os, re, gzip, argparse, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eq_classes as E
BAND = 10
GEX = IDX = None    # the loci's exons per (contig, strand), as the tie table reads them (set in main, inherited by the workers)

def locus_of(r, contig):
    """the locus the tie table gives this record: most exon bases on the transcript's strand (eq_classes / tie_table).
    Audit 2026-12-03: `fetch` took every record inside a locus's span, so a locus inside another's span got its records too."""
    k = (contig, E.tx_strand(r))
    if k not in IDX: return None
    ov = E.overlap_genes([(x + 1, b) for x, b in r.get_blocks()], GEX[k], *IDX[k])
    return E.pick_locus(r, ov) if ov else None

def shape(cigartuples, reverse):
    """the CIGAR as the read sees it: read orientation, intron lengths dropped"""
    c = [(op, 0 if op == 3 else n) for op, n in cigartuples]
    return tuple(reversed(c)) if reverse else tuple(c)

def no_eqx(cigars):
    """True when the alignments carry M and no = / X: match and mismatch cannot be told apart (the file was not written with --eqx)"""
    ops = {op for c in cigars for op, _ in c}
    return 0 in ops and not ops & {7, 8}

def check_eqx(bam, n=2000):
    import pysam
    cg = []
    for r in pysam.AlignmentFile(bam).fetch(until_eof=True):
        if r.is_unmapped or not r.cigartuples: continue
        cg.append(r.cigartuples)
        if len(cg) >= n: break
    if no_eqx(cg): sys.exit(f'{os.path.basename(sys.argv[0])}: {bam} has M in its CIGARs and no = / X: it needs alignments written with --eqx (the pipeline stage `map` writes them). Nothing written.')

def classify(recs):
    """recs {locus: (ms, is_primary, shape)} of one read -> (class, primary locus, identical loci, different loci) or None"""
    pr = [(l, v) for l, v in recs.items() if v[1]]
    if not pr: return None
    pl, (pms, _, psh) = pr[0]
    same = sorted(l for l, v in recs.items() if l != pl and v[0] >= pms - BAND and v[2] == psh)
    diff = sorted(l for l, v in recs.items() if l != pl and v[0] >= pms - BAND and v[2] != psh)
    if not same and not diff: return None
    return ('shared_contested' if same and diff else 'contested' if diff else 'shared'), pl, same, diff

def load_placed(prefix):
    """-> {read: (contig:call, locus)} for the reads ON a placed sequence (ms lead > 0), from PREFIX.tsv and PREFIX.reads.tsv.gz"""
    with open(prefix + '.tsv') as f:
        h = f.readline().rstrip('\n').split('\t'); info = {x[0]: (x[h.index('call')], x[h.index('locus')]) for x in (l.rstrip('\n').split('\t') for l in f)}
    on = {}
    with gzip.open(prefix + '.reads.tsv.gz', 'rt') as f:
        f.readline()
        for l in f:
            q, c, lead = l.rstrip('\n').split('\t')
            if c in info and lead.lstrip('-').isdigit() and int(lead) > 0: on[q] = (f'{c}:{info[c][0]}', info[c][1])
    return on

def loci_of(gtf, attr=None):
    """-> {gene_id: (chrom, start0, end)} from the exon lines; with attr also the value of that attribute on the gene's
    lines: {gene_id: [chrom, start0, end, value or None]} (the one reader of locus spans: psv_labels, place_reassign)"""
    L = {}; A = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9 or f[2] not in ('exon', 'transcript'): continue
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        if attr:
            m = re.search(attr + ' "([^"]+)"', f[8])
            if m: A[g] = m.group(1)
        if f[2] != 'exon': continue
        s, e = int(f[3]) - 1, int(f[4]); x = L.get(g); L[g] = (f[0], min(s, x[1]) if x else s, max(e, x[2]) if x else e)
    return L if attr is None else {g: [*v, A.get(g)] for g, v in L.items()}

_B = {}

def fetch(job):
    """one locus: per wanted read its best-`ms` record there -> {read: (ms, is_primary, shape)}; a primary wins over a secondary"""
    import pysam
    bam, g, c, s, e, want = job; best = {}
    B = _B.get(bam) or _B.setdefault(bam, pysam.AlignmentFile(bam))      # one handle per worker, not one per locus
    if c not in B.references: return g, best
    for r in B.fetch(c, s, e):
        q = r.query_name
        if q not in want or r.is_unmapped or r.is_supplementary: continue
        if r.reference_end <= s or r.reference_start >= e: continue
        if GEX is not None and locus_of(r, c) != g: continue
        ms = r.get_tag('ms') if r.has_tag('ms') else r.get_tag('AS') if r.has_tag('AS') else 0; pri = not r.is_secondary
        if q in best and (best[q][1], best[q][0]) >= (pri, ms): continue
        best[q] = (ms, pri, shape(r.cigartuples, r.is_reverse))
    return g, best

def main(gtf, bam, ties, out, threads, placed=None):
    from multiprocessing import Pool
    check_eqx(bam)
    global GEX, IDX
    meta, GEX = E.load_loci(gtf); IDX = {k: ([x for x, _, _ in v], max(b - x for x, b, _ in v)) for k, v in GEX.items()}
    L = {g: (m[0], m[1] - 1, m[2]) for g, m in meta.items()}      # = loci_of(gtf), without parsing the GTF a second time
    at = collections.defaultdict(set)
    with gzip.open(ties, 'rt') as f:
        for l in f:
            if l[0] == '#' or l.startswith('read\t'): continue
            q, g, gap = l.rstrip('\n').split('\t')[:3]
            if g in L and int(gap) <= BAND: at[q].add(g)
    reads_at = collections.defaultdict(set)
    for q, gs in at.items():
        if len(gs) >= 2:
            for g in gs: reads_at[g].add(q)
    jobs = sorted(((bam, g, *L[g], reads_at[g]) for g in reads_at), key=lambda j: -len(j[5]))
    R = collections.defaultdict(dict)
    with Pool(threads) as P:
        for g, best in P.imap_unordered(fetch, jobs):
            for q, v in best.items(): R[q][g] = v
    n = collections.Counter(); per = collections.defaultdict(collections.Counter)
    on = load_placed(placed) if placed else {}; col = (lambda q: '\t' + on[q][0] if q in on else '\t.') if placed else (lambda q: '')
    for q, (_, g) in on.items(): per[g]['placed'] += 1
    with gzip.open(out + '.read_class.tsv.gz.tmp', 'wt') as w:
        w.write('read\tclass\tprimary_locus\tidentical_loci\tdifferent_loci' + ('\tplaced_sequence' if placed else '') + '\n')
        for q in sorted(set(R) | set(on)):
            k = classify(R[q]) if q in R else None
            if k is None:
                if q in R: n['primary on no listed locus, or no rival within the band'] += 1
                if q in on: n['clear, on a placed sequence'] += 1; w.write(f'{q}\tclear\t{on[q][1]}\t.\t.{col(q)}\n')
                continue
            c, pl, same, diff = k; n[c] += 1; per[pl]['shared'] += bool(same); per[pl]['contested'] += bool(diff); n['tied, on a placed sequence'] += q in on
            w.write(f'{q}\t{c}\t{pl}\t{",".join(same) or "."}\t{",".join(diff) or "."}{col(q)}\n')
    with open(out + '.read_class.loci.tsv.tmp', 'w') as w:
        w.write('locus\treads_shared\treads_contested' + ('\treads_on_placed' if placed else '') + '\n')
        for g in sorted(per): w.write(f'{g}\t{per[g]["shared"]}\t{per[g]["contested"]}' + (f'\t{per[g]["placed"]}' if placed else '') + '\n')
    for x in ('.read_class.tsv.gz', '.read_class.loci.tsv'): os.replace(out + x + '.tmp', out + x)
    print(f'read_class: {len(R)} reads at two or more loci: shared {n["shared"]}, contested {n["contested"]}, shared_contested {n["shared_contested"]}, not classed {n["primary on no listed locus, or no rival within the band"]}' + (f'; on a placed sequence {len(on)} (clear {n["clear, on a placed sequence"]}, tied {n["tied, on a placed sequence"]})' if placed else '') + f' -> {out}.read_class.tsv.gz')

def selftest():
    f, r = False, True
    assert shape([(7, 10), (3, 500), (8, 1), (7, 5)], f) == shape([(7, 10), (3, 9000), (8, 1), (7, 5)], f)      # intron length is not a difference
    assert shape([(7, 10), (8, 1), (7, 5)], f) == shape([(7, 5), (8, 1), (7, 10)], r)                           # the other strand, same read positions
    assert shape([(7, 10), (8, 1), (7, 5)], f) != shape([(7, 11), (8, 1), (7, 4)], f)                           # the mismatch sits elsewhere
    a, b, c = ((7, 16),), ((7, 10), (8, 1), (7, 5)), ((7, 16),)
    assert classify({'A': (100, True, a), 'B': (100, False, c)}) == ('shared', 'A', ['B'], [])
    assert classify({'A': (100, True, a), 'B': (95, False, b)}) == ('contested', 'A', [], ['B'])
    assert classify({'A': (100, True, a), 'B': (100, False, c), 'C': (93, False, b)}) == ('shared_contested', 'A', ['B'], ['C'])
    assert classify({'A': (100, True, a), 'B': (80, False, b)}) is None and classify({'B': (80, False, b)}) is None   # out of the band; no primary on a locus
    assert no_eqx([((0, 50), (3, 100), (0, 20))]) and not no_eqx([((7, 50), (8, 1))]) and not no_eqx([((4, 5), (7, 9))]) and not no_eqx([])
    import tempfile
    d = tempfile.mkdtemp(); p = os.path.join(d, 'x.placed')
    open(p + '.tsv', 'w').write('contig\tlocus\tcall\nPLACED_0\tL1\tapart\n')
    with gzip.open(p + '.reads.tsv.gz', 'wt') as w: w.write('read\tcontig\tms_lead\nr1\tPLACED_0\t12\nr2\tPLACED_0\t0\nr3\tPLACED_0\tNone\nr4\tPLACED_9\t5\n')
    assert load_placed(p) == {'r1': ('PLACED_0:apart', 'L1')}      # a tie with the genome, no alignment there, an unknown sequence: not on it
    print('read_class selftest ok')

if __name__ == '__main__':
    if '--selftest' in sys.argv: selftest(); sys.exit(0)
    ap = argparse.ArgumentParser(); ap.add_argument('gtf'); ap.add_argument('bam'); ap.add_argument('ties'); ap.add_argument('out'); ap.add_argument('--threads', type=int, default=8); ap.add_argument('--placed', metavar='PREFIX.placed', help='the tables of stage `placed`: mark the reads on a sequence the reference lacks')
    a = ap.parse_args()
    # the Rust binary writes the tables when it is found (`bam_tables read-class`, src/bam_tables.rs: same tables and summary,
    # register 2372; $RUSTLE_BAM_TABLES_BIN, else on PATH; RUSTLE_READ_CLASS_PYTHON=1 or a failed run = the script)
    import shutil, subprocess
    exe = None if os.environ.get('RUSTLE_READ_CLASS_PYTHON') == '1' else os.environ.get('RUSTLE_BAM_TABLES_BIN') or shutil.which('bam_tables')
    if not (exe and subprocess.run([exe, 'read-class', a.gtf, a.bam, a.ties, a.out, '--threads', str(a.threads)] + (['--placed', a.placed] if a.placed else [])).returncode == 0):
        main(a.gtf, a.bam, a.ties, a.out, a.threads, a.placed)
