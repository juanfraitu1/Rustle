#!/usr/bin/env python3
"""row 2444 step 5 (goal step 1): realign.py TAG FASTA BAM READS.fq OUT.tsv [THREADS]   (READS.fq - = the primary records' sequences)  |  --selftest
Reads with >= 2 loci in the ms band, realigned to each candidate copy's own spliced sequence (M8, band) and to every member of the
primary's family (M9). Rules in PREREG.md step 5. OUT.tsv: read, rb_pick, rb_set, rf_pick, rb_nomember, rf_members
(rb_* index the read's loci as near_tie_psv.loci_with_records orders them, the order score1.py uses)."""
import collections, csv, math, multiprocessing, os, re, sys
sys.path.insert(0, '/home/hpc/v138da/v138da13/Rustle/bench/copies_families')
sys.path.insert(0, '/anvme/workspace/v138da13-rustle/r2444_similar_copy_psvs')

POST, EFLOOR, BAND, BIN, FAMCAP, TXCAP = 0.99, 0.0005, 10, 100_000, 300, 20
GTF = os.environ.get('REALIGN_GTF')
LIFT = os.environ.get('REALIGN_LIFT') == '1'
M12 = os.environ.get('REALIGN_M12') == '1'     # goal 3: the read aligned the same way (minimap2 splice:hq) to every candidate's span +- 1 kb
FLANK = 1000   # goal 2 M11: the read's own exons lifted onto each candidate copy through the family PAF     # step 8 M10: the sample's own assembly; each locus = min edits over its transcripts + the member
COMP = str.maketrans('ACGTN', 'TGCAN')
W = {}


def edits(read, seq):
    """edit distance of the whole read against any stretch of seq (free end gaps on seq only), both read orientations"""
    import parasail
    m = W.get('mat') or W.setdefault('mat', parasail.matrix_create('ACGT', 0, -1))
    rc = read.translate(COMP)[::-1]
    return min(-parasail.sg_dx_striped_sat(q, seq, 1, 1, m).score for q in (read, rc))


def posterior(d, err):
    """flat prior, log L = -d x log((1 - e) / (e / 3)) -> list of posteriors"""
    w = math.log((1 - err) / (err / 3)); ll = [-x * w for x in d]; top = max(ll)
    z = sum(math.exp(x - top) for x in ll); return [math.exp(x - top) / z for x in ll]


def pick_and_set(post):
    k = max(range(len(post)), key=lambda i: post[i])
    order = sorted(range(len(post)), key=lambda i: -post[i]); s, acc = [], 0.0
    for i in order:
        s.append(i); acc += post[i]
        if acc >= POST: break
    return (k if post[k] >= POST else None), sorted(s)


def load(tag, fasta):
    import pysam
    A = f'/anvme/workspace/v138da13-rustle/r2429_family_sites/{tag}/g.' if tag in ('kb', 'hg') else f'/anvme/workspace/v138da13-rustle/r2444_similar_copy_psvs/apes/{tag}/g.'
    G, mem, fam = {}, collections.defaultdict(list), collections.defaultdict(list)
    for r in csv.DictReader(open(A + 'fam.copies.tsv'), delimiter='\t'):
        if r['exons'] in ('', '.', 'NA'): continue
        ex = [tuple(map(int, x.split('-'))) for x in r['exons'].split(',')]
        g = r['gene_id']; G[g] = dict(chrom=r['chrom'], strand=r['strand'], exons=ex, fam=r['family_id'], s=ex[0][0], e=ex[-1][1],
                                      span=f"{r['chrom']}:{int(r['locus_start']) + 1}-{r['locus_end']}")
        for b in range(ex[0][0] // BIN, (ex[-1][1] - 1) // BIN + 1): mem[r['chrom'], b].append(g)
        fam[r['family_id']].append(g)
    W.update(G=G, mem=mem, fam=fam, fasta=fasta, seq={})
    if GTF: W['tx'], W['txbin'] = load_gtf(GTF)
    if LIFT: W['paf'] = load_paf(A + 'fam.loci.gated.paf')


def load_paf(path):
    """{frozenset(span a, span b): [records]}; record = (q, qs, qe, strand, t, ts, te, cigar ops)"""
    out = collections.defaultdict(list)
    for l in open(path):
        p = l.rstrip('\n').split('\t')
        cg = next((x[5:] for x in p[12:] if x.startswith('cg:Z:')), None)
        if cg is None or p[0] == p[5]: continue
        out[frozenset((p[0], p[5]))].append((p[0], int(p[2]), int(p[3]), p[4], p[5], int(p[7]), int(p[8]), cg))
    return out


def span_start(name): return int(name.rsplit(':', 1)[1].split('-')[0]) - 1      # span names are chrom:start1-end


def runs(rec, src):
    """aligned runs of one PAF record as (src_lo, n, dst_at_lo, slope), source = span `src` (the query or the target), span offsets"""
    q, qs, qe, st, t, ts, te, cg = rec; out = []; qp, tk = qs, 0
    for n, op in re.findall(r'(\d+)([MIDNX=])', cg):
        n = int(n)
        if op in 'M=X':
            if src == q: out.append((qp, n, ts + tk if st == '+' else te - 1 - tk, 1 if st == '+' else -1))
            elif st == '+': out.append((ts + tk, n, qp, 1))
            else: out.append((te - tk - n, n, qp + n - 1, -1))
            qp += n; tk += n
        elif op == 'I': qp += n
        else: tk += n
    return sorted(out)


def map_pos(R, x, side):
    """span offset x through runs R; in a gap: the next run's first base (side 'start') or the previous run's last (side 'end')"""
    import bisect
    i = bisect.bisect_right([r[0] for r in R], x) - 1
    if i >= 0 and R[i][0] <= x < R[i][0] + R[i][1]: lo, n, d, sl = R[i]; return d + sl * (x - lo)
    if side == 'start' and i + 1 < len(R): return R[i + 1][2]
    if side == 'end' and i >= 0: lo, n, d, sl = R[i]; return d + sl * (n - 1)
    return None


def lift(exons, src, dst):
    """genome exons on span src -> genome exons on span dst through the PAF records of the pair (None when they do not cover them)"""
    recs = W['paf'].get(frozenset((src, dst)))
    if not recs: return None
    R = sorted(r for rec in recs for r in runs(rec, src))
    s0, d0 = span_start(src), span_start(dst); out = []
    for a, b in exons:
        x, y = map_pos(R, a - s0, 'start'), map_pos(R, b - 1 - s0, 'end')
        if x is None or y is None or abs(y - x) + 1 > 2 * (b - a) + 100: return None
        out.append((d0 + min(x, y), d0 + max(x, y) + 1))
    return sorted(out)

def load_gtf(path):
    """transcripts of an assembly GTF -> {tid: (chrom, strand, exons)}, {(chrom, bin): [tid]}"""
    tx = collections.defaultdict(lambda: [None, None, []])
    for l in open(path):
        if l[0] == '#': continue
        f = l.split('\t', 8)
        if len(f) < 9 or f[2] != 'exon': continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); x = tx[t]; x[0], x[1] = f[0], f[6]; x[2].append((int(f[3]) - 1, int(f[4])))
    out, b = {}, collections.defaultdict(list)
    for t, (c, st, ex) in tx.items():
        ex.sort(); out[t] = (c, st, ex)
        for k in range(ex[0][0] // BIN, (ex[-1][1] - 1) // BIN + 1): b[c, k].append(t)
    return out, b


def tx_seq(t):
    if t not in W['seq']:
        c, st, ex = W['tx'][t]; s = ''.join(fa().fetch(c, a, b).upper() for a, b in ex)
        W['seq'][t] = s.translate(COMP)[::-1] if st == '-' else s
    return W['seq'][t]


def locus_edits(read, L, rec):
    """M10: min edits over the assembly's transcripts at the locus (most exon overlap first, TXCAP) and the member; M8 without GTF"""
    g = member(L['chrom'], L['s'], L['e'])
    d = [edits(read, gene_seq(g) if g else blocks_seq(rec))]
    if GTF:
        ov = []
        for t in set(W['txbin'].get((L['chrom'], L['s'] // BIN), ())):
            o = sum(max(0, min(b, L['e']) - max(a, L['s'])) for a, b in W['tx'][t][2])
            if o > 0: ov.append((-o, t))
        d += [edits(read, tx_seq(t)) for _, t in sorted(ov)[:TXCAP]]
    return min(d), g is None


def fa():
    """one FASTA handle per process: a handle opened before the fork shares its file offset between workers and returns
    another worker's bases (the first run of step 5 did this)"""
    import os, pysam
    if W.get('pid') != os.getpid(): W['F'] = pysam.FastaFile(W['fasta']); W['pid'] = os.getpid()
    return W['F']


def gene_seq(g):
    if g not in W['seq']:
        d = W['G'][g]; s = ''.join(fa().fetch(d['chrom'], a, b).upper() for a, b in d['exons'])
        W['seq'][g] = s.translate(COMP)[::-1] if d['strand'] == '-' else s
    return W['seq'][g]


def member(c, s, e):
    """the member whose exons overlap [s, e) on c most"""
    best, ov = None, 0
    for g in W['mem'].get((c, s // BIN), ()):
        d = W['G'][g]; o = sum(max(0, min(b, e) - max(a, s)) for a, b in d['exons'])
        if o > ov: best, ov = g, o
    return best


def exons_of(r):
    """the record's reference exons: split at introns (N) only; deletions stay in (pysam's get_blocks drops them, which shaped
    the copy to the read: step 5's first rule, row 2444 PREREG)"""
    out, p, s = [], r.reference_start, r.reference_start
    for op, n in r.cigartuples:
        if op == 3: out.append((s, p)); p += n; s = p
        elif op in (0, 2, 7, 8): p += n
    out.append((s, p)); return [x for x in out if x[1] > x[0]]


def blocks_seq(r):
    return ''.join(fa().fetch(r.reference_name, a, b).upper() for a, b in exons_of(r))


def one(job):
    from near_tie_psv import loci_with_records
    q, rs, read = job
    L = loci_with_records(rs); top = max(x['ms'] for x in L); cand = [i for i, x in enumerate(L) if x['ms'] >= top - BAND]
    if len(cand) < 2: return None
    pr = next((r for r in rs if not r.is_secondary), rs[0])
    err = max(EFLOOR, pr.get_tag('NM') / max(pr.query_alignment_length, 1))
    if M12:
        d = m12_scores(read, [(L[i]['chrom'], L[i]['s'], L[i]['e']) for i in cand]); nomem = sum(x is None for x in d)
        worst = max([x for x in d if x is not None] or [0]) + len(read)
        d = [worst if x is None else x for x in d]
        k, S = pick_and_set(posterior(d, err))
        return f'{q}\t{"NA" if k is None else cand[k]}\t{",".join(str(cand[i]) for i in S)}\tNA\t{nomem}\t0\n'
    d, nomem = [], 0
    pi0 = next((i for i, x in enumerate(L) if x['primary']), 0); pm = member(L[pi0]['chrom'], L[pi0]['s'], L[pi0]['e'])
    pex = exons_of(pr) if LIFT else None
    for i in cand:
        if LIFT:
            c = L[i]['chrom']
            if i == pi0: seq = ''.join(fa().fetch(c, a, b).upper() for a, b in pex)
            else:
                m = member(c, L[i]['s'], L[i]['e'])
                ex = lift(pex, W['G'][pm]['span'], W['G'][m]['span']) if pm and m else None
                seq = ''.join(fa().fetch(c, a, b).upper() for a, b in ex) if ex else None
            if seq: d.append(edits(read, seq)); continue
            nomem += 1                                   # M11 could not lift: this locus falls back to M10 (counted in rb_nomember)
        x, nm = locus_edits(read, L[i], L[i]['rec']); d.append(x); nomem += nm and not LIFT
    k, S = pick_and_set(posterior(d, err))
    rb_pick = 'NA' if k is None else cand[k]; rb_set = ','.join(str(cand[i]) for i in S)
    pi = next((i for i, x in enumerate(L) if x['primary']), 0); pg = member(L[pi]['chrom'], L[pi]['s'], L[pi]['e'])
    rf_pick, nf = 'NA', 0
    if pg is not None:
        P = W['G'][pg]; ms = W['fam'][P['fam']]
        if len(ms) > FAMCAP: ms = sorted(ms, key=lambda g: (W['G'][g]['chrom'] != P['chrom'], abs(W['G'][g]['s'] - P['s'])))[:FAMCAP]
        nf = len(ms); post = posterior([edits(read, gene_seq(g)) for g in ms], err)
        j = max(range(nf), key=lambda i: post[i])
        if post[j] >= POST:
            m = W['G'][ms[j]]
            rf_pick = next((i for i, x in enumerate(L) if x['chrom'] == m['chrom'] and x['s'] < m['e'] and m['s'] < x['e']), -1)
    return f'{q}\t{rb_pick}\t{rb_set}\t{rf_pick}\t{nomem}\t{nf}\n'


def main(tag, fasta, bam, fq, out, threads=72):
    import pysam
    load(tag, fasta)
    R = {}
    if fq != '-':
        with open(fq) as f:
            for i, l in enumerate(f):
                if i % 4 == 0: name = l[1:].strip().split()[0]
                elif i % 4 == 1: R[name] = l.strip()
    recs = collections.OrderedDict()
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if not r.is_unmapped and not r.is_supplementary: recs.setdefault(r.query_name, []).append(r)
        if fq == '-' and not r.is_secondary and not r.is_supplementary and not r.is_unmapped: R[r.query_name] = r.get_forward_sequence()   # step 7: real reads
    jobs = [(q, rs, R[q]) for q, rs in recs.items() if q in R]
    W['jobs'] = jobs
    with multiprocessing.get_context('fork').Pool(int(threads)) as p: res = p.map(_run, range(len(jobs)), chunksize=4)
    with open(out + '.tmp', 'w') as w:
        w.write('read\trb_pick\trb_set\trf_pick\trb_nomember\trf_members\n'); w.writelines(x for x in res if x)
    import os; os.replace(out + '.tmp', out)
    print(f'realign {tag}: {sum(1 for x in res if x)} reads with a rival in the band of {len(jobs)}')


def _run(i): return one(W['jobs'][i])


def m12_scores(read, spans):
    """M12: NM + clipped read bases of the read's best minimap2 splice:hq record on each span (+- FLANK); None = no record there.
    All spans are one small reference, so every candidate, the primary's own included, is scored by the same alignment."""
    import subprocess, tempfile
    with tempfile.TemporaryDirectory() as td:
        with open(f'{td}/r.fa', 'w') as f:
            for k, (c, s, e) in enumerate(spans):
                f.write(f'>s{k}\n{fa().fetch(c, max(0, s - FLANK), e + FLANK).upper()}\n')
        open(f'{td}/q.fa', 'w').write(f'>q\n{read}\n')
        out = subprocess.run(['minimap2', '-ax', 'splice:hq', '-uf', '--eqx', '-N', '100', '-p', '0', '--secondary=yes', '-t', '1',
                              f'{td}/r.fa', f'{td}/q.fa'], capture_output=True, text=True, check=True).stdout
    best = [None] * len(spans)
    for l in out.splitlines():
        if l[0] == '@': continue
        f = l.split('\t')
        if int(f[1]) & 4 or int(f[1]) & 2048: continue
        k = int(f[2][1:]); nm = next((int(x[5:]) for x in f[11:] if x.startswith('NM:i:')), None)
        if nm is None: continue
        clip = sum(int(n) for n, op in re.findall(r'(\d+)([SH])', f[5]))
        if best[k] is None or nm + clip < best[k]: best[k] = nm + clip
    return best


def _fetch(job): c, a = job; return fa().fetch(c, a, a + 900)          # records reach the workers by fork, never pickled


def selftest():
    import random
    rnd = random.Random(3); base = ''.join(rnd.choice('ACGT') for _ in range(600))
    c1 = base; c2 = base[:300] + ('A' if base[300] != 'A' else 'C') + base[301:]          # one PSV
    read = c2[15:580]
    d = [edits(read, c1), edits(read, c2)]
    assert d == [1, 0], d
    assert edits(read.translate(COMP)[::-1], c2) == 0                                     # orientation free
    k, S = pick_and_set(posterior(d, 0.001)); assert k == 1 and S == [1], (k, S)
    k, S = pick_and_set(posterior([0, 0], 0.001)); assert k is None and S == [0, 1]       # identical copies: abstain
    k, S = pick_and_set(posterior([3, 4, 9], 0.3)); assert k is None                       # noisy read, one difference: not enough
    # the fork bug: workers reading through one handle must each get their own bases
    import tempfile, multiprocessing
    d = tempfile.mkdtemp(); seqs = {f'c{i}': ''.join(rnd.choice('ACGT') for _ in range(20000)) for i in range(8)}
    open(f'{d}/t.fa', 'w').write(''.join(f'>{c}\n{s}\n' for c, s in seqs.items()))
    W['fasta'] = f'{d}/t.fa'; fa()
    jobs = [(c, a) for c in seqs for a in range(0, 19000, 500)]
    with multiprocessing.get_context('fork').Pool(8) as p: got = p.map(_fetch, jobs)
    assert got == [seqs[c][a:a + 900] for c, a in jobs]
    W.pop('F'); W.pop('pid')
    class Rec: cigartuples = [(0, 10), (2, 3), (0, 5), (3, 100), (1, 2), (0, 7)]; reference_start = 50
    assert exons_of(Rec) == [(50, 68), (168, 175)], exons_of(Rec)           # deletion kept, intron split, insertion ignored
    # M10: a locus with two transcripts takes the closer one
    import tempfile
    d2 = tempfile.mkdtemp(); g = ''.join(rnd.choice('ACGT') for _ in range(3000))
    open(f'{d2}/g.fa', 'w').write(f'>c\n{g}\n')
    open(f'{d2}/a.gtf', 'w').write('c\tx\texon\t101\t400\t.\t+\t.\ttranscript_id "t1";\nc\tx\texon\t1001\t1300\t.\t+\t.\ttranscript_id "t1";\n'
                                  'c\tx\texon\t101\t400\t.\t+\t.\ttranscript_id "t2";\n')
    W.update(fasta=f'{d2}/g.fa', seq={}, mem={}, G={}); W.pop('F', None); W.pop('pid', None)
    W['tx'], W['txbin'] = load_gtf(f'{d2}/a.gtf'); assert W['tx']['t1'][2] == [(100, 400), (1000, 1300)]
    global GTF
    old, GTF = GTF, f'{d2}/a.gtf'
    class Rec: cigartuples = [(0, 300)]; reference_start = 100; reference_name = 'c'
    rd = g[100:400] + g[1000:1300]
    assert locus_edits(rd, dict(chrom='c', s=100, e=1300), Rec)[0] == 0
    GTF = old
    # M11 lift: copy B = copy A with 5 bases inserted at offset 150 of the span; '+' and '-' records map an exon onto B
    W['paf'] = {frozenset(('c:101-1100', 'c:2101-3105')): [('c:101-1100', 0, 1000, '+', 'c:2101-3105', 0, 1005, '150M5D850M')]}
    assert lift([(120, 200), (400, 500)], 'c:101-1100', 'c:2101-3105') == [(2120, 2200), (2405, 2505)], lift([(120, 200), (400, 500)], 'c:101-1100', 'c:2101-3105')
    assert lift([(2120, 2200)], 'c:2101-3105', 'c:101-1100') == [(120, 200)]                 # the reverse direction
    W['paf'] = {frozenset(('c:101-1100', 'c:2101-3100')): [('c:101-1100', 0, 1000, '-', 'c:2101-3100', 0, 1000, '1000M')]}
    assert lift([(100, 110)], 'c:101-1100', 'c:2101-3100') == [(3090, 3100)]                 # minus strand: offset 0 -> target end
    assert lift([(3090, 3100)], 'c:2101-3100', 'c:101-1100') == [(100, 110)]
    # M12: two spans differing at one base, read from the second -> 0 v 1; identical spans tie
    import shutil
    if shutil.which('minimap2'):
        base2 = ''.join(rnd.choice('ACGT') for _ in range(4000)); alt = 'A' if base2[2000] != 'A' else 'C'
        d3 = tempfile.mkdtemp(); open(f'{d3}/g.fa', 'w').write(f'>a\n{base2}\n>b\n{base2[:2000] + alt + base2[2001:]}\n')
        W.update(fasta=f'{d3}/g.fa'); W.pop('F', None); W.pop('pid', None)
        rd2 = (base2[:2000] + alt + base2[2001:])[1200:2900]
        sc = m12_scores(rd2, [('a', 1000, 3000), ('b', 1000, 3000)]); assert sc == [1, 0], sc
        sc = m12_scores(base2[1200:2900], [('a', 1000, 3000), ('a', 1000, 3000)]); assert sc == [0, 0], sc
    else: print('minimap2 not on PATH: M12 self-test skipped')
    print('selftest ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    else: main(*sys.argv[1:7])
