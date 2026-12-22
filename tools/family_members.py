#!/usr/bin/env python3
"""Row 2605 (default since 2026-12-22; RUSTLE_FAMILY_MEMBERS=0 off): members of multi-copy families that have reads but no transcript in the final GTF.

  family_members.py FINAL.gtf RANKED.gtf BAM FASTA OUT.gtf [THREADS]      family_members.py --selftest

OUT.gtf = the added models only, tagged `rescued "family"`, with `family_like` = the transcript of another locus they resemble.
Candidates
  chains    the multi-exon chains of tiers 2 and 3 of PREFIX.ranked.gtf (seen in one read, or removed by a genome-wide rule);
  others    intron chains of >= MIN_READS primaries that hold a non-canonical intron: the assembler leaves such reads out as a whole;
  clusters  >= MIN_READS unspliced primaries with both ends within W bp, and those with the 3' end alone within W bp (cDNA is truncated at the 5' end;
            one model starts where MIN_READS of them still reach, one where half of them do), and those that share no end but contain one reading frame
            (`anchored`). `reads` = the reads that reach the model's start. The read strand is taken as the transcript strand (Iso-Seq reads are
            oriented); where the splice sites of the spliced reads contradict that in more than 1 of 10, the contig gets no candidates built
            from reads (unoriented cDNA).
A candidate is kept when
  empty   no transcript of FINAL covers half of it on its strand (an unspliced one must also have half of its own length there: a pile that
          swallows a gene is not a model of it), and a chain does not hold half of a spliced one, nor share an intron with one that
          covers half of its reading frame (it would be another isoform of a gene that has its model);
  family  half of its longest reading frame (>= MIN_AA) aligns to that of ONE transcribed locus elsewhere, a FINAL gene or another candidate
          (mmseqs); a chain may instead align over half of its spliced sequence, in sense (minimap2), one seen in a single read only when an intron
          of the two falls at the same point of the alignment and it has two introns or more. The relative of a one-read chain is a FINAL gene, or
          both places have MIN_READS reads: two weak models do not support each other. Half of the frame / of the
          aligned bases must not be soft-masked: interspersed repeats join unrelated loci.
          An unspliced model is weaker evidence, so it must be a whole intronless member and not a piece of a spliced gene: the alignment also covers
          half of the relative's frame, the frame is >= FRAME of the model and no exon is shared with a spliced transcript of FINAL (STRONG of both
          frames when one is, outside the frame); or the alignment covers STRONG of both frames and the relative is a spliced FINAL gene (an intact
          intronless copy, whatever the length of its UTRs);
  best    no better kept one of its kind overlaps half of the shorter (reads, capped at MIN_READS; then bases aligned to the relative).
The genome-wide rules drop these models because one read, or an unspliced pile, is weak evidence by itself; a transcribed relative is the second
evidence."""
import sys, os, re, bisect, collections, subprocess, tempfile
W, MIN_READS, HALF, KEEP_MAX = 50, 3, 0.5, 20_000   # KEEP_MAX: longest unspliced model, as MONO_KEEP_MAX_BP in copy_assign
NEAR = 5                                            # candidates per place that are compared
MIN_AA, FRAME, STRONG = 80, 0.25, 0.8
CODE = dict(zip((a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'), 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
ATTR = {k: re.compile(k + r' "([^"]*)"') for k in ('transcript_id', 'gene_id', 'reads', 'oneread_score', 'list_tier')}
def attr(s, k, d=None):
    m = ATTR[k].search(s); return m[1] if m else d

def load(path, tiers=None):
    """transcripts of a GTF -> [(chrom, strand, exons 0-based half-open, reads, score, id, gene)]; `tiers`: only these tiers of a ranked list"""
    T = {}
    with open(path) as fh:
        for l in fh:
            f = l.rstrip('\n').split('\t')
            if len(f) < 9: continue
            if f[2] == 'transcript':
                if tiers is None or attr(f[8], 'list_tier') in tiers:
                    t = attr(f[8], 'transcript_id')
                    T[t] = (f[0], f[6], [], int(float(attr(f[8], 'reads', 1))), float(attr(f[8], 'oneread_score', 0)), t, attr(f[8], 'gene_id'))
            elif f[2] == 'exon':
                t = T.get(attr(f[8], 'transcript_id'))
                if t: t[2].append((int(f[3]) - 1, int(f[4])))
    for t in T.values(): t[2].sort()
    return [t for t in T.values() if t[2]]

def clusters(reads):
    """[(start, end)] of one contig and strand -> [(start, end, n)]: the read end pair with most reads within W seeds, its reads leave, repeat"""
    n = collections.Counter(reads); keys = sorted(n); left = dict(n); st = [k[0] for k in keys]; out = []
    def members(k): return [x for x in keys[bisect.bisect_left(st, k[0] - W):bisect.bisect_right(st, k[0] + W)] if left[x] and abs(x[1] - k[1]) <= W]
    size = {k: sum(n[x] for x in members(k)) for k in keys}
    for k in sorted(keys, key=lambda k: (-size[k], k)):
        if size[k] < MIN_READS: break
        if not left[k]: continue
        m = members(k); c = sum(left[x] for x in m)
        if c < MIN_READS: continue
        s = sorted(x[0] for x in m for _ in range(left[x])); e = sorted(x[1] for x in m for _ in range(left[x]))
        for x in m: left[x] = 0
        out.append((s[(c - 1) // 2], e[(c - 1) // 2], c))
    return out

def tails(reads, minus):
    """clusters by the 3' end alone: [(start, end)] -> [(start, end, n)], the 5' end where MIN_READS reads still reach"""
    v = sorted((-s, -e) if minus else (e, s) for s, e in reads); n = collections.Counter(x for x, _ in v); pos = [x for x, _ in v]; free = [True] * len(v); out = []
    size = {x: bisect.bisect_right(pos, x + W) - bisect.bisect_left(pos, x - W) for x in n}
    for x in sorted(n, key=lambda x: (-size[x], x)):
        if size[x] < MIN_READS: break
        m = [i for i in range(bisect.bisect_left(pos, x - W), bisect.bisect_right(pos, x + W)) if free[i]]
        if len(m) < MIN_READS: continue
        for i in m: free[i] = False
        three, five = v[m[(len(m) - 1) // 2]][0], sorted(v[i][1] for i in m)                     # five: genomic start, or - genomic end on the minus strand
        for k in sorted({MIN_READS - 1, max(MIN_READS - 1, (len(m) - 1) // 2)}): out.append((-three, -five[k], k + 1) if minus else (five[k], three, k + 1))
    return out

def anchored(reads, minus, sequence):
    """[(start, end)] -> models for reads whose ends do not agree: where MIN_READS overlap, the longest frame (>= MIN_AA) that as many contain; median ends"""
    ev = sorted([(s, 1) for s, _ in reads] + [(e, -1) for _, e in reads]); v = sorted(reads); st = [x[0] for x in v]; d = 0; a = None; out = []
    for p, k in ev:
        d += k
        if d >= MIN_READS and a is None: a = p
        elif d < MIN_READS and a is not None:
            if 3 * MIN_AA <= p - a <= KEEP_MAX:
                aa, _, i = frame(sequence(a, p, minus)); n = 3 * len(aa); x, y = (p - i - n, p - i) if minus else (a + i, a + i + n)
                m = [r for r in v[bisect.bisect_left(st, x - KEEP_MAX):bisect.bisect_right(st, x)] if r[1] >= y] if len(aa) >= MIN_AA else []
                if len(m) >= MIN_READS: out.append((m[(len(m) - 1) // 2][0], sorted(r[1] for r in m)[len(m) // 2], (len(m) + 1) // 2))
            a = None
    return out

FORWARD, REVERSE = {'GTAG', 'GCAG', 'ATAC'}, {'CTAC', 'CTGC', 'GTAT'}            # splice sites of a plus / minus strand intron as the genome reads
def oriented(against, along): return against <= 0.1 * (against + along) or against + along < 20
def from_reads(bam, chrom, fa):
    """the end clusters of one contig, and its intron chains with a non-canonical intron"""
    import pysam
    r = {'+': [], '-': []}; odd = collections.defaultdict(list); motif = {}
    def side(s, e):
        if (s, e) not in motif: m = (fa.fetch(chrom, s, s + 2) + fa.fetch(chrom, e - 2, e)).upper(); motif[s, e] = 1 if m in FORWARD else -1 if m in REVERSE else 0
        return motif[s, e]
    agree = [0, 0]
    with pysam.AlignmentFile(bam) as b:
        for x in b.fetch(chrom):
            if x.flag & 0x904: continue
            if any(op == 3 for op, _ in x.cigartuples):
                p, I = x.reference_start, []
                for op, n in x.cigartuples:
                    if op == 3: I.append((p, p + n))
                    if op in (0, 2, 3, 7, 8): p += n
                k = [side(*i) for i in I]
                if 0 not in k: agree[(k[0] < 0) == x.is_reverse] += 1
                else: odd['-' if x.is_reverse else '+', tuple(I)].append((x.reference_start, x.reference_end))
                continue
            if x.reference_end - x.reference_start <= KEEP_MAX: r['-' if x.is_reverse else '+'].append((x.reference_start, x.reference_end))
    if not oriented(*agree): return []
    out = []
    for (s, I), v in odd.items():
        if len(v) < MIN_READS: continue
        a, z = sorted(x[0] for x in v)[(len(v) - 1) // 2], sorted(x[1] for x in v)[(len(v) - 1) // 2]
        out.append((chrom, s, list(zip([a] + [e for _, e in I], [b for b, _ in I] + [z])), len(v), 0.0, f'FM_{chrom}_{a}{"r" if s == "-" else "f"}{z}_{len(I) + 1}', None))
    return out + [(chrom, s, [(p, q)], n, 0.0, f'FM_{chrom}_{p}{"r" if s == "-" else "f"}{q}', None) for s in '+-'
            for p, q, n in {x[:2]: x for x in anchored(r[s], s == '-', lambda a, z, m: seq(fa, (chrom, '-' if m else '+', [(a, z)]))) + tails(r[s], s == '-') + clusters(r[s])}.values() if q > p]

class Cover:
    """bases of a transcript covered by any single one of a set of transcripts on its strand"""
    def __init__(self, tx, size=1 << 14):
        self.size, self.bin = size, collections.defaultdict(list)
        for t in tx: self.add(t)
    def bins(self, t): return {(t[0], t[1], b) for s, e in t[2] for b in range(s // self.size, (e - 1) // self.size + 1)}
    def add(self, t):
        for b in self.bins(t): self.bin[b].append(t)
    def near(self, t): return {id(x): x for b in self.bins(t) for x in self.bin.get(b, ())}.values()
    def shared(self, t): return max((overlap(t[2], x[2]) for x in self.near(t)), default=0)
    def models(self, t):
        for x in self.near(t):
            o = overlap(t[2], x[2])
            if o >= HALF * length(t) and (len(x[2]) > 1 or o >= HALF * length(x)): return True
            if len(t[2]) > 1 and len(x[2]) > 1 and o >= HALF * length(x): return True
        return False
    def isoform(self, t):
        """the transcripts that share an intron with t"""
        I = set(introns(t)); return [x for x in self.near(t) if I.intersection(introns(x))] if I else []

def introns(t): return [(a[1], b[0]) for a, b in zip(t[2], t[2][1:])]
def overlap(a, b):
    i = j = n = 0
    while i < len(a) and j < len(b):
        n += max(0, min(a[i][1], b[j][1]) - max(a[i][0], b[j][0]))
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return n
def length(t): return sum(e - s for s, e in t[2])
def union(v):
    out = []
    for s, e in sorted(v):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out

RC = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
def seq(fa, t):
    s = ''.join(fa.fetch(t[0], a, b) for a, b in t[2]); return s[::-1].translate(RC) if t[1] == '-' else s

def frame(s):
    """longest ATG..stop (or ..end) of a sense sequence: (protein, share of its bases that are not soft-masked, start)"""
    u, best = s.upper(), ('', 0)
    for f in range(3):
        k = 0
        for part in ''.join(CODE.get(u[i:i + 3], 'X') for i in range(f, len(u) - 2, 3)).split('*'):
            m = part.find('M')
            if m >= 0 and len(part) - m > len(best[0]): best = (part[m:], f + 3 * (k + m))
            k += len(part) + 1
    aa, i = best; return aa, sum(c.isupper() for c in s[i:i + 3 * len(aa)]) / max(1, 3 * len(aa)), i

def part(t, a, b):
    """the genomic blocks of bases a..b of a transcript's sense sequence"""
    out = []; n = 0
    if t[1] == '-': L = length(t); a, b = L - b, L - a
    for s, e in t[2]:
        x, y = max(s, s + a - n), min(e, s + b - n); n += e - s
        if x < y: out.append((x, y))
    return out

def prepare(chrom):
    """one contig: (candidates counted, those at empty places, the NEAR best of each place as (transcript, sequence, protein, its unmasked share,
    its start, whether an unspliced one shares an exon with a spliced final transcript: 0 no, 1 outside its frame, 2 with half of its frame), the same
    of the final genes; last, the reads of all chains of the place)"""
    import pysam
    fa = pysam.FastaFile(G.fasta); fin = G.final.get(chrom, []); have = Cover(fin); spliced = Cover([t for t in fin if len(t[2]) > 1])
    def known(t):
        x = have.isoform(t)
        if not x: return False
        aa, _, i = frame(seq(fa, t)); f = part(t, i, i + 3 * len(aa)); return len(aa) < MIN_AA or any(overlap(f, y[2]) >= HALF * 3 * len(aa) for y in x)
    cand = G.chains.get(chrom, []) + from_reads(G.bam, chrom, fa); total = len(cand)
    cand = [t for t in cand if t[1] in '+-' and not have.models(t) and not known(t)]; seen = {1: Cover([]), 0: Cover([])}; near = []
    for t in sorted(cand, key=lambda t: (-min(t[3], MIN_READS), -length(t) if len(t[2]) > 1 else 0, -t[3], t[5])):
        at = seen[len(t[2]) > 1]
        if sum(overlap(t[2], x[2]) > 0 for x in at.near(t)) < NEAR: at.add(t); near.append(t)
    chains = Cover([t for t in cand if len(t[2]) > 1])
    def full(t):
        s = seq(fa, t); aa, up, i = frame(s); piece = 0
        if len(t[2]) == 1 and spliced.shared(t):
            n = 3 * len(aa); piece = 1 + (spliced.shared((t[0], t[1], part(t, i, i + n))) >= HALF * n)
        return t, s, aa, up, i, piece, t[3] if len(t[2]) == 1 else sum(x[3] for x in chains.near(t) if overlap(t[2], x[2]) >= HALF * min(length(t), length(x)))
    top, long = {}, {}                                                                             # a gene's most read isoform, and the one with the longest frame
    for t in fin:
        c = full(t)
        if t[6] not in top or t[3] > top[t[6]][0][3]: top[t[6]] = c
        if t[6] not in long or len(c[2]) > len(long[t[6]][2]): long[t[6]] = c
    return total, len(cand), [full(t) for t in near], [c for g in top for c in ([top[g]] if top[g] is long[g] else [top[g], long[g]])]

def same_place(a, b): return a[0] == b[0] and overlap(a[2], b[2]) > 0      # on either strand
def junctions(t):
    """the introns' places in the spliced sense sequence"""
    n = 0; out = []
    for s, e in (t[2][::-1] if t[1] == '-' else t[2])[:-1]: n += e - s; out.append(n)
    return out
def shares_intron(q, r, start, rstart, cigar):
    """does an intron of q fall within 3 bases of one of r where a PAF alignment pairs the two"""
    a, b, want = start, rstart, set(junctions(r))
    if not want: return False
    J = junctions(q)
    for n, op in re.findall(r'(\d+)([MIDX=])', cigar):
        n = int(n)
        if op in 'MX=':
            if any(a <= j <= a + n and any(b + j - a + k in want for k in range(-3, 4)) for j in J): return True
            a += n; b += n
        elif op == 'I': a += n
        else: b += n
    return False
def fasta(path, rows):
    with open(path, 'w') as w: w.writelines(f'>{n}\n{s}\n' for n, s in rows)

def relatives(cand, genes, tmp, threads):
    """candidate index -> (bases aligned to the relative, its name, passed as a whole intronless member) for those that pass the family test"""
    best = {}; q, d, o = f'{tmp}/q.fa', f'{tmp}/d.fa', f'{tmp}/hits'; locus = lambda n: (genes if n[0] == 't' else cand)[int(n[1:])][0]
    def related(i, name):
        return not same_place(cand[i][0], locus(name)) and (cand[i][0][3] > 1 or name[0] == 't' or min(cand[i][6], cand[int(name[1:])][6]) >= MIN_READS)
    def take(i, n, name, whole=False):
        o = best.get(i, (0, '', False))                       # ties by name: mmseqs writes its hits in no fixed order
        if (whole, n, name) > (o[2], o[0], o[1]): best[i] = (n, name, whole)
    ok = lambda c: len(c[2]) >= MIN_AA and c[3] >= HALF
    fasta(q, ((f'c{i}', c[2]) for i, c in enumerate(cand) if ok(c)))
    fasta(d, [(f't{i}', c[2]) for i, c in enumerate(genes) if ok(c)] + [(f'c{i}', c[2]) for i, c in enumerate(cand) if ok(c)])
    if os.path.getsize(q):
        subprocess.run(['mmseqs', 'easy-search', q, d, o, f'{tmp}/mm', '-e', '1e-5', '-s', '5.7', '-c', str(HALF), '--cov-mode', '2', '--max-seqs', '100', '--threads', str(threads),
                        '--format-output', 'query,target,alnlen,qcov,tcov', '-v', '1'], check=True, stdout=subprocess.DEVNULL)
        for l in open(o):
            a, b, n, qc, tc = l.split('\t'); i = int(a[1:]); t, s, aa, _, _, piece, _ = cand[i]
            if not related(i, b): continue
            both = min(float(qc), float(tc))
            whole = 3 * len(aa) >= FRAME * len(s) and both >= (HALF, STRONG, 2)[piece]
            if len(t[2]) == 1 and not (whole or both >= STRONG and piece < 2 and b[0] == 't' and len(locus(b)[2]) > 1): continue
            take(i, 3 * int(n), locus(b)[5], whole)
    nt = [i for i, c in enumerate(cand) if i not in best and len(c[0][2]) > (1 if c[0][3] > 1 else 2)]
    if not nt: return best
    fasta(q, ((f'c{i}', cand[i][1]) for i in nt))
    fasta(d, [(f't{i}', c[1]) for i, c in enumerate(genes)] + [(f'c{i}', c[1]) for i, c in enumerate(cand) if len(c[0][2]) > 1])
    subprocess.run(['minimap2', '-x', 'map-ont', '-k13', '-c', '--for-only', '-N', '50', '-p', '0.1', '-t', str(threads), '-o', o, d, q], check=True, stderr=subprocess.DEVNULL)
    hit = collections.defaultdict(list)
    for l in open(o):
        f = l.rstrip('\n').split('\t'); hit[int(f[0][1:]), f[5]].append((int(f[2]), int(f[3]), int(f[7]), next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))))
    for (i, name), h in hit.items():
        t, s = cand[i][:2]; r = locus(name)
        if not related(i, name) or t[3] < 2 and not any(shares_intron(t, r, a, c, cg) for a, _, c, cg in h): continue
        iv = union(x[:2] for x in h); n = sum(e - b for b, e in iv)
        if n >= HALF * len(s) and sum(ch.isupper() for b, e in iv for ch in s[b:e]) >= HALF * n: take(i, n, r[5])
    return best

def choose(cand, rel):
    """best first, one chain and one cluster per place"""
    kept = {1: Cover([]), 0: Cover([])}; out = []
    for i in sorted(rel, key=lambda i: (len(cand[i][2]) == 1 and not rel[i][2], -min(cand[i][3], MIN_READS), -rel[i][0], -cand[i][4], -cand[i][3], -length(cand[i]), cand[i][5])):
        at = kept[len(cand[i][2]) > 1]
        if all(overlap(cand[i][2], x[2]) < HALF * min(length(cand[i]), length(x)) for x in at.near(cand[i])): at.add(cand[i]); out.append(i)
    return out

class G: pass   # what the forked workers read
def by_contig(T):
    d = collections.defaultdict(list)
    for t in T: d[t[0]].append(t)
    return d

def main(final, ranked, bam, genome, out, threads):
    import pysam
    from multiprocessing import get_context
    G.fasta, G.bam, G.final, G.chains = genome, bam, by_contig(load(final)), by_contig(load(ranked, ('2', '3')))
    with pysam.AlignmentFile(bam) as b: chroms = [s.contig for s in sorted(b.get_index_statistics(), key=lambda s: -s.mapped) if s.mapped]
    with get_context('fork').Pool(threads) as P: parts = P.map(prepare, chroms, 1)
    order = sorted(range(len(chroms)), key=lambda k: chroms[k]); near = [c for k in order for c in parts[k][2]]; genes = [c for k in order for c in parts[k][3]]
    with tempfile.TemporaryDirectory(dir=os.path.dirname(os.path.abspath(out))) as tmp: rel = relatives(near, genes, tmp, threads)
    tx = [c[0] for c in near]; kept = choose(tx, rel)
    with open(out + '.tmp', 'w') as w:
        for i in kept:
            c, st, ex, n, _, tid, _ = tx[i]; tid = re.sub(r'\.(oneread|tail)(\.f1)?$', '', tid) + '.fam'; a = f'gene_id "{tid}"; transcript_id "{tid}";'
            w.write(f'{c}\trustle\ttranscript\t{ex[0][0] + 1}\t{ex[-1][1]}\t.\t{st}\t.\t{a} reads "{n}"; rescued "family"; family_like "{rel[i][1]}";\n')
            w.writelines(f'{c}\trustle\texon\t{s + 1}\t{e}\t.\t{st}\t.\t{a} exon_number "{k}";\n' for k, (s, e) in enumerate(ex, 1))
    os.replace(out + '.tmp', out); mono = sum(len(tx[i][2]) == 1 for i in kept)
    print(f'{len(kept)} family members added ({len(kept) - mono} spliced, {mono} unspliced) of {sum(p[0] for p in parts)} candidates; {sum(p[1] for p in parts)} at places without a model, {len(near)} compared, {len(rel)} like another transcribed locus')

def selftest():
    assert clusters([(100, 900)] * 3 + [(130, 880)] + [(100, 700)] * 2) == [(100, 900, 4)]
    assert tails([(0, 900), (10, 905), (400, 900), (700, 890)], False) == [(400, 900, 3)] and tails([(100, 900), (90, 500), (100, 700)], True) == [(100, 500, 3)]
    assert tails([(k, 900) for k in (0, 10, 20, 300, 310, 320, 330)], False) == [(20, 900, 3), (300, 900, 4)]
    assert oriented(5, 95) and not oriented(50, 50) and oriented(9, 9)
    assert part(('c', '+', [(0, 10), (20, 40)]), 5, 15) == [(5, 10), (20, 25)] and part(('c', '-', [(0, 10), (20, 40)]), 5, 25) == [(5, 10), (20, 35)]
    g = 'C' * 100 + 'ATG' + 'GCT' * 99 + 'TAA' + 'C' * 197                                       # three reads, no end in common, one frame of 100 aa
    assert anchored([(0, 420), (30, 500), (90, 600)], False, lambda a, z, m: g[a:z]) == [(30, 500, 2)] and anchored([(0, 420), (30, 500), (300, 600)], False, lambda a, z, m: g[a:z]) == []
    q, x = ('c', '+', [(0, 50), (90, 150)]), ('d', '-', [(0, 58), (100, 152)])                      # introns after base 50 of q and 52 of x
    assert junctions(q) == [50] and junctions(x) == [52] and shares_intron(q, x, 0, 0, '110M') and not shares_intron(q, x, 0, 0, '20M9D90M')
    assert overlap([(0, 10), (20, 30)], [(5, 25)]) == 10 and union([(5, 9), (0, 6), (20, 21)]) == [[0, 9], [20, 21]]
    t = lambda s, e, n, i, st='+': ('c', st, [(s, e)], n, 0.0, i, i)
    c = Cover([t(0, 100, 1, 'a')]); assert c.shared(t(50, 150, 1, 'b')) == 50 and c.shared(t(50, 150, 1, 'b', '-')) == 0
    v = [t(0, 100, 1, 'a'), t(50, 200, 9, 'b'), t(300, 400, 1, 'd')]
    assert choose(v, {0: (100, 'x', True), 1: (80, 'x', True), 2: (60, 'x', True)}) == [1, 2]      # b has the reads, a overlaps it
    assert c.models(t(0, 80, 1, 'b')) and not c.models(t(0, 40, 1, 'b')) and not c.models(t(0, 80, 1, 'b', '-'))      # the last but one: a pile over a short gene
    assert frame('ccATGGCTTAAATGa') == ('MA', 1.0, 2) and frame('ccatggctTAA')[1] == 0
    print('ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    elif len(sys.argv) in (6, 7): main(*sys.argv[1:6], int(sys.argv[6]) if len(sys.argv) > 6 else 8)
    else: sys.exit(__doc__)
