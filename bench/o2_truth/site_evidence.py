#!/usr/bin/env python3
"""Register 2179: variant-caller style evidence per SITE of a tied group, judged against the individual's haplotypes.

    site_evidence.py table RUN_DIR BAM OUT_DIR GENOME.fa > sites.tsv     OUT_DIR = row 2040's directory (ref.paf, mat.sam, pat.sam)
    site_evidence.py fit TRAIN.tsv TEST.tsv                              arms A0, P, M, M-noPSV, M-noLink on TEST
    site_evidence.py realign RUN_DIR BAM OUT_DIR GENOME.fa               register 2180: the allele by WhatsHap's window rule
    site_evidence.py indels RUN_DIR BAM OUT_DIR GENOME.fa                register 2182: the same for indel alleles, and equal alleles merged
    site_evidence.py selftest
A site = one substitution carried by >= 2 reads of one tied group. No haplotype enters the evidence; they only label."""
import sys, os, math, collections, statistics
import family_correction as FC

FEAT = ['logn', 'logcov', 'frac', 'psv', 'bq', 'hp', 'edge', 'indel', 'ts', 'ag', 'link', 'ends']
MAXPAT = 1000


def merged(bl):
    """aligned blocks joined where they abut (pysam splits them at every = / X operation)"""
    out = []
    for a, b in sorted(bl):
        if out and a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out


def homopolymer(seq, i, alt):
    """longest run the site touches: the reference run through position i, or the run the new base makes"""
    def run(base, skip):
        l = i - 1
        while l >= 0 and seq[l] == base: l -= 1
        r = i + 1
        while r < len(seq) and seq[r] == base: r += 1
        return r - l - 1 if not skip or r - l - 1 > 1 else 1
    return max(run(seq[i], False), run(alt, True))


def table(run, bam, od, genome, out=sys.stdout):
    import pysam
    units = FC.load(run); ex, loc = FC.exons_of(run); psv = FC.psv_sites(od, ex, loc); qual = {}
    qpos = FC.read_positions(units, run, bam, ex, loc, qual)
    need = {q: set(v.values()) for q, v in qpos.items()}
    hm = FC.hap_match(od + '/mat.sam', need)
    for q, v in FC.hap_match(od + '/pat.sam', need).items():          # in the DNA when either haplotype has the base
        hm[q] = {o: hm.get(q, {}).get(o, False) or m for o, m in v.items()} if q in hm else v
    fa = pysam.FastaFile(genome)
    print('group', 'pos', 'base', 'label', 'judged', 'in_dna', 'n', 'cov', *FEAT[2:], 'p_rule', sep='\t', file=out)
    skipped = 0
    for k, loci, rep, rd, mult in units:
        g = FC.locus(rep, ex)
        if g is None: continue
        if len({frozenset(v[0]) for v in rd.values()}) > MAXPAT: skipped += 1; continue
        mb = {q: merged(v[1]) for q, v in rd.items()}
        car = collections.defaultdict(set)
        for q, v in rd.items():
            for x in v[0]:
                if x[1] == 'S': car[x].add(q)
        car = {x: qs for x, qs in car.items() if len(qs) >= 2}
        of_read = collections.defaultdict(list)
        for x, qs in car.items():
            for q in qs: of_read[q].append(x)
        indel = {q: sorted(x[0] for x in v[0] if x[1] in 'ID') for q, v in rd.items()}
        for x, qs in car.items():
            pos, _, base = x
            j = [hm[q][qpos[q][pos]] for q in qs if q in hm and pos in qpos.get(q, {}) and qpos[q][pos] in hm[q]]
            if len(j) < 2: continue
            sh = sum(j) / len(j); label = 'in' if sh >= 0.8 else 'out' if sh <= 0.2 else 'mixed'
            n = len(qs); cov = sum(1 for q in rd if any(a <= pos < b for a, b in mb[q]))
            bq = [qual[q][pos] for q in qs if pos in qual.get(q, {})]
            ctx = fa.fetch(loc[g], max(0, pos - 20), pos + 21).upper(); i = min(pos, 20); ref = ctx[i]
            edge = statistics.median(min(pos - a, b - 1 - pos) for q in qs for a, b in mb[q] if a <= pos < b)
            ind = sum(1 for q in qs if any(abs(p - pos) <= 5 for p in indel[q])) / n
            co = collections.Counter(y for q in qs for y in of_read[q] if y != x)
            link = max((c / (n + len(car[y]) - c) for y, c in co.items()), default=0.0)
            ends = len({(mb[q][0][0], mb[q][-1][1]) for q in qs}) / n
            ts = (ref, base) in {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}; ag = (ref, base) in {('A', 'G'), ('T', 'C')}
            p_rule = (x in psv.get(g, ()) and n >= 2) or (n >= 10 and n >= 0.10 * max(1, cov))
            print(k, pos, base, label, len(j), sum(j), n, cov, f'{n / max(1, cov):.4f}', int(x in psv.get(g, ())),
                  f'{statistics.mean(bq):.2f}' if bq else 'NA', homopolymer(ctx, i, base), edge, f'{ind:.3f}', int(ts), int(ag),
                  f'{link:.4f}', f'{ends:.3f}', int(p_rule), sep='\t', file=out)
    print('groups left out as hypervariable', skipped, file=sys.stderr)


# ---------------------------------------------------------------- register 2180: WhatsHap's allele detection
def edit(a, b):
    """plain edit distance"""
    prev = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        cur = [i]
        for j, y in enumerate(b, 1): cur.append(min(prev[j] + 1, cur[-1] + 1, prev[j - 1] + (x != y)))
        prev = cur
    return prev[-1]


def window_allele(read, ref, off, alt):
    """'alt' / 'ref' / None (equal cost): the read window against the reference window and the one with `alt` at `off`"""
    da = edit(read, ref[:off] + alt + ref[off + 1:]); dr = edit(read, ref)
    return 'alt' if da < dr else 'ref' if dr < da else None


def realign(run, bam, od, genome, over=10):
    import pysam
    units = FC.load(run); ex, loc = FC.exons_of(run)
    qpos = FC.read_positions(units, run, bam, ex, loc)
    need = {q: set(v.values()) for q, v in qpos.items()}
    hm = FC.hap_match(od + '/mat.sam', need)
    for q, v in FC.hap_match(od + '/pat.sam', need).items():
        hm[q] = {o: hm.get(q, {}).get(o, False) or m for o, m in v.items()} if q in hm else v
    fa = pysam.FastaFile(genome); B = pysam.AlignmentFile(bam); done = set()
    n = collections.Counter()          # (call, in DNA) -> carrier read-sites
    for k, loci, rep, rd, mult in units:
        g = FC.locus(rep, ex)
        if g is None or len({frozenset(v[0]) for v in rd.values()}) > MAXPAT: continue
        sup = collections.Counter(x for v in rd.values() for x in v[0] if x[1] == 'S')
        s = min(a for a, _ in ex[g]); e = max(b for _, b in ex[g])
        for r in B.fetch(loc[g], s, e):
            q = r.query_name
            if q not in rd or q in done or r.is_supplementary or [tuple(b) for b in r.get_blocks()] != [tuple(b) for b in rd[q][1]]: continue
            done.add(q); mine = [x for x in rd[q][0] if x[1] == 'S' and sup[x] >= 2]
            if not mine: continue
            mb = merged(rd[q][1]); r2q = {rp: qp for qp, rp in r.get_aligned_pairs(matches_only=True)}; seq = r.query_sequence
            for pos, _, base in mine:
                o = qpos.get(q, {}).get(pos); m = hm.get(q, {}).get(o) if o is not None else None
                if m is None: continue
                a, b = next((a, b) for a, b in mb if a <= pos < b); lo = max(a, pos - over); hi = min(b - 1, pos + over)   # the window stops at an intron
                while lo not in r2q: lo += 1
                while hi not in r2q: hi -= 1
                n[(window_allele(seq[r2q[lo]:r2q[hi] + 1].upper(), fa.fetch(loc[g], lo, hi + 1).upper(), pos - lo, base), bool(m))] += 1
    tot = sum(n.values()); ch = sum(v for (c, _), v in n.items() if c != 'alt'); un = tot - ch
    out = lambda sel: sum(v for (c, m), v in n.items() if sel(c) and not m)
    print(f'carrier read-sites with a judgement {tot}; changed {ch} ({ch / max(1, tot):.4f}): to the reference allele '
          f"{sum(v for (c, _), v in n.items() if c == 'ref')}, no allele {sum(v for (c, _), v in n.items() if c is None)}")
    print(f"not in the DNA: changed {out(lambda c: c != 'alt')} of {ch} ({out(lambda c: c != 'alt') / max(1, ch):.3f}); "
          f"unchanged {out(lambda c: c == 'alt')} of {un} ({out(lambda c: c == 'alt') / max(1, un):.3f})")


# ---------------------------------------------------------------- register 2182: indel alleles
def hap_indels(sam, want):
    """{read: (indel-touched query offsets, clipped offsets as (left end, right start))} at the best hit (fewest edits +
    clipped bases); offsets in the read's own orientation"""
    import re
    best = {}
    for l in open(sam):
        if l[0] == '@': continue
        f = l.split('\t', 6); q = f[0]
        if q not in want: continue
        fl = int(f[1])
        if fl & 4 or fl & 2048: continue
        ops = re.findall(r'(\d+)([MIDNSHP=X])', f[5]); nm = int(re.search(r'\tNM:i:(\d+)', l).group(1))
        c = nm + sum(int(n) for n, o in ops if o in 'SH')
        if q in best and best[q][0] <= c: continue
        L = sum(int(n) for n, o in ops if o in 'SHI=XM'); T = set(); qp = 0; O = (lambda i: L - 1 - i) if fl & 16 else (lambda i: i)
        lead = int(ops[0][0]) if ops[0][1] in 'SH' else 0; trail = int(ops[-1][0]) if ops[-1][1] in 'SH' else 0
        for n, o in ops:
            n = int(n)
            if o == 'I': T.update(O(qp + i) for i in range(n)); qp += n
            elif o == 'D': T.update((O(qp - 1), O(qp)))
            elif o in 'SH=XM': qp += n
        best[q] = (c, T, {O(i) for i in range(lead)} | {O(L - 1 - i) for i in range(trail)})
    return {q: v[1:] for q, v in best.items()}


def left_shift(ref, off, kind, val):
    """an indel at offset `off` of `ref`, moved as far left as it goes -> (offset, value)"""
    if kind == 'I':
        while off > 0 and ref[off - 1] == val[-1]: val = val[-1] + val[:-1]; off -= 1
    else:
        while off > 0 and ref[off - 1] == ref[off + val - 1]: off -= 1
    return off, val


def indels(run, bam, od, genome, over=10):
    import pysam
    units = FC.load(run); ex, loc = FC.exons_of(run)
    want = {q for u in units for q in u[3]}
    H = [hap_indels(od + '/mat.sam', want), hap_indels(od + '/pat.sam', want)]
    fa = pysam.FastaFile(genome); B = pysam.AlignmentFile(bam); done = set()
    one = collections.Counter(); lab = collections.Counter(); run_lab = collections.Counter(); rs = collections.Counter(); alle = {}
    for k, loci, rep, rd, mult in units:
        g = FC.locus(rep, ex)
        if g is None or len({frozenset(v[0]) for v in rd.values()}) > MAXPAT: continue
        s = min(a for a, _ in ex[g]); e = max(b for _, b in ex[g]); site = collections.defaultdict(list); sup = collections.Counter(x for v in rd.values() for x in v[0] if x[1] in 'ID')
        for r in B.fetch(loc[g], s, e):
            q = r.query_name
            if q not in rd or q in done or r.is_supplementary or [tuple(b) for b in r.get_blocks()] != [tuple(b) for b in rd[q][1]]: continue
            done.add(q); mine = {x for x in rd[q][0] if x[1] in 'ID'}
            if not mine: continue
            seq = r.query_sequence.upper(); L = len(seq); O = (lambda i: L - 1 - i) if r.is_reverse else (lambda i: i)
            rp = r.reference_start; qp = 0; segs = []; exon = [[rp, rp]]; at = {}
            for op, n in r.cigartuples:
                if op in (0, 7, 8): segs.append((rp, rp + n, qp)); rp += n; qp += n; exon[-1][1] = rp
                elif op == 1: at[(rp, 'I', seq[qp:qp + n])] = (qp, qp + n); qp += n
                elif op == 2: at[(rp, 'D', n)] = (qp, qp); rp += n; exon[-1][1] = rp
                elif op == 3: rp += n; exon.append([rp, rp])
                elif op == 4: qp += n
            def q_of(p, up):          # query position of the nearest aligned reference base at or after (up) / at or before p
                for a, b, c in (segs if up else reversed(segs)):
                    if up and b > p: return c + max(0, p - a)
                    if not up and a <= p: return c + min(b - 1, p) - a
            for x in mine:
                if x not in at: continue
                pos, kind, val = x; qa, qb = at[x]; n = val if kind == 'D' else 0
                lft = qa
                while lft > 0 and seq[lft - 1] == seq[max(qa - 1, 0)]: lft -= 1
                rgt = qb
                while rgt < L and seq[rgt] == seq[min(qb, L - 1)]: rgt += 1
                W = {O(i) for i in range(max(0, lft - 3), min(L, rgt + 3))}; m = None
                for h in H:
                    if q in h and not (W & h[q][1]): m = bool(m) or not (W & h[q][0])
                a, b = next(((a, b) for a, b in exon if a <= pos <= b), (pos, pos + 1)); lo = max(a, pos - over); hi = min(b - 1, pos + over + n)
                ref = fa.fetch(loc[g], lo, hi + 1).upper(); o = pos - lo
                alt = ref[:o] + val + ref[o:] if kind == 'I' else ref[:o] + ref[o + n:]
                qs, qe = q_of(lo, True), q_of(hi, False); call = None
                if qs is not None and qe is not None and qe >= qs:
                    sl = seq[qs:qe + 1]; da = edit(sl, alt); dr = edit(sl, ref); call = 'alt' if da < dr else 'ref' if dr < da else None
                site[x].append((q, m, call))
        for x, v in site.items():
            pos, kind, val = x; j = [m for _, m, _ in v if m is not None]
            ctx = fa.fetch(loc[g], max(0, pos - 60), pos + 70).upper(); o = min(pos, 60); no, nv = left_shift(ctx, o, kind, val)
            alle.setdefault((k, pos - o + no, kind, nv), []).append((sup[x], v))
            if sup[x] == 1:
                if j: one[j[0]] += 1
                continue
            if len(j) < 2: continue
            sh = sum(j) / len(j); la = 'in' if sh >= 0.8 else 'out' if sh <= 0.2 else 'mixed'; lab[la] += 1
            hp = homopolymer(ctx, o, val[0] if kind == 'I' else ctx[o]); run_lab[('run >= 3' if hp >= 3 else 'run < 3', la)] += 1
            for _, m, c in v:
                if m is not None: rs[(c == 'alt', m)] += 1
    print(f"indel sites carried by one read, judged: {sum(one.values())}, in the DNA {one[True] / max(1, sum(one.values())):.3f}")
    print(f"indel sites carried by >= 2 reads: in {lab['in']}, not {lab['out']}, mixed {lab['mixed']}; share in the DNA {lab['in'] / max(1, lab['in'] + lab['out']):.3f}")
    for t in ('run >= 3', 'run < 3'): print(f"  {t}: in {run_lab[(t, 'in')]}, not {run_lab[(t, 'out')]}, share {run_lab[(t, 'in')] / max(1, run_lab[(t, 'in')] + run_lab[(t, 'out')]):.3f}")
    tot = sum(rs.values()); ch = rs[(False, True)] + rs[(False, False)]; un = tot - ch
    print(f"I1 carrier read-sites with a judgement {tot}; changed by the window {ch} ({ch / max(1, tot):.4f})")
    print(f"I2 not in the DNA: changed {rs[(False, False)]} of {ch} ({rs[(False, False)] / max(1, ch):.3f}); unchanged {rs[(True, False)]} of {un} ({rs[(True, False)] / max(1, un):.3f})")
    base = prom = 0; bl = collections.Counter(); pl = collections.Counter()
    for key, members in alle.items():
        reads = {q for _, v in members for q, _, _ in v}; j = [m for _, v in members for _, m, _ in v if m is not None]
        if len(reads) < 2: continue
        old = any(n >= 2 for n, _ in members); base += old; prom += not old
        if len(j) >= 2:
            sh = sum(j) / len(j); (bl if old else pl)['in' if sh >= 0.8 else 'out' if sh <= 0.2 else 'mixed'] += 1
    print(f"I3 alleles after left-shifting: already >= 2 reads {base}, raised to >= 2 reads by merging {prom} ({prom / max(1, base):.4f}); "
          f"in the DNA: already {bl['in'] / max(1, bl['in'] + bl['out']):.3f} ({bl['in']} / {bl['out']}), raised {pl['in'] / max(1, pl['in'] + pl['out']):.3f} ({pl['in']} / {pl['out']})")


# ---------------------------------------------------------------- register 2187: inputs for the WhatsHap program
def whatshap_inputs(run, bam, genome, out):
    """OUT.unsorted.bam (the tied groups' records as primaries with mapping quality 60, names unique per group),
    OUT.vcf (substitutions of >= 2 reads, heterozygous, one base per position), OUT.map.tsv (chrom, pos1, group, pos0, base)"""
    import pysam
    units = FC.load(run); ex, loc = FC.exons_of(run); fa = pysam.FastaFile(genome); B = pysam.AlignmentFile(bam); done = set()
    W = pysam.AlignmentFile(out + '.unsorted.bam', 'wb', template=B); best = {}
    for ui, (k, loci, rep, rd, mult) in enumerate(units):
        g = FC.locus(rep, ex)
        if g is None or len({frozenset(v[0]) for v in rd.values()}) > MAXPAT: continue
        sup = collections.Counter(x for v in rd.values() for x in v[0] if x[1] == 'S')
        for (pos, _, base), n in sup.items():
            if n >= 2 and n > best.get((loc[g], pos), (0,))[0]: best[(loc[g], pos)] = (n, k, base)
        s = min(a for a, _ in ex[g]); e = max(b for _, b in ex[g])
        for r in B.fetch(loc[g], s, e):
            q = r.query_name
            if q not in rd or q in done or r.is_supplementary or [tuple(b) for b in r.get_blocks()] != [tuple(b) for b in rd[q][1]]: continue
            done.add(q); r.query_name = f'{q}|{ui}'; r.flag &= ~0x100; r.mapping_quality = 60; W.write(r)
    W.close()
    with open(out + '.vcf', 'w') as v, open(out + '.map.tsv', 'w') as m:
        v.write('##fileformat=VCFv4.2\n' + ''.join(f'##contig=<ID={c},length={l}>\n' for c, l in zip(fa.references, fa.lengths))
                + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n')
        order = {c: i for i, c in enumerate(fa.references)}
        for (c, pos), (n, k, base) in sorted(best.items(), key=lambda t: (order[t[0][0]], t[0][1])):
            ref = fa.fetch(c, pos, pos + 1).upper()
            if ref == base or ref not in 'ACGT': continue
            v.write(f'{c}\t{pos + 1}\t.\t{ref}\t{base}\t.\t.\t.\tGT\t0/1\n'); m.write(f'{c}\t{pos + 1}\t{k}\t{pos}\t{base}\n')


def whatshap_score(sites, mapping, vcf):
    lab = {}
    with open(sites) as fh:
        h = fh.readline().rstrip('\n').split('\t')
        for l in fh:
            r = dict(zip(h, l.rstrip('\n').split('\t'))); lab[(r['group'], r['pos'], r['base'])] = (r['label'], r['p_rule'] == '1')
    key = {(f[0], f[1]): (f[2], f[3], f[4]) for f in (l.rstrip('\n').split('\t') for l in open(mapping))}
    n = collections.Counter(); P = collections.Counter()
    for l in open(vcf):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t'); gt = f[9].split(':')[0]; la, p = lab.get(key.get((f[0], f[1])), ('none', False))
        if la not in ('in', 'out'): continue
        cls = 'kept' if '|' in gt and len(set(gt.split('|'))) == 2 else 'homozygous' if len(set(gt.replace('|', '/').split('/'))) == 1 else 'unphased'
        n[(cls, la)] += 1; P[(p, la)] += 1
    tin = sum(v for (c, la), v in n.items() if la == 'in'); sh = lambda c: n[(c, 'in')] / max(1, n[(c, 'in')] + n[(c, 'out')])
    for c in ('kept', 'unphased', 'homozygous'): print(f"{c}\tsites {n[(c, 'in')] + n[(c, 'out')]}\tin the DNA {sh(c):.3f}")
    di = n[('unphased', 'in')] + n[('homozygous', 'in')]; do = n[('unphased', 'out')] + n[('homozygous', 'out')]
    print(f"H1 kept {sh('kept'):.3f} v dropped {di / max(1, di + do):.3f}")
    print(f"H2 kept: precision {sh('kept'):.3f} recall {n[('kept', 'in')] / max(1, tin):.3f}; rule P on the same sites: precision {P[(True, 'in')] / max(1, P[(True, 'in')] + P[(True, 'out')]):.3f} recall {P[(True, 'in')] / max(1, tin):.3f}")


# ---------------------------------------------------------------- scoring
def read_table(path):
    X = []; y = []; p = []; grp = []; mixed = 0
    with open(path) as fh:
        h = fh.readline().rstrip('\n').split('\t')
        for l in fh:
            r = dict(zip(h, l.rstrip('\n').split('\t')))
            if r['label'] == 'mixed': mixed += 1; continue
            r['logn'] = math.log(float(r['n'])); r['logcov'] = math.log(max(1.0, float(r['cov'])))
            X.append([float(r[f]) if r[f] != 'NA' else float('nan') for f in FEAT]); y.append(r['label'] == 'in')
            p.append(r['p_rule'] == '1'); grp.append(r['group'])
    return X, y, p, grp, mixed


def auc(score, y):
    """area under the ROC curve by ranks, ties shared"""
    o = sorted(range(len(y)), key=lambda i: score[i]); rank = [0.0] * len(y); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and score[o[j + 1]] == score[o[i]]: j += 1
        for t in range(i, j + 1): rank[o[t]] = (i + j) / 2 + 1
        i = j + 1
    pos = sum(y); neg = len(y) - pos
    return (sum(r for r, t in zip(rank, y) if t) - pos * (pos + 1) / 2) / (pos * neg) if pos and neg else float('nan')


def fit_lr(X, y, cols):
    """standardised logistic regression (L2 1e-3), Newton steps; -> (means, sds, weights) over `cols`"""
    import numpy as np
    A = np.array(X, float)[:, cols]; mu = np.nanmean(A, 0); A = np.where(np.isnan(A), mu, A); sd = A.std(0); sd[sd == 0] = 1
    Z = np.c_[np.ones(len(A)), (A - mu) / sd]; t = np.array(y, float); w = np.zeros(Z.shape[1])
    for _ in range(50):
        pr = 1 / (1 + np.exp(-Z @ w)); g = Z.T @ (pr - t) + 1e-3 * w
        H = Z.T @ (Z * (pr * (1 - pr))[:, None]) + 1e-3 * np.eye(len(w)); st = np.linalg.solve(H, g); w -= st
        if abs(st).max() < 1e-8: break
    return mu, sd, w


def apply_lr(m, X, cols):
    import numpy as np
    mu, sd, w = m; A = np.array(X, float)[:, cols]; A = np.where(np.isnan(A), mu, A)
    return list(np.c_[np.ones(len(A)), (A - mu) / sd] @ w)


def prec_at_recall(score, y, rec):
    """precision of the highest threshold whose recall reaches `rec`"""
    o = sorted(range(len(y)), key=lambda i: -score[i]); pos = sum(y); tp = 0
    for k, i in enumerate(o, 1):
        tp += y[i]
        if tp >= rec * pos and (k == len(o) or score[o[k]] != score[i]): return tp / k, tp / pos
    return float('nan'), float('nan')


def report(name, Xtr, ytr, Xte, yte, pte):
    drop = {'M': [], 'M-noPSV': ['psv'], 'M-noLink': ['link']}
    kp = sum(pte); tp = sum(a and b for a, b in zip(pte, yte)); pp = tp / kp if kp else 0; pr = tp / sum(yte)
    print(f'## {name}: test sites {len(yte)}, in DNA {sum(yte)}, not {len(yte) - sum(yte)}; train in {sum(ytr)}, not {len(ytr) - sum(ytr)}')
    print(f'A0\tprecision {sum(yte) / len(yte):.3f}\trecall 1.000')
    print(f'P\tprecision {pp:.3f}\trecall {pr:.3f}\tkept {kp}')
    base = None
    for a, d in drop.items():
        cols = [i for i, f in enumerate(FEAT) if f not in d]; m = fit_lr(Xtr, ytr, cols); s = apply_lr(m, Xte, cols); u = auc(s, yte)
        p, r = prec_at_recall(s, yte, pr); base = u if base is None else base
        print(f'{a}\tAUC {u:.3f}\tprecision at P recall {p:.3f} (recall {r:.3f})\tdAUC {u - base:+.3f}')
        if a == 'M': print('  weights\t' + '\t'.join(f'{FEAT[c]} {w:+.2f}' for c, w in zip(cols, m[2][1:])))
    import numpy as np
    A = np.array(Xte, float)
    print('single\t' + '\t'.join(f'{f} {max(auc(list(np.nan_to_num(A[:, i], nan=np.nanmean(A[:, i]))), yte), 1 - auc(list(np.nan_to_num(A[:, i], nan=np.nanmean(A[:, i]))), yte)):.3f}' for i, f in enumerate(FEAT)))


def fit(train, test):
    Xa, ya, pa, ga, ma = read_table(train); Xb, yb, pb, gb, mb = read_table(test)
    print(f'mixed left out: train {ma}, test {mb}')
    if min(sum(ya), len(ya) - sum(ya)) >= 200: report('train -> test', Xa, ya, Xb, yb, pb)
    else:                                         # pre-registered fallback: five folds inside TEST, a tied group in one fold
        print(f'train has {sum(ya)} / {len(ya) - sum(ya)} sites: five folds inside the test sample')
        fold = {g: i % 5 for i, g in enumerate(sorted(set(gb)))}
        for k in range(5):
            tr = [i for i, g in enumerate(gb) if fold[g] != k]; te = [i for i, g in enumerate(gb) if fold[g] == k]
            report(f'fold {k}', [Xb[i] for i in tr], [yb[i] for i in tr], [Xb[i] for i in te], [yb[i] for i in te], [pb[i] for i in te])
    if min(sum(yb), len(yb) - sum(yb)) >= 200: report('test -> train (no claim)', Xb, yb, Xa, ya, pa)


def selftest():
    assert merged([(0, 5), (5, 6), (8, 9)]) == [[0, 6], [8, 9]]
    assert homopolymer('ACGTTTTAC', 4, 'G') == 4 and homopolymer('ACAAGAAAC', 4, 'A') == 6 and homopolymer('ACGTC', 2, 'A') == 1
    assert auc([0.1, 0.4, 0.35, 0.8], [False, False, True, True]) == 0.75 and auc([1, 1], [True, False]) == 0.5
    import random
    random.seed(1); y = [random.random() < 0.5 for _ in range(400)]
    X = [[random.gauss(1.5 if t else 0, 1) if f == 'frac' else random.random() for f in FEAT] for t in y]
    cols = list(range(len(FEAT))); s = apply_lr(fit_lr(X, y, cols), X, cols)
    assert auc(s, y) > 0.8, auc(s, y)
    p, r = prec_at_recall([3, 2, 1, 0], [True, False, True, False], 1.0); assert (p, r) == (2 / 3, 1.0)
    assert edit('ACGT', 'AGT') == 1 and edit('', 'AC') == 2
    assert left_shift('ACGTTTTA', 7, 'I', 'T') == (3, 'T') and left_shift('ACGTTTTA', 6, 'D', 1) == (3, 1) and left_shift('GCACACAT', 5, 'D', 2) == (1, 2) and left_shift('ACGT', 2, 'I', 'A') == (2, 'A')
    assert window_allele('AAGCC', 'AATCC', 2, 'G') == 'alt' and window_allele('AATCC', 'AATCC', 2, 'G') == 'ref'
    assert window_allele('ACGTTTTTAC', 'ACGTTTTAAC', 7, 'T') == 'alt' and window_allele('ACGTTTAAC', 'ACGTTTTAAC', 6, 'A') is None   # a deleted T read as T>A: either allele costs one edit
    print('selftest ok')


if __name__ == '__main__':
    c = sys.argv[1]
    if c == 'selftest': selftest()
    elif c == 'table': table(*sys.argv[2:6])
    elif c == 'fit': fit(sys.argv[2], sys.argv[3])
    elif c == 'realign': realign(*sys.argv[2:6])
    elif c == 'indels': indels(*sys.argv[2:6])
    elif c == 'whatshap-inputs': whatshap_inputs(*sys.argv[2:6])
    elif c == 'whatshap-score': whatshap_score(*sys.argv[2:5])
