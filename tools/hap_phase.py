#!/usr/bin/env python3
"""Row 2213: two haplotypes per gene from linked substitutions across isoforms; isoform use and junction use by haplotype.
    hap_phase.py collect GENES.gtf BAM CHROM OUT.tsv      OUT: locus, read, hap (0 | 1 | .), start, end, introns
    hap_phase.py judge PHASE.tsv MAT.tsv PAT.tsv          MAT / PAT = read <TAB> differences on that haplotype
    hap_phase.py report GENES.gtf BAM PREFIX THREADS [FAM_LOCI.tsv]      the pipeline's stage `haplotypes` (default of `all`)
report: genes overlapping a family locus of FAM_LOCI.tsv are left out. PREFIX.hap.reads.tsv.gz (gene, read, haplotype 0 | 1;
the numbers are per gene and say nothing across genes), PREFIX.hap.genes.tsv (reads per haplotype, phased sites, isoform use
by haplotype: chi-square, call at Bonferroni 0.05), PREFIX.hap.junctions.tsv (per intron, reads using it of those spanning
it, by haplotype: Fisher exact, Benjamini-Hochberg, call at q < 0.05 and a difference >= 0.3). Needs = / X in the CIGARs.
With HAP_FASTA=genome.fa (opt-in, row 2330) report also writes the phased products: PREFIX.hap.vcf (phased substitutions,
one phase set per block of linked sites; FILTER lone = links to no other site, editing = every site of the block A>G on the
transcript strand, dense = 5 or more sites at 10 or more per kb, third = block inside the span of an earlier block; INFO HAP = the block that is the gene's two haplotypes),
PREFIX.hap.callable.bed (where >= 12 used reads cover: no call there = no
heterozygous substitution seen), PREFIX.hap.transcripts.tsv (reads per transcript by haplotype, intron chain equal),
PREFIX.hap.gtf + PREFIX.hap.fa (a transcript per haplotype with >= 2 of its reads, in genes whose haplotypes are a PASS block; the
sequence carries the haplotype's bases at the phased sites, nothing else: no indels, no homozygous differences).
HAP_MAX_SUBS=0.01 (opt-in, row 2335): reads with more substitutions than that share of their aligned bases are not read
(reads of another species in the library). With HAP_FASTA the log warns when dense blocks hold >= 0.15 of the block sites.
HAP_INDELS=1 (opt-in, row 2407; with HAP_FASTA): insertions and deletions linked to the gene's haplotypes are added to the VCF as
PASS rows with INFO INDEL (genes whose own block is PASS; >= 5 reads, 0.2-0.8 of >= 12 covering, 0.9 of the carriers on one
haplotype and 0.9 of the covering non-carriers on the other), and PREFIX.hap.fa carries them inside the transcripts' exons
(PREFIX.hap.gtf: attribute linked_indels; coordinates stay the reference's). The read pass of bam_tables hap-collect --indels
gives them (row 2412); with the Python read pass, one more pass over the reads. Without the switch no product changes.
    hap_phase.py --selftest
Rules: docs/PREREG_haplotype_phase_2026-12-08.md.
report as a whole is run by the Rust binary `bam_tables hap-report` (src/hap_report.rs, same products; 2026-12-18) when the binary is
found ($RUSTLE_BAM_TABLES_BIN, else on PATH); RUSTLE_HAP_COLLECT_PYTHON=1, HAP_DUMP, HAP_INDELS=1 with HAP_FASTA or a failed run = report
below, whose read pass (collect) is again `bam_tables hap-collect` (src/hap_collect.rs, same tables; register 2380) unless
RUSTLE_HAP_COLLECT_PYTHON=1, HAP_DUMP or a failed run."""
import sys, os, re, bisect, collections, hashlib, shutil, subprocess
MIN_ALT, MIN_DEPTH, LO, HI, LINK, CAP, MAPQ = 5, 12, 0.2, 0.8, 3, 2000, 20
# a site joins only with a link score >= HAP_LINK that is >= HAP_LINK_SHARE of its linking reads. DEFAULT 0.8 (user 2026-12-08,
# row 2215: sites wrong by the parents' assemblies 348 + 421 -> 3 + 5, no reads lost); HAP_LINK_SHARE=0 = the rule before
LINK, LINK_SHARE = int(os.environ.get('HAP_LINK', LINK)), float(os.environ.get('HAP_LINK_SHARE', 0.8))
# opt-in (row 2335): a read with more substitutions than this share of its aligned bases is not read (reads of another species in the
# library; 0.01 = ten times a HiFi read of the sample itself). Unset or 0 = every read, the stage as before. Not for noisy reads
MAX_SUBS = float(os.environ.get('HAP_MAX_SUBS') or 0)


def phase(reads):
    """reads {name: ({pos: base}, [(start, end)] sorted blocks)} -> ({name: 0 | 1}, phased sites {pos: +1 | -1}, {pos: changed base},
    {name: {pos: +1 changed | -1 reference}}, further blocks [(phased sites, changed bases)]); +1 = the changed base is on haplotype 0.
    The gene's haplotypes are the first block. Sites that do not link to it are grown into further blocks, used by the VCF only"""
    cnt = collections.Counter((p, b) for subs, _ in reads.values() for p, b in subs.items())
    cand = {}
    for (p, b), n in cnt.items():
        if n >= MIN_ALT and n > cnt.get((p, cand.get(p)), 0): cand[p] = b
    pos = sorted(cand); al = {}; depth = collections.Counter()          # al[name] = {pos: +1 changed | -1 reference}
    for q, (subs, bl) in reads.items():
        st = [a for a, _ in bl]; d = {}
        for p in pos[bisect.bisect_left(pos, bl[0][0]):bisect.bisect_left(pos, bl[-1][1])]:
            i = bisect.bisect_right(st, p) - 1
            if i < 0 or p >= bl[i][1]: continue
            depth[p] += 1
            if p not in subs: d[p] = -1
            elif subs[p] == cand[p]: d[p] = 1
        al[q] = d
    sites = {p for p in pos if depth[p] >= MIN_DEPTH and LO <= cnt[(p, cand[p])] / depth[p] <= HI}
    if not sites: return {}, {}, {}, {}, []
    w = collections.defaultdict(lambda: collections.Counter()); wn = collections.defaultdict(lambda: collections.Counter())          # wn = reads covering both
    for d in al.values():
        k = [p for p in d if p in sites]
        for i in k:
            for j in k:
                if i != j: w[i][j] += d[i] * d[j]; wn[i][j] += 1
    def grow(left):          # one block: the deepest site of `left`, then the sites of `left` that link to the block
        last = max(left, key=lambda p: (depth[p], -p)); ph = {last: 1}; score = collections.Counter(); tot = collections.Counter()
        while True:
            for j, v in w[last].items():
                if j not in ph and j in left: score[j] += ph[last] * v; tot[j] += wn[last][j]
            rest = [(abs(v), -j) for j, v in score.items() if j not in ph and abs(v) >= LINK and abs(v) >= LINK_SHARE * tot[j]]
            if not rest: return ph
            last = -max(rest)[1]; ph[last] = 1 if score[last] > 0 else -1
    ph = grow(sites); left = sites - set(ph); more = []
    while left: b = grow(left); more.append((b, {p: cand[p] for p in b})); left -= set(b)
    hap = {}
    for q, d in al.items():
        s = sum(ph[p] * a for p, a in d.items() if p in ph)
        if s: hap[q] = 0 if s > 0 else 1
    return hap, ph, {p: cand[p] for p in ph}, al, more


def deep(blocks, k):
    """[(start, end)] blocks of all reads -> intervals covered by >= k of them"""
    out = []; d = 0
    for x, s in sorted([(a, 1) for a, _ in blocks] + [(b, -1) for _, b in blocks], key=lambda e: (e[0], -e[1])):
        if d < k <= d + s: lo = x
        elif d + s < k <= d and x > lo: out.append((lo, x))
        d += s
    return out


def record(r):
    """pysam record with = / X -> (substitutions {pos: base}, blocks, introns)"""
    seq = r.query_sequence; ref = r.reference_start; q = 0; subs = {}; bl = []; intr = []; a = ref
    for op, n in r.cigartuples:
        if op in (0, 7): ref += n; q += n
        elif op == 8:
            for k in range(n): subs[ref + k] = seq[q + k]
            ref += n; q += n
        elif op in (1, 4): q += n
        elif op in (2, 3):
            if ref > a: bl.append((a, ref))
            if op == 3: intr.append((ref, ref + n))
            ref += n; a = ref
    if ref > a: bl.append((a, ref))
    return subs, bl, tuple(intr)


def family_spans(path):
    fam = collections.defaultdict(list)
    for l in (l for f in path.split(',') for l in open(f)) if path else ():          # several tables: A.tsv,B.tsv
        for x in l.split():
            m = re.fullmatch(r'(.+):(\d+)-(\d+)', x)
            if m: fam[m.group(1)].append((int(m.group(2)), int(m.group(3))))
    return fam


def collect(gtf, bam, chrom, out, fam=None):
    import pysam
    span = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[0] == chrom and f[2] == 'transcript':
            g = re.search(r'gene_id "([^"]*)"', f[8]).group(1); s = span.get(g, (10**12, 0)); span[g] = (min(s[0], int(f[3]) - 1), max(s[1], int(f[4])))
    G = sorted((a, b, g) for g, (a, b) in span.items() if not any(x <= b and a < y for x, y in (fam or {}).get(chrom, ()))); B = pysam.AlignmentFile(bam)
    dump = open(out + '.alleles', 'w') if os.environ.get('HAP_DUMP') else None
    with open(out + '.tmp', 'w') as w, open(out + '.sites', 'w') as sites, open(out + '.vars', 'w') as var, open(out + '.cov', 'w') as cov:
        for i, (a, b, g) in enumerate(G):
            n = B.count(chrom, a, b); keep = CAP / max(1, n); reads = {}; meta = {}
            for r in B.fetch(chrom, a, b):
                if r.is_secondary or r.is_supplementary or r.mapping_quality < MAPQ or r.cigartuples is None: continue
                if any(x < r.reference_end and r.reference_start < y for x, y, h in G[max(0, i - 50):i + 50] if h != g): continue          # overlaps another gene
                if keep < 1 and int(hashlib.md5(r.query_name.encode()).hexdigest()[:8], 16) / 16**8 >= keep: continue
                subs, bl, intr = record(r)
                if MAX_SUBS and len(subs) > MAX_SUBS * sum(y - x for x, y in bl): continue
                reads[r.query_name] = (subs, bl); meta[r.query_name] = (r.reference_start, r.reference_end, intr)
            if len(reads) < 20: continue
            hap, ph, alt, al, more = phase(reads); sites.writelines(f'{g}\t{chrom}\t{p + 1}\t{alt[p]}\t{0 if v > 0 else 1}\n' for p, v in sorted(ph.items()))
            for k, (b, balt) in enumerate([(ph, alt)] + more):          # per block: reads per site by the block's haplotypes and base
                bh = hap if k == 0 else {q: s < 0 for q, d in al.items() for s in [sum(b[p] * a for p, a in d.items() if p in b)] if s}
                cn = collections.Counter((p, bh.get(q), a) for q, d in al.items() for p, a in d.items() if p in b)
                var.writelines(f"{g}\t{chrom}\t{p}\t{balt[p]}\t{0 if v > 0 else 1}\t{len(b)}\t" + '\t'.join(str(cn[p, h, a]) for h in (0, 1, None) for a in (-1, 1)) + f'\t{k}\n' for p, v in sorted(b.items()))
            cov.writelines(f'{chrom}\t{x}\t{y}\t{g}\n' for x, y in deep([b for _, bl in reads.values() for b in bl], MIN_DEPTH))
            if dump:          # per read its vote at each phased site: + = haplotype 0
                for q, (subs, bl) in reads.items():
                    v = [f'{p}:{ph[p] if subs.get(p) == alt[p] else -ph[p]}' for p in ph if (p not in subs or subs[p] == alt[p]) and any(x <= p < y for x, y in bl)]
                    if v: dump.write(f"{g}\t{q}\t{','.join(v)}\n")
            for q, (s, e, intr) in meta.items(): w.write(f"{g}\t{q}\t{hap.get(q, '.')}\t{s}\t{e}\t{';'.join(f'{x}-{y}' for x, y in intr) or '.'}\t{len(ph)}\n")
    os.replace(out + '.tmp', out)


def sitecheck(alleles, mat, pat):
    """row 2215: phased sites against the parents' assemblies, and the reads a wrongly phased site moves. ALLELES = collect with HAP_DUMP=1"""
    import statistics
    d = [dict(l.rstrip('\n').split('\t') for l in open(p)) for p in (mat, pat)]
    lab = lambda q: None if q not in d[0] or q not in d[1] or d[0][q] == d[1][q] else (0 if int(d[0][q]) < int(d[1][q]) else 1)
    per = collections.defaultdict(list); n = collections.Counter(); per_site = []
    for l in open(alleles):
        g, q, v = l.rstrip('\n').split('\t'); per[g].append((lab(q), {int(a): int(b) for a, b in (x.split(':') for x in v.split(','))}))
    side = lambda s: None if s == 0 else 0 if s > 0 else 1
    for g, rows in per.items():
        cnt = [collections.Counter(), collections.Counter()]
        for t, v in rows:
            h = side(sum(v.values()))
            if h is not None and t is not None: cnt[h][t] += 1
        if not sum(cnt[0].values()) or not sum(cnt[1].values()): n['genes not judged'] += 1; continue
        mj = [0 if c[0] >= c[1] else 1 for c in cnt]
        if mj[0] == mj[1]: n['genes not judged'] += 1; continue
        n['genes judged'] += 1; ok = collections.Counter(); bad = collections.Counter()
        for t, v in rows:
            if t is None: continue
            for p, x in v.items(): (ok if mj[side(x)] == t else bad)[p] += 1
        judged = [p for p in set(ok) | set(bad) if ok[p] + bad[p] >= 5]; W = {p for p in judged if bad[p] > ok[p]}
        n['sites judged'] += len(judged); n['sites wrong'] += len(W); n['reads assigned'] += sum(side(sum(v.values())) is not None for _, v in rows)
        if not W: continue
        n['genes with a wrong site'] += 1; m = 0
        for t, v in rows:
            a, b = side(sum(v.values())), side(sum(x for p, x in v.items() if p not in W))
            if a == b: continue
            m += 1; n['reads moved'] += 1
            if t is not None: n['moved reads with truth'] += 1; n['  right today'] += a is not None and mj[a] == t; n['  right without the wrong sites'] += b is not None and mj[b] == t
        per_site.append(m / len(W))
    for k in sorted(n): print(k, n[k])
    print(f"wrong sites {n['sites wrong']} of {n['sites judged']} = {n['sites wrong'] / max(1, n['sites judged']):.4f}; reads a wrong site moves: median {statistics.median(per_site) if per_site else 'NA'}, mean {sum(per_site) / max(1, len(per_site)):.1f} per site; moved {n['reads moved']} of {n['reads assigned']} assigned = {n['reads moved'] / max(1, n['reads assigned']):.5f}")


def table_p(tab):
    from scipy.stats import chi2_contingency
    isos = [i for i in set().union(*tab) if sum(t[i] for t in tab) >= 5]; m = [[t[i] for i in isos] for t in tab]
    if len(isos) < 2 or any(sum(r) < 5 for r in m): return None
    return chi2_contingency(m)[1]


def judge(phase_tsv, mat, pat):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'asj_copies')); import asj_copies as A
    d = [dict(l.rstrip('\n').split('\t') for l in open(p)) for p in (mat, pat)]
    lab = lambda q: None if q not in d[0] or q not in d[1] or d[0][q] == d[1][q] else (0 if int(d[0][q]) < int(d[1][q]) else 1)          # 0 maternal, 1 paternal
    per = collections.defaultdict(list)
    for l in open(phase_tsv):
        g, q, h, s, e, intr, ns = l.rstrip('\n').split('\t')
        per[g].append((q, None if h == '.' else int(h), int(s), int(e), tuple(tuple(map(int, x.split('-'))) for x in intr.split(';')) if intr != '.' else (), int(ns)))
    n = collections.Counter(); maj = tot = 0; iso_c = []; iso_t = []; jc = []; jt = []
    for g, rows in per.items():
        n['genes'] += 1; n['reads'] += len(rows); n['reads assigned'] += sum(r[1] is not None for r in rows); n['genes with no phased site'] += rows[0][5] == 0
        T = {r[0]: lab(r[0]) for r in rows}; tc = collections.Counter(T.values()); both = tc[0] >= 5 and tc[1] >= 5; n['truth shows both parents'] += both
        hc = collections.Counter(r[1] for r in rows); two = hc[0] >= 5 and hc[1] >= 5; n['two haplotypes'] += two; n['truth both and two haplotypes'] += both and two
        if both:
            p = table_p([collections.Counter(r[4] for r in rows if T[r[0]] == h) for h in (0, 1)])
            if p is not None: iso_t.append(p)
            jt += [t['p'] for t in A.junction_tests([(T[r[0]], r[4], (r[2], r[3])) for r in rows])]
        if not two: continue
        cnt = [collections.Counter(T[r[0]] for r in rows if r[1] == h) for h in (0, 1)]
        if any(c[0] + c[1] == 0 for c in cnt): n['two haplotypes, one without a decided read'] += 1; continue
        mj = [0 if c[0] >= c[1] else 1 for c in cnt]; n['judged'] += 1; maj += sum(c[m] for c, m in zip(cnt, mj)); tot += sum(c[0] + c[1] for c in cnt); n['opposite majorities'] += mj[0] != mj[1]
        p = table_p([collections.Counter(r[4] for r in rows if r[1] == h) for h in (0, 1)])
        if p is not None: iso_c.append((p, table_p([collections.Counter(r[4] for r in rows if T[r[0]] == h) for h in (0, 1)]) if both else None, g))
        flip = -1 if mj[0] == 1 else 1          # cluster 0 = paternal: the truth's difference has the other sign
        tr = {t['intron']: t for t in A.junction_tests([(T[r[0]], r[4], (r[2], r[3])) for r in rows])} if mj[0] != mj[1] else {}
        jc += [(t, tr.get(t['intron']), flip, g) for t in A.junction_tests([(r[1], r[4], (r[2], r[3])) for r in rows])]
    for k in sorted(n): print(k, n[k])
    r = lambda a, b: f'{n[a]} of {n[b]} = {n[a] / max(1, n[b]):.3f}'
    print(f'H1 purity {maj} of {tot} = {maj / max(1, tot):.3f}; opposite majorities', r('opposite majorities', 'judged'))
    print('H2 recall', r('truth both and two haplotypes', 'truth shows both parents'))
    bar = 0.05 / max(1, len(iso_c)); sig = [t for t in iso_c if t[0] < bar]; ok = sum(t[1] is not None and t[1] < 0.01 for t in sig)
    print(f'H3 isoform use: tested {len(iso_c)} significant {len(sig)}; confirmed by the truth {ok} = {ok / max(1, len(sig)):.3f} | truth alone: tested {len(iso_t)} significant {sum(p < 0.05 / max(1, len(iso_t)) for p in iso_t)}')
    qs = A.bh([t[0]['p'] for t in jc]); calls = [(t, tt, f, g) for (t, tt, f, g), q in zip(jc, qs) if q < A.Q_MAX and abs(t['dpsi']) >= A.DPSI_MIN]
    okj = sum(tt is not None and tt['p'] < 0.05 and f * tt['dpsi'] * t['dpsi'] > 0 and abs(tt['dpsi']) >= 0.15 for t, tt, f, g in calls)
    qt = A.bh(jt) if jt else []
    print(f'H4 junctions: tested {len(jc)} calls {len(calls)} in {len({c[3] for c in calls})} genes; confirmed by the truth {okj} = {okj / max(1, len(calls)):.3f} | truth alone: tested {len(jt)} with q < 0.05 {sum(q < 0.05 for q in qt)}')
    for t, tt, f, g in sorted(calls, key=lambda c: c[0]['p'])[:int(os.environ.get('HAP_SHOW', 12))]: print('  ', g, t['intron'], f"used {t['u0']}/{t['s0']} v {t['u1']}/{t['s1']} p {t['p']:.2g}", 'truth', None if tt is None else f"{tt['u0']}/{tt['s0']} v {tt['u1']}/{tt['s1']} p {tt['p']:.2g}")


def usage(rows, min_reads=3):
    """rows of one gene (read, hap, start, end, introns, _) -> [(intron, used, spanning, used0, spanning0, used1, spanning1)] for introns on >= min_reads reads"""
    import numpy as np
    car = collections.Counter(j for r in rows for j in set(r[4])); keep = sorted(j for j, n in car.items() if n >= min_reads)
    if not keep: return []
    st = np.array([r[2] for r in rows]); en = np.array([r[3] for r in rows]); grp = np.array([-1 if r[1] is None else r[1] for r in rows]); out = []
    c0, c1 = (collections.Counter(j for r in rows if r[1] == h for j in set(r[4])) for h in (0, 1))          # speed 2026-12-18: reads using j, per haplotype
    for j in keep:
        sp = (st <= j[0]) & (en >= j[1])
        out.append((j, car[j], int(sp.sum()), c0[j], int((sp & (grp == 0)).sum()), c1[j], int((sp & (grp == 1)).sum())))
    return out


MIN_HAP_READS = 2          # a transcript is written for a haplotype with this many of its reads on the transcript's intron chain
COMP = str.maketrans('ACGTN', 'TGCAN')


def transcripts(gtf):
    """GTF -> ({gene: [(transcript, strand, [(start, end)] exons, 0-based)]}, transcripts with an intron only; {gene: strand})"""
    ex = collections.defaultdict(list); meta = {}; out = collections.defaultdict(list)
    def attr(s, k):          # = re.search(k + ' "([^"]*)"', s).group(1): the first occurrence, an error when absent (speed 2026-12-18)
        i = s.index(k + ' "') + len(k) + 2; return s[i:s.index('"', i)]
    for l in open(gtf):
        f = l.rstrip('\n').split('\t')
        if len(f) > 8 and f[2] == 'exon':
            t = attr(f[8], 'transcript_id'); ex[t].append((int(f[3]) - 1, int(f[4]))); meta[t] = (attr(f[8], 'gene_id'), f[6])
    for t, (g, strand) in meta.items():
        if len(ex[t]) > 1: out[g].append((t, strand, sorted(ex[t])))
    return out, {g: s for g, s in meta.values()}


def hap_seq(exon_seqs, exons, sites, h, strand, indels=()):
    """reference sequence of the exons with haplotype h's base at each phased site (pos, changed base, haplotype of the changed base) and, with
    HAP_INDELS=1, its linked indels (pos, D | I, length, inserted bases, haplotype): a deletion is cut at the exon's ends, an insertion needs a base of the exon on both sides"""
    out = []
    for q, (a, b) in zip(exon_seqs, exons):
        q = list(q.upper())
        for p, base, side in sites:
            if a <= p < b and side == h: q[p - a] = base
        for p, kind, n, ins, side in sorted(indels, reverse=True):          # from the right: the positions before stay valid
            if side != h: continue
            if kind == 'I' and a < p < b: q[p - a:p - a] = [ins]
            elif kind == 'D' and max(p, a) < min(p + n, b): del q[max(p, a) - a:min(p + n, b) - a]
        out.append(''.join(q))
    q = ''.join(out)
    return q.translate(COMP)[::-1] if strand == '-' else q


def editing(subs, strand):
    """every substitution (REF + ALT) of a block is A>G on the transcript strand: its two read groups are edited and unedited reads"""
    return any(all(x == e for x in subs) for e, s in (('AG', '+'), ('TC', '-')) if strand in (s, '.'))


DENSE = (5, 10.0)          # row 2332: a block of >= 5 sites at >= 10 per kb of covered sequence is a second sequence (another copy, foreign reads), not an allele


def dense(pos, cov):
    """pos = the block's site positions, cov = the gene's callable intervals: >= DENSE[0] sites at >= DENSE[1] per kb between the first and the last"""
    lo, hi = min(pos), max(pos) + 1
    return len(pos) >= DENSE[0] and 1000 * len(pos) >= DENSE[1] * sum(max(0, min(b, hi) - max(a, lo)) for a, b in cov)


def vcf_row(chrom, p, ref, alt, side, nsites, ps, gene, c, flt='', hap=False):
    """c = reads: reference / changed base on haplotype 0, on haplotype 1 (of the block), on neither. A site that links to no other is not phased"""
    gt = ('1|0' if side == 0 else '0|1', str(ps)) if nsites > 1 else ('0/1', '.')
    return f"{chrom}\t{p + 1}\t.\t{ref}\t{alt}\t.\t{flt or ('lone' if nsites < 2 else 'PASS')}\tGENE={gene};BS={nsites}{';HAP' if hap else ''}\tGT:PS:AD:HC\t{gt[0]}:{gt[1]}:{c[0] + c[2] + c[4]},{c[1] + c[3] + c[5]}:{','.join(map(str, c[:4]))}\n"


def vcf_contig(ic):
    """one contig's rows of the VCF: (text, {gene: [(position, changed base, its haplotype)] of the gene's own haplotypes}, rows by FILTER, sites)"""
    import pysam
    (i, c), (d, fa, gs) = ic, PHASED; F = pysam.FastaFile(fa); sites = collections.defaultdict(list); seen = set(); nv = collections.Counter(); w = []
    rows = [l.rstrip('\n').split('\t') for l in open(f'{d}/{i}.tsv.vars')]; blk = collections.defaultdict(list)
    for f in rows: f.append(F.fetch(c, int(f[2]), int(f[2]) + 1).upper()); blk[f[0], f[12]].append(f)
    sp = {k: (min(int(f[2]) for f in v), max(int(f[2]) for f in v)) for k, v in blk.items() if len(v) > 1}
    cov = collections.defaultdict(list)
    for l in open(f'{d}/{i}.tsv.cov'): _, x, y, g = l.split(); cov[g].append((int(x), int(y)))
    flt = {k: 'editing' if editing([f[13] + f[3] for f in v], gs.get(k[0], '.')) else 'dense' if dense([int(f[2]) for f in v], cov[k[0]]) else 'third' if k in sp and any(j[0] == k[0] and int(j[1]) < int(k[1]) and x <= sp[k][1] and sp[k][0] <= y for j, (x, y) in sp.items()) else '' for k, v in blk.items()}
    for f in sorted(rows, key=lambda f: int(f[2])):
        g, p, n, k = f[0], int(f[2]), int(f[5]), (f[0], f[12])
        if n > 1 and f[12] == '0' and not flt[k]: sites[g].append((p, f[3], int(f[4])))          # the gene's own haplotypes, when they are haplotypes
        if (c, p) in seen: continue          # two genes at one position: the first is written
        seen.add((c, p)); nv[flt[k] or ('lone' if n < 2 else 'PASS')] += 1; w.append(vcf_row(c, p, f[13], f[3], int(f[4]), n, min(int(x[2]) for x in blk[k]) + 1, g, list(map(int, f[6:12])), flt[k], n > 1 and f[12] == '0'))
    return ''.join(w), dict(sites), nv, len(seen)


INDEL_LINK = 0.9          # rows 2405 / 2407: share of an indel's carriers on one haplotype, and of the covering non-carriers on the other


def indel_linked(car, cov):
    """car / cov = reads carrying / covering the indel, by haplotype"""
    h = 0 if car[0] >= car[1] else 1; rest = sum(cov) - sum(car)
    return car[h] >= INDEL_LINK * sum(car) and rest > 0 and cov[1 - h] - car[1 - h] >= INDEL_LINK * rest


def indel_row(chrom, p, kind, anchor, ins, car, cov, ps, bs, gene):
    """p = first deleted base, or the base an insertion precedes (0-based); anchor = the reference from p - 1 on (the base before, then the deleted bases)"""
    ref, alt = (anchor, anchor[0]) if kind == 'D' else (anchor[0], anchor[0] + ins)
    return f"{chrom}\t{p}\t.\t{ref}\t{alt}\t.\tPASS\tGENE={gene};BS={bs};HAP;INDEL\tGT:PS:AD:HC\t{'1|0' if car[0] >= car[1] else '0|1'}:{ps}:{sum(cov) - sum(car)},{sum(car)}:{cov[0] - car[0]},{car[0]},{cov[1] - car[1]},{car[1]}\n"


def indel_spans(path, own):
    """{gene: (first, last covered base)} of the genes in `own`, in the order of the contig's .cov table"""
    span = {}
    for l in open(path):
        _, x, y, g = l.split()
        if g in own: s = span.get(g, (10**12, 0)); span[g] = (min(s[0], int(x)), max(s[1], int(y)))
    return span


def indel_contig(ic):
    """HAP_INDELS=1 without the Rust table: one contig's linked indels from the reads, [(gene, position, D | I, length, inserted bases, carriers, covering)]"""
    import pysam
    (i, c), (d, bam, hap, own) = ic, INDELS; B = pysam.AlignmentFile(bam); out = []
    for g, (a, b) in sorted(indel_spans(f'{d}/{i}.tsv.cov', own).items(), key=lambda x: x[1]):
        rows = []
        for r in B.fetch(c, a, b):
            if r.is_secondary or r.is_supplementary or r.mapping_quality < MAPQ or r.cigartuples is None or r.query_name not in hap[g]: continue
            p = s = r.reference_start; q = 0; bl = []; ev = {}
            for op, n in r.cigartuples:
                if op in (0, 7, 8): p += n; q += n
                elif op == 2: ev['D', p, n] = ''; p += n
                elif op == 1: ev['I', p, n] = r.query_sequence[q:q + n].upper(); q += n
                elif op == 3: bl.append((s, p)); p += n; s = p
                elif op == 4: q += n
            bl.append((s, p)); rows.append((hap[g][r.query_name], bl, ev))
        cnt = collections.Counter(e for _, _, ev in rows for e in ev)
        for (kind, p, n), k in sorted(cnt.items(), key=lambda x: x[0][1]):
            if k < MIN_ALT or not max(a, 1) <= p < b: continue
            end = p + n if kind == 'D' else p + 1; car = [0, 0]; cov = [0, 0]
            for h, bl, ev in rows:
                if any(x <= p and end <= y for x, y in bl): cov[h] += 1; car[h] += (kind, p, n) in ev
            if sum(cov) < MIN_DEPTH or not LO * sum(cov) <= sum(car) <= HI * sum(cov) or not indel_linked(car, cov): continue
            out.append((g, p, kind, n, collections.Counter(ev[kind, p, n] for _, _, ev in rows if (kind, p, n) in ev).most_common(1)[0][0], car, cov))
    return out


def indel_table(d, i, own):
    """the same rows from DIR/I.tsv.indels of `bam_tables hap-collect --indels` (register 2412), genes in the order of indel_contig"""
    per = collections.defaultdict(list)
    for l in open(f'{d}/{i}.tsv.indels'):
        g, _, p, kind, n, ins, c0, c1, v0, v1 = l.rstrip('\n').split('\t')
        if g in own: per[g].append((g, int(p), kind, int(n), '' if ins == '.' else ins, [int(c0), int(c1)], [int(v0), int(v1)]))
    return [r for g, _ in sorted(indel_spans(f'{d}/{i}.tsv.cov', own).items(), key=lambda x: x[1]) for r in per[g]]


def add_indels(vcf, reads_gz, fa, bam, chroms, d, mp):
    """HAP_INDELS=1 (opt-in, rows 2407 / 2412): linked indels merged into the VCF just written, in genes whose own block is PASS. The substitution rows
    are untouched. Returns (rows written, {gene: [(position, D | I, length, inserted bases, haplotype)]})"""
    import gzip, pysam
    head = []; body = []; own = {}; ci = {c: i for i, c in enumerate(chroms)}; F = pysam.FastaFile(fa)
    for l in open(vcf):
        if l[0] == '#': head.append(l); continue
        f = l.split('\t'); body.append((ci[f[0]], int(f[1]) - 1, 0, l))
        if f[6] == 'PASS' and f[7].endswith(';HAP'): own.setdefault(f[7].split('GENE=')[1].split(';')[0], (f[9].split(':')[1], f[7].split('BS=')[1].split(';')[0]))
    if all(os.path.exists(f'{d}/{i}.tsv.indels') for i in range(len(chroms))): per = (indel_table(d, i, own) for i in range(len(chroms)))
    else:          # the Python read pass, or a binary without --indels: one more pass over the reads
        hap = collections.defaultdict(dict)
        with gzip.open(reads_gz, 'rt') as f:
            next(f)
            for l in f:
                g, q, h = l.rstrip('\n').split('\t')
                if g in own and h in ('0', '1'): hap[g][q] = int(h)
        global INDELS; INDELS = (d, bam, hap, own)          # the workers are forked after this line
        with mp() as pool: per = pool.map(indel_contig, list(enumerate(chroms)), chunksize=1)
    seen = set(); n = 0; by = collections.defaultdict(list)
    for i, rows in enumerate(per):
        for g, p, kind, ln, ins, car, cov in rows:
            l = indel_row(chroms[i], p, kind, F.fetch(chroms[i], p - 1, p + (ln if kind == 'D' else 0)).upper(), ins, car, cov, *own[g], g); k = tuple(l.split('\t', 5)[:5])
            by[g].append((p, kind, ln, ins, 0 if car[0] >= car[1] else 1))
            if k not in seen: seen.add(k); n += 1; body.append((i, p - 1, 1, l))          # two genes at one place: the first is written
    head.insert(-1, '##INFO=<ID=INDEL,Number=0,Type=Flag,Description="Insertion or deletion linked to the gene\'s haplotypes: 0.9 of its reads on one, 0.9 of the covering reads without it on the other (HAP_INDELS=1)">\n')
    with open(vcf, 'w') as w: w.writelines(head); w.writelines(l for *_, l in sorted(body))
    return n, dict(by)


def phased(prefix, fa, bam, chroms, d, htx, gs, mp):
    """the opt-in products of HAP_FASTA (rows 2330, 2331). htx = (gene, chrom, transcript, strand, exons, reads of haplotype 0, 1, none) of genes with two haplotypes; gs = {gene: strand}"""
    import pysam
    F = pysam.FastaFile(fa); B = pysam.AlignmentFile(bam); sites = collections.defaultdict(list); seen = 0; nv = collections.Counter()
    with open(prefix + '.hap.vcf.tmp', 'w') as w:
        w.write(f'##fileformat=VCFv4.2\n##source=rustle haplotypes (hap_phase.py)\n##reference={fa}\n' + ''.join(f'##contig=<ID={c},length={B.get_reference_length(c)}>\n' for c in chroms)
                + '##FILTER=<ID=lone,Description="A site that links to no other site: nothing confirms it; not phased">\n'
                + '##FILTER=<ID=editing,Description="Every site of the block is A>G on the transcript strand: edited against unedited reads, not two haplotypes">\n'
                + '##FILTER=<ID=dense,Description="A block of 5 or more sites at 10 or more per kb of covered sequence: a second sequence at the place (another copy, reads of another sample), not an allele">\n'
                + '##FILTER=<ID=third,Description="The block lies inside the span of an earlier block of the gene: a third group of reads at one place (another copy, or editing)">\n'
                + '##INFO=<ID=HAP,Number=0,Type=Flag,Description="The block is the gene\'s two haplotypes of PREFIX.hap.reads.tsv.gz (same numbers)">\n'
                + '##INFO=<ID=GENE,Number=1,Type=String,Description="Gene of the assembly">\n##INFO=<ID=BS,Number=1,Type=Integer,Description="Linked sites in the block (phase set)">\n'
                + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype; left allele = haplotype 0 of the block">\n'
                + '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set: position of the first site of the block">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Reads with the reference base, with the changed base">\n'
                + '##FORMAT=<ID=HC,Number=4,Type=Integer,Description="Reads of haplotype 0 of the block with the reference base, with the changed base; the same for haplotype 1">\n'
                + f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{os.path.basename(prefix)}\n')
        global PHASED; PHASED = (d, fa, gs)          # the workers are forked after this line
        with mp() as pool:
            for text, st, n_, ns in pool.imap(vcf_contig, list(enumerate(chroms)), chunksize=1): w.write(text); sites.update(st); nv += n_; seen += ns
    ni, ind = add_indels(prefix + '.hap.vcf.tmp', prefix + '.hap.reads.tsv.gz.tmp', fa, bam, chroms, d, mp) if os.environ.get('HAP_INDELS') == '1' else (None, {})
    with open(prefix + '.hap.callable.bed.tmp', 'w') as w:
        for i in range(len(chroms)): w.writelines(sorted(open(f'{d}/{i}.tsv.cov'), key=lambda l: int(l.split('\t')[1])))
    nt = 0
    with open(prefix + '.hap.transcripts.tsv.tmp', 'w') as tab, open(prefix + '.hap.gtf.tmp', 'w') as gt, open(prefix + '.hap.fa.tmp', 'w') as fo:
        tab.write('gene\ttranscript\tchrom\tstrand\thaplotype0_reads\thaplotype1_reads\tunassigned_reads\tlinked_sites_in_gene\tlinked_sites_in_exons\n')
        for g, c, t, strand, ex, *cnt in htx:
            inx = [x for x in sites[g] if any(a <= x[0] < b for a, b in ex)]; idx = [x for x in ind.get(g, ()) if any(a < x[0] < b if x[1] == 'I' else a < x[0] + x[2] and x[0] < b for a, b in ex)]
            tab.write(f"{g}\t{t}\t{c}\t{strand}\t{cnt[0]}\t{cnt[1]}\t{cnt[2]}\t{len(sites[g])}\t{len(inx)}\n")
            if not sites[g]: continue
            seqs = [F.fetch(c, a, b) for a, b in ex]
            for h in (0, 1):
                if cnt[h] < MIN_HAP_READS: continue
                nt += 1; a = f'gene_id "{g}"; transcript_id "{t}.h{h}"; source_transcript "{t}"; haplotype "{h}"; haplotype_reads "{cnt[h]}"; other_haplotype_reads "{cnt[1 - h]}"; linked_sites "{len(inx)}";' + ('' if ni is None else f' linked_indels "{sum(x[4] == h for x in idx)}";')
                gt.write(f'{c}\trustle_hap\ttranscript\t{ex[0][0] + 1}\t{ex[-1][1]}\t.\t{strand}\t.\t{a}\n' + ''.join(f'{c}\trustle_hap\texon\t{x + 1}\t{y}\t.\t{strand}\t.\t{a}\n' for x, y in ex))
                fo.write(f'>{t}.h{h} gene={g} haplotype={h} reads={cnt[h]} linked_sites={len(inx)}{"" if ni is None else f" linked_indels={sum(x[4] == h for x in idx)}"}\n{hap_seq(seqs, ex, inx, h, strand, idx)}\n')
    ds = nv['dense'] / max(1, nv['dense'] + nv['PASS'])          # 0.03-0.06 in five clean libraries, 0.32 in one with reads of another species (row 2332)
    warn = f'; WARNING: dense blocks hold {ds:.2f} of the block sites (0.03-0.06 in clean libraries): reads of another sample or species in this library? PASS is not reliable here; see HAP_MAX_SUBS' if ds >= 0.15 and nv['dense'] + nv['PASS'] >= 200 else ''   # fewer sites: a share means nothing (bundled example: 17 sites)
    return warn + f'; phased products: {seen} sites in {prefix}.hap.vcf ({", ".join(f"{k} {nv[k]}" for k in ("PASS", "dense", "third", "editing", "lone"))}{"" if ni is None else f"; {ni} linked indels"}), {nt} transcripts by haplotype in {prefix}.hap.gtf'


def contig_stats(ic):
    """the genes whose first row starts in bytes [lo, hi) of a contig's collect table (a gene's rows are together): (rows of hap.reads,
    rows of hap.genes, junction tests, transcripts by haplotype, rows of hap.usage, reads, reads assigned)"""
    (i, c, lo, hi), (d, tx, ux, A) = ic, STATS; per = collections.defaultdict(list); rd = []; genes = []; jun = []; htx = []; us = []; nr = na = 0
    f = open(f'{d}/{i}.tsv', 'rb'); before = None; chains = {}
    if lo:          # the gene of the last row that starts before lo belongs to the piece before
        f.seek(max(0, lo - (1 << 20)))
        if f.tell(): f.readline()
        while f.tell() < lo: before = f.readline().split(b'\t', 1)[0].decode()
    while True:
        at = f.tell(); l = f.readline().decode()
        if not l: break
        g, q, h, s, e, intr, ns = l.rstrip('\n').split('\t')
        if g == before: continue
        before = None
        if at >= hi and g not in per: break
        ch = chains.get(intr)          # speed 2026-12-18: reads share their chains; each chain's text is parsed once a piece
        if ch is None: ch = chains[intr] = tuple(tuple(map(int, x.split('-'))) for x in intr.split(';')) if intr != '.' else ()
        per[g].append((q, None if h == '.' else int(h), int(s), int(e), ch, int(ns)))
    for g, rows in per.items():
        hc = collections.Counter(r[1] for r in rows); nr += len(rows); na += hc[0] + hc[1]
        rd += [f'{g}\t{r[0]}\t{r[1]}\n' for r in rows if r[1] is not None]
        two = hc[0] >= 5 and hc[1] >= 5
        genes.append([g, c, len(rows), hc[0], hc[1], rows[0][5], table_p([collections.Counter(r[4] for r in rows if r[1] == h) for h in (0, 1)]) if two else None])
        if two: jun += [(g, c, t) for t in A.junction_tests([(r[1], r[4], (r[2], r[3])) for r in rows])]
        if two and g in tx:
            by = collections.Counter((r[4], r[1]) for r in rows)
            htx += [(g, c, t, strand, ex, *(by[tuple((a[1], b[0]) for a, b in zip(ex, ex[1:])), h] for h in (0, 1, None))) for t, strand, ex in tx[g]]
        if ux: us += [f"{g}\t{c}\t{j[0] + 1}\t{j[1]}\t" + '\t'.join(map(str, v)) + '\n' for j, *v in usage(rows)]
    return ''.join(rd), genes, jun, htx, ''.join(us), nr, na


def report(gtf, bam, prefix, threads, fam_path=None, extra=None):
    """extra (`--extra`, passed by the pipeline since 2026-12-08): also PREFIX.hap.sites.tsv and PREFIX.hap.usage.tsv, the inputs of hap_compare.py"""
    if fam_path == '--extra': fam_path, extra = None, '--extra'
    # 2026-12-18: the whole report in Rust (`bam_tables hap-report`, src/hap_report.rs, same products) unless a switch needs this script
    py = os.environ.get('HAP_DUMP') or os.environ.get('RUSTLE_HAP_COLLECT_PYTHON') == '1' or (os.environ.get('HAP_INDELS') == '1' and os.environ.get('HAP_FASTA'))
    exe = None if py else os.environ.get('RUSTLE_BAM_TABLES_BIN') or shutil.which('bam_tables')
    if exe:
        if subprocess.run([exe, 'hap-report', gtf, bam, prefix, str(threads), '--fam', fam_path or '', '--fasta', os.environ.get('HAP_FASTA') or '', '--link', str(LINK),
                           '--link-share', repr(LINK_SHARE), '--max-subs', repr(MAX_SUBS)] + ['--extra'] * bool(extra)).returncode == 0: return
        import glob
        for f in glob.glob(glob.escape(prefix) + '.hap.*.tmp'): os.remove(f)
        print('hap_phase: bam_tables hap-report failed; the script runs the report', file=sys.stderr)
    import pysam, gzip, multiprocessing, threading, queue
    sp = threading.Thread(target=__import__, args=('scipy.stats',)); sp.start()          # speed 2026-12-18: 3.5 s of import while the reads are collected
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'asj_copies')); import asj_copies as A
    B = pysam.AlignmentFile(bam); n = 0
    for r in B.fetch(until_eof=True):          # the sites are the X operations: a BAM written without --eqx has none
        if r.cigartuples and not r.is_secondary:
            if any(op == 0 for op, _ in r.cigartuples): sys.exit(f'hap_phase: {bam} has M in its CIGARs; map with --eqx (= / X)')
            n += 1
            if n >= 200: break
    chroms = sorted({l.split('\t', 1)[0] for l in open(gtf) if not l.startswith('#')} & set(B.references), key=B.references.index); B.close()          # the BAM header's (= FASTA's) contig order (a set's order differs from run to run)
    fam = family_spans(fam_path); d = prefix + '.hap.d'; os.makedirs(d, exist_ok=True)
    for f in os.listdir(d):          # a crashed earlier run's indel tables: add_indels would take them as this run's
        if f.endswith('.tsv.indels'): os.remove(f'{d}/{f}')
    WANT_INDELS = os.environ.get('HAP_INDELS') == '1' and bool(os.environ.get('HAP_FASTA'))          # the binary's fifth table; a binary without --indels fails and the Python read pass runs
    exe = None if os.environ.get('HAP_DUMP') or os.environ.get('RUSTLE_HAP_COLLECT_PYTHON') == '1' else os.environ.get('RUSTLE_BAM_TABLES_BIN') or shutil.which('bam_tables')
    if exe:
        with open(f'{d}/contigs', 'w') as w: w.writelines(c + '\n' for c in chroms)
        proc = subprocess.Popen([exe, 'hap-collect', gtf, bam, f'{d}/contigs', d, '--fam', fam_path or '', '--link', str(LINK), '--link-share', repr(LINK_SHARE), '--max-subs', repr(MAX_SUBS), '--threads', str(threads)] + ['--indels'] * WANT_INDELS)
    fa = os.environ.get('HAP_FASTA')
    try: tx, gs = transcripts(gtf) if fa else ({}, {})          # speed 2026-12-18: parsed while the binary reads the BAM
    except BaseException:
        if exe: proc.kill(); proc.wait()
        raise
    if exe:
        done = proc.wait() == 0
        os.remove(f'{d}/contigs')
    mp = lambda: multiprocessing.get_context('fork').Pool(max(1, min(int(threads), len(chroms) or 1)))
    if not (exe and done):
        with mp() as pool: pool.starmap(collect, [(gtf, bam, c, f'{d}/{i}.tsv', fam) for i, c in enumerate(chroms)], chunksize=1)
    genes = []; jun = []; nr = na = 0; ux = open(prefix + '.hap.usage.tsv.tmp', 'w') if extra else None
    htx = []
    if ux: ux.write('gene\tchrom\tintron_start\tintron_end\tused\tspanning\tused0\tspanning0\tused1\tspanning1\n')
    sp.join()          # scipy.stats loaded before the fork: each worker imported it on first use (3.4 s CPU each, 64 workers)
    global STATS; STATS = (d, tx, bool(ux), A)          # the workers are forked after this line
    with gzip.open(prefix + '.hap.reads.tsv.gz.tmp', 'wt') as w, multiprocessing.get_context('fork').Pool(max(1, int(threads))) as pool:   # pieces, not contigs: every thread
        w.write('gene\tread\thaplotype\n')
        size = [os.path.getsize(f'{d}/{i}.tsv') for i in range(len(chroms))]; step = int(os.environ.get('HAP_STATS_BYTES') or 4 << 20)          # pieces of 4 MB of a contig's table, in order
        # speed 2026-12-18: the reads table is compressed on its own thread (zlib lets go of the GIL); 4.7 s of the main
        # thread's time between results before. Same bytes, same order; a failed write is raised here, not lost.
        q, err = queue.Queue(8), []
        def put_rows():
            try:
                for x in iter(q.get, None): w.write(x)
            except BaseException as e: err.append(e); [None for _ in iter(q.get, None)]          # drain, so the producer never blocks
        wr = threading.Thread(target=put_rows); wr.start()
        try:
            for rd, g_, j_, h_, u_, r_, a_ in pool.imap(contig_stats, [(i, c, lo, min(lo + step, size[i])) for i, c in enumerate(chroms) for lo in range(0, size[i], step)], chunksize=1):
                q.put(rd); genes += g_; jun += j_; htx += h_; nr += r_; na += a_
                if ux: ux.write(u_)
        finally:
            q.put(None); wr.join()
        if err: raise err[0]
        for i in range(len(chroms)): os.remove(f'{d}/{i}.tsv')
    if ux:
        ux.close()
        with open(prefix + '.hap.sites.tsv.tmp', 'w') as w:
            w.write('gene\tchrom\tposition\tchanged_base\thaplotype_of_changed_base\n')
            for i in range(len(chroms)): w.write(open(f'{d}/{i}.tsv.sites').read())
    more = phased(prefix, fa, bam, chroms, d, htx, gs, mp) if fa else ''
    for i in range(len(chroms)):
        for x in ('sites', 'vars', 'cov', 'indels'):
            if x != 'indels' or os.path.exists(f'{d}/{i}.tsv.indels'): os.remove(f'{d}/{i}.tsv.{x}')
    os.rmdir(d)
    nt = sum(x[6] is not None for x in genes); f = lambda v: 'NA' if v is None else format(v, '.3g'); ni = nj = 0
    with open(prefix + '.hap.genes.tsv.tmp', 'w') as w:
        w.write('gene\tchrom\treads\thaplotype0_reads\thaplotype1_reads\tphased_sites\tisoform_use_p\tisoform_use_call\n')
        for g, c, n_, h0, h1, ns, p in genes:
            call = p is not None and p < 0.05 / nt; ni += call; w.write(f"{g}\t{c}\t{n_}\t{h0}\t{h1}\t{ns}\t{f(p)}\t{'NA' if p is None else int(call)}\n")
    qs = A.bh([t['p'] for _, _, t in jun])
    with open(prefix + '.hap.junctions.tsv.tmp', 'w') as w:
        w.write('gene\tchrom\tintron_start\tintron_end\tused0\tspanning0\tused1\tspanning1\tp\tq\tdifference\tcall\n')
        for (g, c, t), q in zip(jun, qs):
            call = q < A.Q_MAX and abs(t['dpsi']) >= A.DPSI_MIN; nj += call
            w.write(f"{g}\t{c}\t{t['intron'][0] + 1}\t{t['intron'][1]}\t{t['u0']}\t{t['s0']}\t{t['u1']}\t{t['s1']}\t{t['p']:.3g}\t{q:.3g}\t{t['dpsi']:.3f}\t{int(call)}\n")
    # every product under its final name only now, hap.genes.tsv last: a killed run leaves .tmp files (the driver removes
    # them) and no mix of this run's and an earlier run's tables that `all` would take as done
    for x in ('usage.tsv', 'sites.tsv', 'vcf', 'callable.bed', 'transcripts.tsv', 'gtf', 'fa', 'reads.tsv.gz', 'junctions.tsv', 'genes.tsv'):
        if os.path.exists(f'{prefix}.hap.{x}.tmp'): os.replace(f'{prefix}.hap.{x}.tmp', f'{prefix}.hap.{x}')
    print(f"{len(genes)} genes with >= 20 reads, two haplotypes in {sum(x[3] >= 5 and x[4] >= 5 for x in genes)}, {na} of {nr} reads assigned; isoform use differs in {ni} of {nt} genes; {nj} allele-specific junctions of {len(jun)} tested{more}")


def main():
    if sys.argv[1:] == ['--selftest']:
        import random, tempfile; rnd = random.Random(1); reads = {}
        for i in range(60):          # two haplotypes: A carries 100 and 300, B carries 200; reads cover two of three sites; one error site
            h = i % 2; lo = rnd.choice((50, 150)); subs = {p: 'T' for p in ((100, 300) if h == 0 else (200,)) if lo <= p < lo + 200}
            if i == 7: subs[160] = 'G'
            reads[f'{"AB"[h]}{i}'] = (subs, [(lo, lo + 200)])
        hap, ph, alt, al, more = phase(reads); assert more == [] and alt == {100: 'T', 200: 'T', 300: 'T'} and set(ph) == {100, 200, 300} and ph[100] == ph[300] == -ph[200], ph
        assert len({hap[q] for q in hap if q[0] == 'A'}) == 1 and len({hap[q] for q in hap if q[0] == 'B'}) == 1 and hap['A0'] != hap['B1'] and len(hap) == 60
        assert phase({f'r{i}': ({}, [(0, 100)]) for i in range(30)}) == ({}, {}, {}, {}, [])
        assert al['A0'][100 if 100 in al['A0'] else 300] == 1 and sum(100 in d for d in al.values()) == sum(lo <= 100 < lo + 200 for _, [(lo, _)] in reads.values())
        assert deep([(0, 10), (5, 15), (5, 8), (10, 20)], 2) == [(5, 15)] and deep([(0, 10), (10, 20)], 2) == [] and deep([(0, 5)] * 2 + [(7, 9)] * 2, 2) == [(0, 5), (7, 9)]
        assert hap_seq(['acgt', 'ttaa'], [(10, 14), (20, 24)], [(11, 'T', 0), (21, 'G', 1), (50, 'A', 0)], 0, '+') == 'ATGTTTAA' and hap_seq(['acgt', 'ttaa'], [(10, 14), (20, 24)], [(11, 'T', 0), (21, 'G', 1)], 1, '-') == 'TTCAACGT'
        assert vcf_row('c', 9, 'A', 'G', 1, 3, 4, 'g1', [5, 0, 1, 6, 2, 2]) == 'c\t10\t.\tA\tG\t.\tPASS\tGENE=g1;BS=3\tGT:PS:AD:HC\t0|1:4:8,8:5,0,1,6\n' and 'BS=3;HAP\t' in vcf_row('c', 9, 'A', 'G', 1, 3, 4, 'g1', [0] * 6, '', True) and '\tlone\t' in vcf_row('c', 9, 'A', 'G', 0, 1, 10, 'g1', [5, 0, 1, 6, 2, 2]) and '0/1:.:' in vcf_row('c', 9, 'A', 'G', 0, 1, 10, 'g1', [0] * 6)
        assert dense([100, 110, 120, 130, 140], [(0, 1000)]) and not dense([100, 110, 120, 130], [(0, 1000)]) and not dense([100, 300, 500, 700, 900], [(0, 1000)]) and dense([100, 300, 500, 700, 900], [(0, 150), (850, 1000)])
        assert editing(['AG', 'AG'], '+') and editing(['TC'], '-') and editing(['TC', 'TC'], '.') and not editing(['AG', 'TC'], '.') and not editing(['AG'], '-') and not editing(['AG', 'CT'], '+')
        assert '\tediting\t' in vcf_row('c', 9, 'A', 'G', 0, 2, 10, 'g1', [0] * 6, 'editing') and '\tlone\t' in vcf_row('c', 9, 'A', 'G', 0, 1, 10, 'g1', [0] * 6) and '\tediting\t' in vcf_row('c', 9, 'A', 'G', 0, 1, 10, 'g1', [0] * 6, 'editing')
        two = dict(reads); two.update({f'{"CD"[i % 2]}{i}': ({p: 'G' for p in ((5000, 5100) if i % 2 == 0 else (5050,))}, [(4990, 5200)]) for i in range(40)})          # a second gene part no read joins to the first
        h2, ph2, alt2, al2, more2 = phase(two); assert (h2, ph2, alt2) == (hap, ph, alt) and len(more2) == 1 and set(more2[0][0]) == {5000, 5050, 5100} and more2[0][0][5000] == more2[0][0][5100] == -more2[0][0][5050]
        with tempfile.NamedTemporaryFile('w') as t:
            t.write('c\tx\texon\t11\t20\t.\t-\t.\tgene_id "g"; transcript_id "t1";\nc\tx\texon\t1\t5\t.\t-\t.\tgene_id "g"; transcript_id "t1";\nc\tx\texon\t1\t5\t.\t+\t.\tgene_id "g"; transcript_id "mono";\n'); t.flush()
            assert transcripts(t.name) == ({'g': [('t1', '-', [(0, 5), (10, 20)])]}, {'g': '+'})
        import tempfile, io, contextlib
        with tempfile.TemporaryDirectory() as d:          # site 3 puts the changed base on the wrong side; it moves the two reads that only it covers
            rows = [(f'm{i}', '1:1,2:1,3:-1', 0, 5) for i in range(6)] + [(f'p{i}', '1:-1,2:-1,3:1', 5, 0) for i in range(6)] + [('x', '3:-1', 0, 5), ('y', '3:1', 5, 0)]
            open(d + '/a', 'w').writelines(f'G\t{q}\t{v}\n' for q, v, _, _ in rows); open(d + '/m', 'w').writelines(f'{q}\t{m}\n' for q, _, m, _ in rows); open(d + '/p', 'w').writelines(f'{q}\t{p_}\n' for q, _, _, p_ in rows)
            b = io.StringIO()
            with contextlib.redirect_stdout(b): sitecheck(d + '/a', d + '/m', d + '/p')
            assert 'wrong sites 1 of 3' in b.getvalue() and 'moved 2 of 14' in b.getvalue(), b.getvalue()
        assert usage([('a', 0, 0, 100, ((10, 20),), 1), ('b', 0, 0, 100, ((10, 20),), 1), ('c', 1, 0, 100, ((10, 20),), 1), ('d', 1, 0, 100, (), 1), ('e', None, 15, 100, (), 1)]) == [((10, 20), 3, 4, 2, 2, 1, 2)]
        class R: query_sequence = 'ACGTACGTAC'; reference_start = 10; cigartuples = [(4, 1), (7, 3), (8, 1), (3, 100), (7, 2), (2, 1), (7, 3)]
        assert record(R) == ({13: 'A'}, [(10, 14), (114, 116), (117, 120)], ((14, 114),))
        import tempfile
        with tempfile.NamedTemporaryFile('w') as t: t.write('annotation\trepresentative\nc1:5-9\tc2:100-200\n'); t.flush(); assert family_spans(t.name) == {'c1': [(5, 9)], 'c2': [(100, 200)]}
        assert indel_linked([9, 0], [10, 10]) and not indel_linked([5, 4], [10, 10]) and not indel_linked([9, 0], [18, 1])
        assert indel_row('c', 10, 'D', 'ACG', '', [0, 6], [7, 6], 4, 3, 'g1') == 'c\t10\t.\tACG\tA\t.\tPASS\tGENE=g1;BS=3;HAP;INDEL\tGT:PS:AD:HC\t0|1:4:7,6:7,0,0,6\n'
        assert indel_row('c', 10, 'I', 'A', 'TT', [6, 0], [6, 7], 4, 3, 'g1').split('\t')[3:5] == ['A', 'ATT'] and '\t1|0:4:7,6:0,6,7,0\n' in indel_row('c', 10, 'I', 'A', 'TT', [6, 0], [6, 7], 4, 3, 'g1')
        assert hap_seq(['acgtacgt', 'ttaa'], [(10, 18), (20, 24)], [(11, 'T', 0)], 0, '+', [(12, 'D', 2, '', 0), (16, 'I', 2, 'GG', 0), (17, 'D', 5, '', 0), (22, 'I', 1, 'C', 1), (20, 'I', 1, 'C', 0)]) == 'ATACGGGAA'          # the deletion at 17 runs into the second exon
        assert hap_seq(['acgtacgt', 'ttaa'], [(10, 18), (20, 24)], [], 1, '+', [(12, 'D', 2, '', 0), (22, 'I', 1, 'C', 1)]) == 'ACGTACGTTTCAA'
        print('hap_phase selftest ok'); return
    if sys.argv[1] == 'sitecheck': return sitecheck(*sys.argv[2:5])
    if sys.argv[1] == 'report': report(*sys.argv[2:8])
    elif sys.argv[1] == 'collect': collect(*sys.argv[2:6])
    else: judge(*sys.argv[2:5])


if __name__ == '__main__': main()
