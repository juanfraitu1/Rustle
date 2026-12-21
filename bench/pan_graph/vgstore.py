#!/usr/bin/env python3
"""vgstore: one variation graph per question that every module reads, with the provenance of every base.

Every sequence added to the store is a path named `GROUP#NAME` (PanSN-like). GROUP says where the sequence comes from:
REF (the reference genome), HAP1 / HAP2 (haplotypes), INJ (a sequence injected to test a call), TX (transcripts), J
(junction ties, see below; never counted as provenance). The store keeps, per node, the set of paths through it
(DIR/nodes.tsv), so any module can ask: which bases of a read are carried by REF, by one injected path only, by one
haplotype only? Errors are never in the graph: they stay in the read alignments.

    vgstore.py build DIR GROUP=FASTA [GROUP=FASTA ...] [--junctions TSV] [--threads N]  -> DIR/graph.gfa, DIR/nodes.tsv
    vgstore.py align DIR READS.fa [--threads N]                                         -> DIR/reads.gaf (GraphAligner)
    vgstore.py private DIR [GAF]                                                        -> per read: aligned bp, bp only INJ / only REF carry
    vgstore.py family DIR COPIES.tsv FAMILY GENOME.fa [--vcf HAP.vcf] [--gtf ASM.gtf] [--threads N]
                                                                                         -> a family's copies (REF) + haplotypes (HAP1 / HAP2) + transcripts (TX)
    vgstore.py sites DIR                                                                 -> DIR/sites.tsv: every bubble PSV / ALLELE / MIXED
    vgstore.py --selftest

--junctions TSV (path name, intron start0, intron end, per line): every intron becomes an edge of the graph through a
short path `J#name:k` (20 bases before + 20 after it, tied exactly), as psv_colors.write_whole does (row 2266), so a
spliced read can be aligned with GraphAligner, which does not splice.
Graph = minimap2 -x asm20 all against all, best record per ordered pair, seqwish (psv_colors.build).
family: the copies of one family of the families stage (PREFIX.fam.copies.tsv, locus_start..locus_end, forward strand)
as `REF#chrom:start0-end`; with --vcf (the haplotypes stage's PREFIX.hap.vcf: phased substitutions) each copy holding a
phased site also gets `HAP1#` / `HAP2#` paths, tied to its REF path base for base (no aligner), so O2's haplotypes sit
on O1's family graph. shortcut: alleles of different phase sets (PS) of one copy are joined as if phased together; a
bubble's own alleles are right, linkage across phase sets is not; split paths by PS if a module ever reads that linkage.
--gtf: every transcript lying inside a copy's locus is a path `TX#transcript_id` (its exons on the genome's + strand,
joined), each exon tied exactly to the copy's REF path, so junctions are edges (a spliced variation graph) and a
transcript's nodes say which copy, PSVs and haplotype alleles it carries.
sites: a bubble is PSV when REF paths take different alleles, ALLELE when only a copy's HAP paths differ from it, MIXED both."""
import sys, os, re, collections, subprocess, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import psv_colors

JF = 20

def read_fa(p):
    out, n = {}, None
    for l in open(p):
        if l[0] == '>': n = l[1:].split()[0]; out[n] = []
        else: out[n].append(l.strip())
    return {k: ''.join(v).upper() for k, v in out.items()}

def build(d, groups, junctions=None, threads='8', extra=None, ties=None):
    """groups [(GROUP, FASTA)] -> DIR/graph.gfa + DIR/nodes.tsv; a sequence keeps its name behind `GROUP#`. extra
    {name: sequence} + ties [PAF lines] = sequences joined only by the given exact records (not aligned all against all)"""
    os.makedirs(d, exist_ok=True); seqs = {}
    for g, fa in groups:
        for n, s in read_fa(fa).items(): seqs[f'{g}#{n}'] = s
    with open(f'{d}/seqs.fa', 'w') as w: w.write(''.join(f'>{n}\n{s}\n' for n, s in seqs.items()))
    ties, extra = list(ties or []), dict(extra or {})
    if junctions:
        k = collections.Counter()
        for l in open(junctions):
            p, x, y = l.split('\t')[:3]; x, y = int(x), int(y); s = seqs.get(p)
            if s is None or not 0 < x < y < len(s): continue
            lf, rt = s[max(0, x - JF):x], s[y:y + JF]; n = f'J#{p.split("#", 1)[1]}:{k[p]}'; k[p] += 1; T = len(lf) + len(rt); extra[n] = lf + rt
            ties.append(f'{n}\t{T}\t0\t{len(lf)}\t+\t{p}\t{len(s)}\t{x - len(lf)}\t{x}\t{len(lf)}\t{len(lf)}\t60\tcg:Z:{len(lf)}=')
            ties.append(f'{n}\t{T}\t{len(lf)}\t{T}\t+\t{p}\t{len(s)}\t{y}\t{y + len(rt)}\t{len(rt)}\t{len(rt)}\t60\tcg:Z:{len(rt)}=')
    with open(f'{d}/all.fa', 'w') as w: w.write(''.join(f'>{n}\n{s}\n' for n, s in list(seqs.items()) + list(extra.items())))
    g = psv_colors.build(f'{d}/seqs.fa', d, threads, tie=(f'{d}/all.fa', ties))
    seq, P = psv_colors.gfa(g); on = collections.defaultdict(set)
    for p, w in P.items():
        if not p.startswith('J#'):
            for n, _ in w: on[n].add(p)
    with open(f'{d}/nodes.tsv', 'w') as w:
        for n in seq: w.write(f'{n}\t{len(seq[n])}\t{",".join(sorted(on[n]))}\n')
    return g

def nodes(d):                                                   # -> {node: (length, frozenset of paths)}
    return {f[0]: (int(f[1]), frozenset(f[2].split(',')) if f[2] else frozenset()) for f in (l.rstrip('\n').split('\t') for l in open(f'{d}/nodes.tsv'))}

def align(d, reads, threads='8'):
    return psv_colors.align(f'{d}/graph.gfa', reads, f'{d}/reads.gaf', threads)

def best_records(gaf):                                          # -> {read: (path string, path length, path start, path end, read length)} by most matches
    best = {}
    for l in open(gaf):
        f = l.split('\t')
        if l[0] == '@' or f[5] == '*': continue
        if f[0] not in best or int(f[9]) > best[f[0]][0]: best[f[0]] = (int(f[9]), f[5], int(f[6]), int(f[7]), int(f[8]), int(f[1]))
    return {q: v[1:] for q, v in best.items()}

def covered(path, pstart, pend, N):
    """-> [(node, bases of it inside the alignment)] walking the GAF path; shortcut: counts node bases between the path
    start and end, not matched bases (a deletion in the read counts as covered); fine for provenance, not for identity"""
    out, t = [], 0
    for o, n in re.findall(r'([<>])([^<>]+)', path):
        L = N[n][0]; a, b = max(t, pstart), min(t + L, pend)
        if b > a: out.append((n, b - a))
        t += L
    return out

def provenance(d, gaf=None):
    """-> {read: {'aligned': bp, 'ref': bp on nodes a REF path carries, 'inj': {INJ path: bp only INJ paths carry, by the
    one INJ path with most of them}, 'inj_only': bp on nodes no REF path carries}}"""
    N = nodes(d); out = {}
    for q, (path, plen, ps, pe, qlen) in best_records(gaf or f'{d}/reads.gaf').items():
        c = covered(path, ps, pe, N); r = {'aligned': sum(b for _, b in c), 'ref': 0, 'inj_only': 0, 'inj': collections.Counter(), 'qlen': qlen}
        for n, b in c:
            ps_ = N[n][1]
            if any(p.startswith('REF#') for p in ps_): r['ref'] += b
            elif ps_ and all(p.startswith('INJ#') for p in ps_):
                r['inj_only'] += b
                for p in ps_: r['inj'][p] += b
        out[q] = r
    return out

def path_private_mask(d, path):
    """-> list of booleans along PATH: True where the base sits on a node no REF path carries (the injected sequence's own
    part); lets a linear alignment to the same sequence use the graph's provenance"""
    N = nodes(d); _, P = psv_colors.gfa(f'{d}/graph.gfa'); m = []
    w = P[path]
    for n, _ in w: m.extend([not any(p.startswith('REF#') for p in N[n][1])] * N[n][0])
    return m

def vcf_index(vcf):                                            # -> {chrom: sorted [(pos0, ref, alt, (gt1, gt2))]} of phased substitutions
    by = collections.defaultdict(list)
    for l in open(vcf):
        if l[0] == '#': continue
        f = l.split('\t', 10)
        if len(f[3]) != 1 or len(f[4]) != 1 or '|' not in f[9].split(':')[0]: continue
        by[f[0]].append((int(f[1]) - 1, f[3], f[4], tuple(f[9].split(':')[0].split('|'))))
    for v in by.values(): v.sort()
    return by

def hap_locus(name, c, strand, a, b, seq, V):
    """a locus (contig c, a..b, sequence on its strand) -> ({HAP1#name, HAP2#name: sequence}, exact PAF ties to path
    `name`, phased hets); nothing when the locus holds no phased site"""
    import bisect
    v = V.get(c, []); hits = v[bisect.bisect_left(v, (a,)):bisect.bisect_left(v, (b,))]
    if not hits: return {}, [], 0
    L = len(seq); extra, ties = {}, []
    loc = (lambda pos: pos - a) if strand != '-' else (lambda pos: b - 1 - pos)
    comp = (lambda x: x) if strand != '-' else (lambda x: x.translate(psv_colors.COMP))
    for h in (0, 1):
        q = list(seq); diff = []
        for pos, ref, alt, g in hits:
            i = loc(pos)
            if q[i] != comp(ref): sys.exit(f'vgstore: VCF REF {ref} at {c}:{pos + 1} is not the genome base')
            if g[h] == '1': q[i] = comp(alt); diff.append(i)
        n = f'HAP{h + 1}#{name}'; extra[n] = ''.join(q); cg, t = [], 0
        for x in sorted(diff): cg += ([f'{x - t}='] if x > t else []) + ['1X']; t = x + 1
        if t < L: cg.append(f'{L - t}=')
        ties.append(f'{n}\t{L}\t0\t{L}\t+\t{name}\t{L}\t0\t{L}\t{L - len(diff)}\t{L}\t60\tcg:Z:{"".join(cg)}')
    return extra, ties, sum(g[0] != g[1] for *_, g in hits)

def hap_paths(seqs, vcf):
    """{REF#chrom:s-e: sequence (+ strand)} + phased VCF -> extra {HAP1#.., HAP2#..}, exact PAF ties, phased hets per REF path"""
    V = vcf_index(vcf); extra, ties, nhet = {}, [], {}
    for p, s in seqs.items():
        c, r = p.split('#', 1)[1].rsplit(':', 1); a, b = map(int, r.split('-'))
        e, t, n = hap_locus(p, c, '+', a, b, s, V)
        if e: extra.update({k.replace('#REF#', '#'): x for k, x in e.items()}); ties += [l.replace('#REF#', '#', 1) for l in t]; nhet[p] = n
    return extra, ties, nhet

def tx_paths(seqs, gtf):
    """{REF#chrom:s-e: sequence} + GTF -> extra {TX#id: joined exons, + strand}, exact PAF ties exon -> REF path"""
    ex = collections.defaultdict(list)
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon': ex[(f[0], f[8].split('transcript_id "')[1].split('"')[0])].append((int(f[3]) - 1, int(f[4])))
    extra, ties = {}, []
    loci = [(p, *p.split('#', 1)[1].rsplit(':', 1)) for p in seqs]
    for (c, t), v in ex.items():
        v.sort()
        for p, pc, r in loci:
            a, b = map(int, r.split('-'))
            if pc != c or v[0][0] < a or v[-1][1] > b: continue
            s = seqs[p]; T = sum(y - x for x, y in v); n = f'TX#{t}'; extra[n] = ''.join(s[x - a:y - a] for x, y in v); q = 0
            for x, y in v:
                ties.append(f'{n}\t{T}\t{q}\t{q + y - x}\t+\t{p}\t{len(s)}\t{x - a}\t{y - a}\t{y - x}\t{y - x}\t60\tcg:Z:{y - x}='); q += y - x
            break
    return extra, ties

def family(d, copies, fam, genome, vcf=None, threads='8', gtf=None):
    import pysam
    F = pysam.FastaFile(genome); seqs = {}
    with open(copies) as C:
        h = next(C).rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
        for l in C:
            f = l.rstrip('\n').split('\t')
            if f[ix['family_id']] != fam: continue
            c, a, b = f[ix['chrom']], int(f[ix['locus_start']]) - 1, int(f[ix['locus_end']])
            seqs[f'REF#{c}:{a}-{b}'] = F.fetch(c, a, b).upper()
    if len(seqs) < 2: sys.exit(f'vgstore: family {fam} has {len(seqs)} copies in {copies}')
    os.makedirs(d, exist_ok=True)
    with open(f'{d}/ref.fa', 'w') as w: w.write(''.join(f'>{n.split("#", 1)[1]}\n{s}\n' for n, s in seqs.items()))
    extra, ties, nhet = hap_paths(seqs, vcf) if vcf else ({}, [], {})
    if gtf: e2, t2 = tx_paths(seqs, gtf); extra.update(e2); ties += t2
    build(d, [('REF', f'{d}/ref.fa')], None, threads, extra, ties)
    S = sites(d)
    got = collections.Counter(c for _, _, k, _, hc in S if k in ('ALLELE', 'MIXED') for c in hc)
    with open(f'{d}/roundtrip.tsv', 'w') as w:
        for p in seqs: w.write(f'{p}\t{nhet.get(p, 0)}\t{got.get(p, 0)}\n')
    print(f'{fam}: {len(seqs)} copies, {sum(k.startswith("HAP") for k in extra)} haplotype paths, {sum(k.startswith("TX#") for k in extra)} transcript paths, sites ' + ' '.join(f'{k} {n}' for k, n in sorted(collections.Counter(x[2] for x in S).items()))
          + f'; phased hets {sum(nhet.values())}, haplotype bubbles found {sum(got.values())}')

def sites(d, gfa=None, refs=None, name='sites.tsv'):
    """-> [(left, right, class, REF alleles, REF paths whose haplotypes differ there)] and DIR/sites.tsv.
    PSV: bubbles where REF paths take different allele nodes (psv_colors.site_colors on the REF paths). ALLELE: every
    base where a copy's HAP path is on another node than the copy (same coordinates by construction, so read position
    by position: folded repeats and bubbles next to a PSV are kept). MIXED: an ALLELE base whose REF node is a PSV allele
    or whose HAP node another REF path carries (the haplotype takes another copy's base)."""
    seq, P = psv_colors.gfa(gfa or f'{d}/graph.gfa'); P = {k: v for k, v in P.items() if not k.startswith('J#')}
    R = {k: v for k, v in P.items() if (k in refs if refs is not None else k.startswith('REF#'))}; out = []; psv_nodes = set()
    key = lambda r: r.split('#', 1)[1] if r.startswith('REF#') else r
    for (a, b), pb in psv_colors.site_colors(seq, R, unfolded=True).items():
        al = {p: next(iter(c)) for p, c in pb.items() if len(c) == 1}
        if len(set(al.values())) > 1: psv_nodes |= {x[0] for x in al.values()}; out.append([a, b, 'PSV', len(set(al.values())), set()])
    on = collections.defaultdict(set)
    for p, w in R.items():
        for n, _ in w: on[n].add(p)
    def offs(w): return [n for n, _ in w for _ in range(len(seq[n]))]
    def spell(w): return ''.join(seq[n] if o == '+' else seq[n].translate(psv_colors.COMP)[::-1] for n, o in w)
    for r, w in R.items():
        o = offs(w); rs = spell(w)
        for h in ('HAP1', 'HAP2'):
            hp = P.get(f'{h}#{key(r)}')
            if hp is None: continue
            hs = spell(hp)
            for i, (x, y) in enumerate(zip(o, offs(hp))):
                if x == y or rs[i] == hs[i]: continue          # a node of several bases differs only at its changed base
                mixed = x in psv_nodes or bool(on.get(y, set()) - {r})
                out.append([(x, i), (y, h), 'MIXED' if mixed else 'ALLELE', 1, {r}])
    # one row per (copy, position): HAP1 and HAP2 differing at the same base are one site
    seen, rows = {}, []
    for a, b, k, n, het in out:
        if k == 'PSV': rows.append((a, b, k, n, sorted(het))); continue
        key = (next(iter(het)), a[1])
        if key in seen: continue
        seen[key] = 1; rows.append(((a[0], '+'), (str(a[1]), '+'), k, n, sorted(het)))
    with open(f'{d}/{name}', 'w') as w:
        for a, b, k, n, het in rows: w.write(f'{a[0]}{a[1]}\t{b[0]}{b[1]}\t{k}\t{n}\t{",".join(het) or "."}\n')
    return rows

def selftest():
    import random
    random.seed(7); R = ''.join(random.choice('ACGT') for _ in range(3000)); ins = ''.join(random.choice('ACGT') for _ in range(150))
    I = R[:1500] + ins + R[1500:2500] + R[2500:2600].replace('A', 'C') + R[2600:]
    with tempfile.TemporaryDirectory() as t:
        open(f'{t}/r.fa', 'w').write(f'>c1\n{R}\n'); open(f'{t}/i.fa', 'w').write(f'>u1\n{I}\n')
        build(f'{t}/g', [('REF', f'{t}/r.fa'), ('INJ', f'{t}/i.fa')], threads='2')
        N = nodes(f'{t}/g'); priv = sum(L for L, ps in N.values() if ps == {'INJ#u1'}); shared = sum(L for L, ps in N.values() if ps == {'INJ#u1', 'REF#c1'})
        seq, P = psv_colors.gfa(f'{t}/g/graph.gfa')
        spell = lambda w: ''.join(seq[n] if o == '+' else seq[n].translate(psv_colors.COMP)[::-1] for n, o in w)
        assert spell(P['REF#c1']) == R and spell(P['INJ#u1']) == I, 'paths must spell their input'
        m = path_private_mask(f'{t}/g', 'INJ#u1'); assert len(m) == len(I) and sum(m) == priv
        assert 150 <= priv <= 150 + 30, priv                     # the insertion + the A->C changes of the 100 bases
        assert shared >= len(R) - 200, shared
        # family + haplotypes: two copies differing at one base (PSV); copy 1 heterozygous at another base (ALLELE)
        C2 = R[:700] + ('A' if R[700] != 'A' else 'C') + R[701:]
        open(f'{t}/g.fa', 'w').write(f'>c1\n{R}\n>c2\n{C2}\n')
        pysam_ok = True
        try: import pysam; pysam.faidx(f'{t}/g.fa')
        except ImportError: pysam_ok = False
        if pysam_ok:
            open(f'{t}/copies.tsv', 'w').write('family_id\tchrom\tlocus_start\tlocus_end\nF\tc1\t1\t3000\nF\tc2\t1\t3000\n')
            alt = 'G' if R[1999] != 'G' else 'T'
            open(f'{t}/h.vcf', 'w').write(f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\nc1\t2000\t.\t{R[1999]}\t{alt}\t.\tPASS\t.\tGT:PS\t0|1:2000\n')
            open(f'{t}/a.gtf', 'w').write('c1\tx\texon\t101\t600\t.\t+\t.\ttranscript_id "t1";\nc1\tx\texon\t1201\t1800\t.\t+\t.\ttranscript_id "t1";\n')
            family(f'{t}/f', f'{t}/copies.tsv', 'F', f'{t}/g.fa', f'{t}/h.vcf', '2', f'{t}/a.gtf')
            sq, PP = psv_colors.gfa(f'{t}/f/graph.gfa')
            assert ''.join(sq[n] for n, o in PP['TX#t1']) == R[100:600] + R[1200:1800], 'transcript path must spell its exons'
            assert not {n for n, _ in PP['TX#t1']} - {n for n, _ in PP['REF#c1:0-3000']}, 'transcript nodes must be the copy\'s'
            assert open(f'{t}/f/nodes.tsv').read().count('TX#t1') >= 2
            k = collections.Counter(x[2] for x in sites(f'{t}/f'))
            assert k == {'PSV': 1, 'ALLELE': 1}, k
            assert open(f'{t}/f/roundtrip.tsv').read().split('\n')[0].split('\t')[1:] == ['1', '1']
    print(f'vgstore selftest ok (private {priv}, shared {shared}{", family PSV 1 ALLELE 1" if pysam_ok else ", family part skipped: no pysam"})')

def main(a):
    if not a or a[0] == '--selftest': return selftest()
    th = '8'
    if '--threads' in a: i = a.index('--threads'); th = a[i + 1]; del a[i:i + 2]
    if a[0] == 'build':
        j = None
        if '--junctions' in a: i = a.index('--junctions'); j = a[i + 1]; del a[i:i + 2]
        build(a[1], [tuple(x.split('=', 1)) for x in a[2:]], j, th)
    elif a[0] == 'align': align(a[1], a[2], th)
    elif a[0] == 'family':
        v = t = None
        if '--vcf' in a: i = a.index('--vcf'); v = a[i + 1]; del a[i:i + 2]
        if '--gtf' in a: i = a.index('--gtf'); t = a[i + 1]; del a[i:i + 2]
        family(a[1], a[2], a[3], a[4], v, th, t)
    elif a[0] == 'sites': print(collections.Counter(x[2] for x in sites(a[1])))
    elif a[0] == 'private':
        for q, r in provenance(a[1], a[2] if len(a) > 2 else None).items():
            top = r['inj'].most_common(1)
            print(f"{q}\t{r['qlen']}\t{r['aligned']}\t{r['ref']}\t{r['inj_only']}\t{top[0][0] if top else '.'}\t{top[0][1] if top else 0}")
    else: sys.exit(__doc__)

if __name__ == '__main__':
    main(sys.argv[1:])
