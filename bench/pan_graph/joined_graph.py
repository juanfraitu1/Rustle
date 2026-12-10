#!/usr/bin/env python3
"""Row 2226: one variation graph per gene family, from which both tiers are read.

    joined_graph.py build GENOME.fa PROT.gtf PF.all.tsv PF.faa PF.sw.tsv STAGE.copies.tsv OUT_DIR JOBS [--max 80]
    joined_graph.py tiers OUT_DIR CUT|auto OUT_PREFIX
    joined_graph.py --selftest             (minimap2, seqwish, samtools, vg on PATH; python with parasail)

Members of a gene family = the stage's copies (loci of a multi-copy family) and the protein units outside any stage
locus, joined as bench/denovo_eval/protein_tier.py joins them (one stage family or one protein family). Per family of
2 to --max members, each member's locus (on its strand) is one path of ONE graph, built by seqwish from two kinds of
alignment:
  DNA      minimap2 asm20 between every two loci (what builds the family graphs now): recent copies align whole
  protein  for every two members whose proteins pass the family rule (identity >= 50 %, cover >= 0.35), their exact
           alignment under BLOSUM62 (gap 11 / 1), written codon by codon as alignments of the coding bases at their
           place in the two loci: old relatives that do not align as DNA are tied at their aligned codons
seqwish merges only identical bases, so an aligned codon that differs stays a bubble; OUT_DIR/FAMILY/links.tsv gives each
protein link (members, aligned residues, identity, BLOSUM62 score, identical bases tied).
Writes OUT_DIR/FAMILY/{loci.fa,loci.paf,graph.gfa,members.tsv,links.tsv,pairs.tsv} and OUT_DIR/families.tsv.
pairs.tsv, per two members, read from graph.gfa alone: bases on nodes both paths visit, and that over the shorter path.
tiers: from the graphs alone. Gene family = members tied by >= 30 shared bases (components). Multi-copy family =
members tied by a shared share >= CUT (components; JG_MEASURE=dna: the share is the matching bases of the DNA alignments alone over the shorter locus,
the codon links left out: Amendment 1; JG_MEASURE=exon: the members' EXONIC bases those DNA alignments tie, times the
alignment's identity, over the shorter member's exonic length: Amendment 2); `auto` takes the cut that agrees best with the stage's families
(Youden) and prints it. Writes OUT_PREFIX.{gene,multi}.copies.tsv in the format pairscore.py reads, and the agreement
of the multi-copy pairs with the stage's pairs.
shortcut: a protein unit whose coding sequence leaves its member's locus or strand gets no protein link (counted)."""
import sys, os, re, collections, itertools, subprocess
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gene_graph
from gene_graph import sh, COMP


def comps(keys):
    p = {}
    def f(x):
        p.setdefault(x, x)
        while p[x] != x: p[x] = p[p[x]]; x = p[x]
        return x
    for i, ks in enumerate(keys):
        for k in ks: p[f(('r', i))] = f(k)
    return [f(('r', i)) for i in range(len(keys))]


def runs(pairs):                                                # [(a, b)] sorted -> maximal runs where both step by one: (a, b, n)
    out = []
    for a, b in pairs:
        if out and out[-1][0] + out[-1][2] == a and out[-1][1] + out[-1][2] == b: out[-1][2] += 1
        else: out.append([a, b, 1])
    return out


def codon_pairs(sa, sb, ca, cb):
    """two proteins and their coding bases' places in their loci -> (aligned residues, identical, score, base pairs)"""
    import parasail
    r = parasail.sw_trace_striped_sat(sa, sb, 11, 1, parasail.blosum62); tq, tr = r.traceback.query, r.traceback.ref
    i = r.end_query + 1 - sum(c != '-' for c in tq); j = r.end_ref + 1 - sum(c != '-' for c in tr); n = same = 0; P = []
    for x, y in zip(tq, tr):
        if x != '-' and y != '-':
            n += 1; same += x == y
            if 3 * i + 2 < len(ca) and 3 * j + 2 < len(cb): P += [(ca[3 * i + k], cb[3 * j + k]) for k in range(3)]
        i += x != '-'; j += y != '-'
    return n, same, r.score, P


def shared(gfa):                                                # -> {path: length}, {(a, b): bases on nodes both visit}
    S, P = {}, {}
    for l in open(gfa):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'S': S[f[1]] = len(f[2])
        elif f[0] == 'P': P[f[1]] = [x[:-1] for x in f[2].split(',')]
    L = {p: sum(S[x] for x in v) for p, v in P.items()}; N = {p: set(v) for p, v in P.items()}
    return L, {(a, b): sum(S[x] for x in N[a] & N[b]) for a, b in itertools.combinations(sorted(P), 2)}


def dna_matches(paf):                                          # the DNA links alone: matching bases of minimap2's lines per two members
    D = collections.Counter()
    for l in open(paf):
        if 'tp:A:' in l: f = l.split('\t'); D[tuple(sorted((f[0], f[5])))] += int(f[9])
    return D


def ovl(a, b, iv): return sum(max(0, min(b, e) - max(a, s)) for s, e in iv)


def exon_matches(paf, ex):                                      # Amendment 2: exonic bases the DNA links tie, times the alignment's identity
    D = collections.Counter()                                   # ex: member -> exons on its locus (local, sorted)
    for l in open(paf):
        if 'tp:A:' not in l: continue
        f = l.rstrip('\n').split('\t'); q, t = f[0], f[5]
        if f[4] != '+' or q == t: continue
        de = next((float(x[5:]) for x in f[12:] if x.startswith('de:f:')), 0.0); cg = next(x[5:] for x in f[12:] if x.startswith('cg:Z:')); qp, tp, n = int(f[2]), int(f[7]), 0
        for k, op in re.findall(r'(\d+)([MIDN=X])', cg):
            k = int(k)
            if op in 'M=X':
                for s0, e0 in ex[q]:                             # the block's part inside an exon of the query, carried to the target
                    a, b = max(qp, s0), min(qp + k, e0)
                    if a < b: n += ovl(a - qp + tp, b - qp + tp, ex[t])
                qp += k; tp += k
            elif op == 'I': qp += k
            else: tp += k
        D[tuple(sorted((q, t)))] += n * (1 - de)
    return D


_G = {}
def one(job):
    fam, mem = job; out = os.path.join(_G['out'], fam); os.makedirs(out, exist_ok=True); p = lambda x: os.path.join(out, x)
    if os.path.exists(p('pairs.tsv')): return fam, len(mem), 'kept'
    seq = {}
    for m, (c, a, b, st, _, _, _) in mem.items():
        s = ''.join(sh(['samtools', 'faidx', _G['genome'], f'{c}:{a + 1}-{b}']).split('\n')[1:]).upper(); seq[m] = s if st == '+' else s.translate(COMP)[::-1]
    for m in mem: open(p(m + '.fa'), 'w').write(f'>{m}\n{seq[m]}\n')
    with open(p('loci.fa'), 'w') as f: f.writelines(f'>{m}\n{seq[m]}\n' for m in mem)
    cds = {}; lost = 0                                          # member -> (protein, places of its coding bases in the locus)
    for m, (c, a, b, st, t, _, _) in mem.items():
        if not t or t not in _G['cds']: continue
        cc, cst, iv = _G['cds'][t]; g = [x for s, e in sorted(iv) for x in range(s, e)]
        if cc != c or cst != st or not g or min(g) < a or max(g) >= b: lost += 1; continue
        if st == '-': g.reverse()
        cds[m] = (_G['seq'][t], [x - a if st == '+' else b - 1 - x for x in g])
    with open(p('loci.paf'), 'w') as f, open(p('links.tsv'), 'w') as lk:
        lk.write('member_a\tmember_b\taligned_residues\tidentity\tblosum62_score\tbases_tied\n'); ms = list(mem)
        big = len(ms) > 80                                      # Amendment 1: one all-against-all run (every hit kept) instead of a run per pair
        if big: f.writelines(l + '\n' for l in sh(['minimap2', '-c', '-x', 'asm20', '-X', '-N', '1000', '-p', '0.5', '-t', '8', p('loci.fa'), p('loci.fa')]).splitlines() if l.split('\t')[4] == '+')
        for i, x in enumerate(ms):
            for y in ms[i + 1:]:
                if not big: f.write(sh(['minimap2', '-c', '-x', 'asm20', '--secondary=no', p(x + '.fa'), p(y + '.fa')]))
                if x in cds and y in cds and (mem[x][4], mem[y][4]) in _G['rule']:
                    n, same, sc, P = codon_pairs(cds[y][0], cds[x][0], cds[y][1], cds[x][1]); tied = 0
                    for qa, ta, k in runs(sorted(P)):           # query = y, target = x, as minimap2's lines above
                        f.write(f'{y}\t{len(seq[y])}\t{qa}\t{qa + k}\t+\t{x}\t{len(seq[x])}\t{ta}\t{ta + k}\t{k}\t{k}\t60\tcg:Z:{k}M\n')
                        tied += sum(seq[y][qa + d] == seq[x][ta + d] for d in range(k))
                    lk.write(f'{x}\t{y}\t{n}\t{same / max(1, n):.4f}\t{sc}\t{tied}\n')
    for m in mem: os.remove(p(m + '.fa'))
    sh(['seqwish', '-s', p('loci.fa'), '-p', p('loci.paf'), '-g', p('graph.gfa')]); sh(['vg', 'convert', '-g', p('graph.gfa'), '-p'], p('graph.pg')); os.remove(p('graph.pg'))
    with open(p('members.tsv'), 'w') as f:
        f.write('member\tchrom\tstart0\tend\tstrand\tprotein_transcript\tstage_family\texons\n'); f.writelines('\t'.join(map(str, (m,) + v)) + '\n' for m, v in mem.items())
    L, SH = shared(p('graph.gfa')); assert set(L) == set(mem), fam
    with open(p('pairs.tsv.tmp'), 'w') as f:
        f.write('member_a\tmember_b\tshared_bases\tshare\tstage_same\n')
        for (a, b), n in SH.items(): f.write(f"{a}\t{b}\t{n}\t{n / min(L[a], L[b]):.4f}\t{int(bool(mem[a][5]) and mem[a][5] == mem[b][5])}\n")
    os.replace(p('pairs.tsv.tmp'), p('pairs.tsv'))
    return fam, len(mem), f'ok, coding sequences outside their locus {lost}'


def build(a):
    import multiprocessing
    genome, pg, tab, faa, sw, stage, out, jobs = a[:8]; cap = int(dict(zip(a[8::2], a[9::2])).get('--max', 80)); os.makedirs(out, exist_ok=True)
    L = list(open(stage)); h = {k: i for i, k in enumerate(L[0].rstrip('\n').split('\t'))}; S = [l.rstrip('\n').split('\t') for l in L[1:]]
    key = lambda s: f"{s[h['family_id']]}|{s[h['chrom']]}:{int(s[h['locus_start']]) + 1}-{s[h['locus_end']]}"
    U = [l.rstrip('\n').split('\t') for l in list(open(tab))[1:]]; onlocus = {key(s) for s in S}; span = {}; cds = {}; exons = collections.defaultdict(list)
    for l in open(pg):
        f = l.split('\t')
        if len(f) > 8 and f[2] in ('exon', 'CDS'):
            t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); s, e = int(f[3]) - 1, int(f[4])
            if f[2] == 'exon': c, st, lo, hi = span.get(t, (f[0], f[6], s, e)); span[t] = (c, st, min(lo, s), max(hi, e)); exons[t].append((s, e))
            else: cds.setdefault(t, (f[0], f[6], []))[2].append((s, e))
    mem, keys, prot = [], [], {}                               # members: stage copies first, then units outside any stage locus
    for u in U:
        if u[0] in onlocus: prot.setdefault(u[0], (u[2], u[1]))
    for s in S:
        t, pf = prot.get(key(s), ('', None)); mem.append((key(s).replace('|', '_').replace(':', '_'), (s[h['chrom']], int(s[h['locus_start']]), int(s[h['locus_end']]), s[h['strand']], t, s[h['family_id']], s[h['exons']])))
        keys.append([('S', s[h['family_id']])] + ([('P', pf)] if pf else []))
    for u in U:
        if u[0] not in onlocus and u[2] in span:
            c, st, lo, hi = span[u[2]]; mem.append((u[0].replace('|', '_').replace(':', '_'), (c, lo, hi, st, u[2], '', ','.join(f'{x}-{y}' for x, y in sorted(exons[u[2]]))))); keys.append([('P', u[1])])
    seq, k = collections.defaultdict(str), None
    for l in open(faa):
        if l[0] == '>': k = l[1:].strip()
        else: seq[k] += l.strip().replace('.', 'X').replace('*', 'X')
    rule = set()
    for l in open(sw):
        q, s2, pid, n, ql, sl = l.split('\t')
        if float(pid) >= 50 and int(n) >= 0.35 * max(int(ql), int(sl)): rule.add((q, s2)); rule.add((s2, q))
    fam = collections.defaultdict(dict)
    for c, (m, v) in zip(comps(keys), mem): fam[c][m] = v
    jobsl = [(f'J{i}', v) for i, (_, v) in enumerate(sorted(fam.items(), key=lambda kv: sorted(kv[1])[0])) if 2 <= len(v) <= cap]
    big = sum(len(v) > cap for v in fam.values()); _G.update(out=out, genome=genome, cds=cds, seq=seq, rule=rule)
    jobsl.sort(key=lambda j: -len(j[1]))
    with multiprocessing.Pool(int(jobs)) as pool, open(os.path.join(out, 'families.tsv'), 'w') as f:
        f.write('family\tmembers\tstate\n')
        for r in pool.imap_unordered(one, jobsl, chunksize=1): f.write('\t'.join(map(str, r)) + '\n'); f.flush()
    print(f'build: members {len(mem)}, gene families of 2 to {cap} members {len(jobsl)}, over {cap} (no graph) {big}')


def label(a):
    """label OUT_DIR: both tiers on each graph. graph.tiers.gfa names a path MULTI-COPY-FAMILY#member (gene#member outside any);
    OUT_DIR/tiers.tsv counts the bases members share inside a multi-copy family (DNA level) and only across (protein level)."""
    out = a[0]; rows = []
    for fam in sorted(os.listdir(out)):
        g = os.path.join(out, fam, 'graph.gfa')
        if not os.path.exists(g): continue
        tier = {c[0]: c[6] or 'gene' for c in (l.rstrip('\n').split('\t') for l in list(open(os.path.join(out, fam, 'members.tsv')))[1:])}
        S = {}; V = collections.defaultdict(list)
        with open(g + '.tmp', 'w') as o:
            for l in open(g):
                f = l.rstrip('\n').split('\t')
                if f[0] == 'S': S[f[1]] = len(f[2])
                elif f[0] == 'P':
                    for x in {x[:-1] for x in f[2].split(',')}: V[x].append(tier[f[1]])
                    f[1] = f'{tier[f[1]]}#{f[1]}'; l = '\t'.join(f) + '\n'
                o.write(l)
        os.replace(g + '.tmp', os.path.join(out, fam, 'graph.tiers.gfa'))
        n = collections.Counter(tier.values()); multi = {k: v for k, v in n.items() if k != 'gene' and v > 1}; b = collections.Counter()
        for x, ts in V.items():
            c = collections.Counter(ts); b['dna' if any(k != 'gene' and v > 1 for k, v in c.items()) else 'protein' if len(ts) > 1 else 'own'] += S[x]
        rows.append((fam, len(tier), len(multi), sum(multi.values()), b['dna'], b['protein'], b['own']))
    with open(os.path.join(out, 'tiers.tsv'), 'w') as o:
        o.write('gene_family\tmembers\tmulticopy_families_inside\tmembers_in_them\tbases_shared_in_a_multicopy_family\tbases_shared_only_across\tbases_of_one_member\n')
        for r in rows: o.write('\t'.join(map(str, r)) + '\n')
    k = lambda f: sum(1 for r in rows if f(r))
    print(f'label: gene families {len(rows)}; one multi-copy family and nothing else {k(lambda r: r[2] == 1 and r[3] == r[1])}; one multi-copy family plus older members {k(lambda r: r[2] == 1 and r[3] < r[1])}; '
          f'two or more multi-copy families joined {k(lambda r: r[2] > 1)}; no multi-copy family (protein level only) {k(lambda r: r[2] == 0)}')

def tiers(a):
    out, cut, pre = a; rows = []; M = {}; dna = os.environ.get('JG_MEASURE') == 'dna'; exon = os.environ.get('JG_MEASURE') == 'exon'
    for fam in sorted(os.listdir(out)):
        p = os.path.join(out, fam, 'pairs.tsv')
        if not os.path.exists(p): continue
        for l in list(open(os.path.join(out, fam, 'members.tsv')))[1:]: c = l.rstrip('\n').split('\t'); M[fam, c[0]] = c
        rows += [(fam,) + tuple(l.rstrip('\n').split('\t')) for l in list(open(p))[1:]]
        if exon:
            def loc(m):
                c = M[fam, m]; a, b = int(c[2]), int(c[3]); iv = [tuple(map(int, x.split('-'))) for x in c[7].split(',')]
                return sorted((max(0, s - a), min(b, e) - a) if c[4] == '+' else (b - min(b, e), b - max(a, s)) for s, e in iv if min(b, e) > max(a, s))
            ex = {m: loc(m) for f2, m in M if f2 == fam}; D = exon_matches(os.path.join(out, fam, 'loci.paf'), ex); ln = lambda m: max(1, sum(e - s for s, e in ex[m])); k0 = len(rows) - len(list(open(p))) + 1
            for i in range(k0, len(rows)): r = rows[i]; rows[i] = r[:4] + (f"{min(1.0, D[tuple(sorted((r[1], r[2])))] / min(ln(r[1]), ln(r[2]))):.4f}",) + r[5:]
        elif dna:                                               # share = DNA-aligned matching bases over the shorter locus
            D = dna_matches(os.path.join(out, fam, 'loci.paf')); ln = lambda m: int(M[fam, m][3]) - int(M[fam, m][2]); k0 = len(rows) - len(list(open(p))) + 1
            for i in range(k0, len(rows)): r = rows[i]; rows[i] = r[:4] + (f"{min(1.0, D[tuple(sorted((r[1], r[2])))] / min(ln(r[1]), ln(r[2]))):.4f}",) + r[5:]
    if cut == 'auto':                                           # the cut that agrees best with the stage's families
        pos = [float(r[4]) for r in rows if r[5] == '1']; neg = [float(r[4]) for r in rows if r[5] == '0']
        cut = max(sorted(set(pos + neg)), key=lambda t: sum(x >= t for x in pos) / max(1, len(pos)) - sum(x >= t for x in neg) / max(1, len(neg)))
    cut = float(cut)
    for name, test in (('gene', lambda r: int(r[3]) >= 30), ('multi', lambda r: float(r[4]) >= cut)):
        par = {k: k for k in M}
        def find(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for r in rows:
            if test(r): par[find((r[0], r[1]))] = find((r[0], r[2]))
        with open(f'{pre}.{name}.copies.tsv.tmp', 'w') as o:
            o.write('family_id\tchrom\tstrand\texons\n')
            for k, c in M.items(): r = find(k); o.write(f"{r[0]}.{r[1]}\t{c[1]}\t{c[4]}\t{c[7]}\n")
        os.replace(f'{pre}.{name}.copies.tsv.tmp', f'{pre}.{name}.copies.tsv')
        if name == 'multi':
            g = {(r[0], r[1], r[2]) for r in rows if find((r[0], r[1])) == find((r[0], r[2]))}; s = {(r[0], r[1], r[2]) for r in rows if r[5] == '1'}
            res = (cut, len(g), len(s), len(g & s)); print(f'multi-copy families at share >= {cut:g}: pairs {len(g)}, stage pairs {len(s)}, both {len(g & s)}; of the graph pairs in the stage {len(g & s) / max(1, len(g)):.3f}, of the stage pairs in the graph {len(g & s) / max(1, len(s)):.3f}')
        else:
            n = collections.Counter(find(k) for k in M); whole = sum(1 for f in {k[0] for k in M} if len({find(k) for k in M if k[0] == f}) == 1)
            c2 = lambda v: v * (v - 1) // 2; tot = sum(c2(v) for v in collections.Counter(k[0] for k in M).values()); tied = sum(c2(v) for v in n.values())
            print(f'gene families: graphs {len({k[0] for k in M})}, members {len(M)}, graphs in one piece {whole}; member pairs of one graph tied {tied} of {tot} = {tied / max(1, tot):.3f}')
    return res


def selftest():
    import random, tempfile
    random.seed(5); r = lambda n: ''.join(random.choice('ACGT') for _ in range(n)); AAc = dict(A='GCT', R='CGT', N='AAT', D='GAT', C='TGT', Q='CAA', E='GAA', G='GGT', H='CAT', I='ATT', L='CTT', K='AAA', M='ATG', F='TTT', P='CCT', S='TCT', T='ACT', W='TGG', Y='TAT', V='GTT')
    alt = dict(A='GCA', R='AGA', N='AAC', D='GAC', C='TGC', Q='CAG', E='GAG', G='GGA', H='CAC', I='ATA', L='TTA', K='AAG', M='ATG', F='TTC', P='CCA', S='AGC', T='ACA', W='TGG', Y='TAC', V='GTA')
    assert runs([(1, 5), (2, 6), (3, 7), (9, 20)]) == [[1, 5, 3], [9, 20, 1]] and comps([[1], [1, 2], [2], [3]])[0] == comps([[1], [1, 2], [2], [3]])[2]
    prot = 'M' + ''.join(random.choice('ARNDCQEGHILKFPSTWYV') for _ in range(199)); old = ''.join(random.choice('ARNDCQEGHILKFPSTWYV') if random.random() < .35 else c for c in prot)
    mut = lambda s, k: ''.join(random.choice('ACGT') if random.random() < k else c for c in s)
    e1, i1, e2 = ''.join(AAc[c] for c in prot[:100]), r(600), ''.join(AAc[c] for c in prot[100:])
    A = r(100) + e1 + i1 + e2 + r(100); B = mut(A, .01)                                   # two recent copies
    Cs = r(100) + ''.join((alt if random.random() < .6 else AAc)[c] for c in old) + r(100)  # an old relative: no intron, other codons
    n, same, sc, P = codon_pairs(prot, old, list(range(600)), list(range(600))); assert n >= 190 and 0.55 < same / n < 0.75 and len(P) == 3 * n
    with tempfile.TemporaryDirectory() as d:
        g = d + '/g.fa'; open(g, 'w').write(f'>c1\n{r(500)}{A}{r(500)}{B}{r(500)}\n>c2\n{r(300)}{Cs}{r(300)}\n'); sh(['samtools', 'faidx', g])
        a0, b0 = 500, 500 + len(A) + 500; L = len(A); gtf = []
        for t, c, o in (('tA', 'c1', a0), ('tB', 'c1', b0)):
            for kind in ('exon', 'CDS'): gtf += [f'{c}\tx\t{kind}\t{o + 101}\t{o + 400}\t.\t+\t.\ttranscript_id "{t}";\n', f'{c}\tx\t{kind}\t{o + 1001}\t{o + 1300}\t.\t+\t.\ttranscript_id "{t}";\n']
        for kind in ('exon', 'CDS'): gtf.append(f'c2\tx\t{kind}\t401\t1000\t.\t+\t.\ttranscript_id "tC";\n')
        open(d + '/p.gtf', 'w').writelines(gtf); pB = ''.join('X' if False else c for c in prot)
        open(d + '/p.faa', 'w').write(f'>tA\n{prot}\n>tB\n{pB}\n>tC\n{old}\n')
        open(d + '/p.all.tsv', 'w').write('unit\tprotein_family\ttranscript\tprotein_aa\tframe_source\n' + f'MCL0|c1:{a0 + 1}-{a0 + L}\tF\ttA\t200\to\nMCL0|c1:{b0 + 1}-{b0 + L}\tF\ttB\t200\to\ngene|tC\tF\ttC\t200\to\n')
        open(d + '/p.sw.tsv', 'w').write('tA\ttB\t100\t200\t200\t200\ntA\ttC\t65\t200\t200\t200\ntB\ttC\t65\t200\t200\t200\n')
        open(d + '/s.tsv', 'w').write('family_id\tchrom\tstrand\texons\tlocus_start\tlocus_end\n' + f'MCL0\tc1\t+\t{a0 + 100}-{a0 + 400}\t{a0}\t{a0 + L}\nMCL0\tc1\t+\t{b0 + 100}-{b0 + 400}\t{b0}\t{b0 + L}\n')
        build([g, d + '/p.gtf', d + '/p.all.tsv', d + '/p.faa', d + '/p.sw.tsv', d + '/s.tsv', d + '/o', '1'])
        R = {tuple(sorted(l.split('\t')[:2])): l.rstrip('\n').split('\t') for l in list(open(d + '/o/J0/pairs.tsv'))[1:]}; assert len(R) == 3, R
        rec = next(v for v in R.values() if v[4] == '1'); oldp = [v for v in R.values() if v[4] == '0']
        assert float(rec[3]) > 0.9 and all(30 <= int(v[2]) and float(v[3]) < 0.6 for v in oldp), R      # recent copies share the locus, the old relative its identical codon bases
        cut, g_, s_, both = tiers([d + '/o', 'auto', d + '/t']); assert (g_, s_, both) == (1, 1, 1), (cut, g_, s_, both)
        os.environ['JG_MEASURE'] = 'dna'; r2 = tiers([d + '/o', 'auto', d + '/t2']); os.environ['JG_MEASURE'] = ''; assert r2[1:] == (1, 1, 1) and r2[0] > 0.9, r2
        os.environ['JG_MEASURE'] = 'exon'; r3 = tiers([d + '/o', 'auto', d + '/t3']); os.environ['JG_MEASURE'] = ''; assert r3[1:] == (1, 1, 1) and r3[0] > 0.9, r3
        assert ovl(5, 20, [(0, 10), (15, 30)]) == 10
        assert dna_matches(d + '/o/J0/loci.paf').most_common(1)[0][1] > 1000
        assert len({l.split('\t')[0] for l in list(open(d + '/t.gene.copies.tsv'))[1:]}) == 1 and len({l.split('\t')[0] for l in list(open(d + '/t.multi.copies.tsv'))[1:]}) == 2 and '400-1000' in open(d + '/t.gene.copies.tsv').read()
    print('joined_graph selftest ok')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a and a[0] in ('build', 'tiers', 'label'): globals()[a[0]](a[1:])
    else: sys.exit(__doc__)
