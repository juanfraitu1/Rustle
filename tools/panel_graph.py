#!/usr/bin/env python3
"""A panel of haplotype assemblies as ONE variation graph per gene family (register row 2583).

  panel_graph.py build OUT --ref REF_COPIES.fa HAP_COPIES.fa [...]   (minimap2 + seqwish on PATH; -t THREADS)
  panel_graph.py sites OUT             (reads OUT.gfa + OUT.panel.tsv; register row 2585)
  panel_graph.py selftest

Input: the copies of one family cut from each haplotype (e.g. the `get_sequence` FASTAs of Ren 2026's workflow, or stage
`trees` copies) and the reference's own copies, named `ANYTHING_CONTIG:START-END`. Identical sequences are kept once, every
distinct sequence is aligned to the reference copies only (minimap2 asm20, primary chains; the reference copies pairwise, as
bench/pan_graph/gene_graph.py), and seqwish joins the aligned bases. Products:
  OUT.fa          distinct sequences (reference copies under their own names, the others P1, P2, ...)
  OUT.panel.tsv   name, n_sequences, reference copy of the best alignment, its contig / start / end, the input names
  OUT.gfa         the graph, one path per distinct sequence
  OUT.stats.tsv   input v graph sizes and the exactness check (every path spells its sequence)
`sites` reads the graph back as the panel's alleles per reference copy, in genome coordinates (reference names end CONTIG:START-END,
1-based, forward strand), counting only sequences whose best alignment is that copy:
  OUT.sites.vcf   substitutions: AC = panel sequences with the base, AN = AC of every base there + those on the copy's own base
  OUT.cover.bed   per stretch of a reference copy, the panel sequences on the copy's own node (0 = no panel sequence crosses it)
Sequences are aligned to the reference copies only, and seqwish joins identical aligned bases only, so `build` also ties equal
differences to each other (the same substituted base or the same inserted sequence at the same reference position, read from the
=/X CIGARs): one allele is one node whichever haplotypes carry it.
shortcut: an insertion that differs between haplotypes by even one base stays one node per sequence (column bases_off_reference
is its upper bound); align those segments to each other if that share matters."""
import collections, hashlib, os, re, subprocess, sys, tempfile

def fasta(p):
    n, s = None, []
    for l in open(p):
        if l[0] == '>':
            if n: yield n, ''.join(s).upper()
            n, s = l[1:].split()[0], []
        else: s.append(l.strip())
    if n: yield n, ''.join(s).upper()

def sh(cmd, out, inp=None):
    with open(out, 'w') as h: r = subprocess.run(cmd, stdout=h, stderr=subprocess.PIPE, input=inp, text=True)
    if r.returncode: sys.exit(f'{cmd[0]} failed: {r.stderr[-300:]}')

RC = str.maketrans('ACGTN', 'TGCAN')
def spelled(gfa):                                               # path name -> md5 of the sequence its walk spells; node -> length
    S, out = {}, {}
    for l in open(gfa):
        if l[0] == 'S': f = l.split('\t'); S[f[1]] = f[2].strip()
        elif l[0] == 'P':
            f = l.split('\t'); h = hashlib.md5()
            for x in f[2].split(','): h.update((S[x[:-1]] if x[-1] == '+' else S[x[:-1]].translate(RC)[::-1]).encode())
            out[f[1]] = (h.hexdigest(), {x[:-1] for x in f[2].split(',')})
    return S, out

def ref_columns(paf, R):
    """(copy, position) -> (copy, position, opposite strand) of the reference copy it is aligned to, from the reference-to-reference
    alignments; canon() follows it to the end, so aligned positions of all copies share one key"""
    import re
    m = {}
    for l in paf.splitlines():
        f = l.split('\t'); q, qs, qe, st, t, tp = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7]); o = 0
        if q not in R or t not in R: continue
        for n, op in re.findall(r'(\d+)([=XIDMN])', next((x[5:] for x in f[12:] if x.startswith('cg:Z:')), '')):
            n = int(n)
            if op in '=XM':
                for i in range(n): m.setdefault((q, qs + o + i if st == '+' else qe - o - i - 1), (t, tp + i, st == '-'))
            if op in '=XMI': o += n
            if op in '=XMDN': tp += n
    def canon(k):
        fl = False; seen = {k: False}                           # two copies can map to each other: the smallest key of the chain is the name
        while k in m:
            t, p, f = m[k]; k = (t, p); fl ^= f
            if k in seen: break
            seen[k] = fl
        k = min(seen); return k[0], k[1], seen[k]
    return canon

def ties(paf, Q, R=None, canon=None):
    """PAF records (exact matches) joining each carrier of a difference from the reference to its first carrier. A substituted base is
    keyed by the aligned position across all reference copies (canon), and every reference base is a first carrier: a base that
    equals another copy's reference base joins that copy's node, and the same allele in two copies is one node"""
    import re
    CB = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}; canon = canon or (lambda k: (k[0], k[1], False)); Q = dict(Q, **(R or {}))
    first, out = {}, []
    for r, s in (R or {}).items():
        for p, b in enumerate(s):
            t0, p0, fl = canon((r, p)); first.setdefault((t0, p0, CB.get(b, b) if fl else b), (r, p, fl))
    for l in open(paf):
        f = l.rstrip('\n').split('\t'); q, qs, qe, st, t, tp = f[0], int(f[2]), int(f[3]), f[4], f[5], int(f[7]); s = Q[q]; o = 0
        cg = next((x[5:] for x in f[12:] if x.startswith('cg:Z:')), '')
        for n, op in re.findall(r'(\d+)([=XIDM])', cg):
            n = int(n)
            if op in 'XI':
                a = qs + o if st == '+' else qe - o - n            # forward start of the segment on the query
                seg = s[a:a + n] if st == '+' else s[a:a + n].translate(RC)[::-1]
                if op == 'I': todo = [((t, tp, 'I' + seg), a, n, st == '-')]
                else:
                    todo = []
                    for i in range(n):
                        t0, p0, fl = canon((t, tp + i)); todo.append(((t0, p0, CB.get(seg[i], seg[i]) if fl else seg[i]), a + i if st == '+' else a + n - 1 - i, 1, (st == '-') ^ fl))
                for key, qa, m, rev in todo:
                    if key not in first: first[key] = (q, qa, rev)
                    elif first[key][0] != q:
                        aq, ap, arev = first[key]; out.append(f"{q}\t{len(s)}\t{qa}\t{qa + m}\t{'+' if rev == arev else '-'}\t{aq}\t{len(Q[aq])}\t{ap}\t{ap + m}\t{m}\t{m}\t60\tcg:Z:{m}=\n")
            if op != 'D': o += n
            if op != 'I': tp += n
    return out

def build(out, ref, haps, threads=8):
    R = dict(fasta(ref)); assert R, 'no reference copies'
    seen = {hashlib.md5(s.encode()).digest(): n for n, s in R.items()}; names = collections.defaultdict(list); n_in = b_in = b_dist = 0
    with open(out + '.q.fa', 'w') as q:
        for p in haps:
            for n, s in fasta(p):
                if not s: continue
                n_in += 1; b_in += len(s); k = hashlib.md5(s.encode()).digest()
                if k not in seen: seen[k] = f'P{len(seen) - len(R) + 1}'; b_dist += len(s); q.write(f'>{seen[k]}\n{s}\n')
                names[seen[k]].append(n)
    tags = sorted(R)
    with open(out + '.ref.fa', 'w') as h: h.write(''.join(f'>{n}\n{R[n]}\n' for n in tags))
    with tempfile.TemporaryDirectory() as d:                    # reference copies pairwise, primary chains only
        paf = ''
        for i in range(len(tags) - 1):
            open(d + '/t.fa', 'w').write(f'>{tags[i]}\n{R[tags[i]]}\n'); sh(['minimap2', '-c', '-x', 'asm20', '--secondary=no', '-t', str(threads), d + '/t.fa', '-'], d + '/o.paf', ''.join(f'>{n}\n{R[n]}\n' for n in tags[i + 1:]))
            paf += open(d + '/o.paf').read()
        asm = {}                                                # strand of the first (longest) asm20 alignment of each pair of copies, both ways round
        for l in paf.splitlines(): f = l.split('\t'); asm.setdefault((f[0], f[5]), f[4]); asm.setdefault((f[5], f[0]), f[4])
        # a copy without introns (retrocopy) against its parent gene: asm20 joins only the long exons, a spliced alignment joins the
        # short ones too. Kept when it skips an intron (N >= 20) and the query has no long insertion; N is written as D for seqwish
        for i in range(len(tags)) if len(tags) > 1 else ():
            open(d + '/t.fa', 'w').write(f'>{tags[i]}\n{R[tags[i]]}\n'); sh(['minimap2', '-c', '-x', 'splice', '--secondary=no', '-t', str(threads), d + '/t.fa', '-'], d + '/o.paf', ''.join(f'>{n}\n{R[n]}\n' for n in tags if n != tags[i]))
            for l in open(d + '/o.paf'):
                f = l.rstrip('\n').split('\t'); k = next((j for j, x in enumerate(f) if x.startswith('cg:Z:')), None)
                if k is None: continue
                ops = re.findall(r'(\d+)([A-Z=])', f[k][5:])
                # the whole query must align (a partial or reversed hit between two full genes folds a copy onto itself: false sites)
                if any(o == 'N' and int(n) >= 20 for n, o in ops) and not any(o == 'I' and int(n) >= 20 for n, o in ops) and int(f[3]) - int(f[2]) >= 0.9 * int(f[1]) and asm.get((f[0], f[5]), f[4]) == f[4]:
                    f[k] = 'cg:Z:' + ''.join(n + ('D' if o == 'N' else o) for n, o in ops); paf += '\t'.join(f) + '\n'
    sh(['minimap2', '-c', '--eqx', '-x', 'asm20', '--secondary=no', '-t', str(threads), out + '.ref.fa', out + '.q.fa'], out + '.q.paf')
    best = {}
    for l in open(out + '.q.paf'):
        f = l.split('\t')
        if f[0] not in best or int(f[9]) > best[f[0]][0]: best[f[0]] = (int(f[9]), f[5], f[4])
    flip = {q for q, v in best.items() if v[2] == '-'}          # every sequence is stored on the strand of its reference copy
    if flip:
        Q = dict(fasta(out + '.q.fa')); rows = []
        with open(out + '.q.fa', 'w') as h: h.write(''.join(f'>{n}\n{s.translate(RC)[::-1] if n in flip else s}\n' for n, s in Q.items()))
        for l in open(out + '.q.paf'):
            f = l.split('\t')
            if f[0] in flip: L = int(f[1]); f[2], f[3], f[4] = str(L - int(f[3])), str(L - int(f[2])), '+' if f[4] == '-' else '-'
            rows.append('\t'.join(f))
        with open(out + '.q.paf', 'w') as h: h.writelines(rows)
    with open(out + '.paf', 'w') as h: h.write(paf); h.write(open(out + '.q.paf').read()); h.writelines(ties(out + '.q.paf', dict(fasta(out + '.q.fa')), R, ref_columns(paf, R)))
    with open(out + '.fa', 'w') as h: h.write(open(out + '.ref.fa').read()); h.write(open(out + '.q.fa').read())
    for x in ('.q.paf', '.q.fa', '.ref.fa'): os.remove(out + x)
    os.makedirs(out + '.seqwish_tmp', exist_ok=True)
    # one transitive-closure batch for the whole input: with seqwish's default (1 Mb) joins are lost between batches and one allele ends on several nodes
    sh(['seqwish', '-t', str(threads), '-B', os.environ.get('PANEL_GRAPH_BATCH') or str(b_dist + sum(map(len, R.values())) + 1), '-b', out + '.seqwish_tmp', '-s', out + '.fa', '-p', out + '.paf', '-g', out + '.gfa'], out + '.seqwish.log')
    os.rmdir(out + '.seqwish_tmp')
    with open(out + '.panel.tsv', 'w') as h:
        h.write('name\tn_sequences\tref_copy\tcontig\tstart\tend\tsequences\tstrand\n')        # strand -: stored as the reverse complement of the input
        for n in tags + sorted(best, key=lambda x: int(x[1:])) + sorted((x for x in names if x not in best and x not in R), key=lambda x: int(x[1:])):
            r = n if n in R else best.get(n, (0, '.'))[1]; m = re.search(r'([^_:]+):(\d+)-(\d+)$', r)
            h.write('\t'.join([n, str(len(names[n]) + (n in R)), r, *(m.groups() if m else '...'), ','.join(names[n]) or '.', '-' if n in flip else '+']) + '\n')
    S, P = spelled(out + '.gfa'); want = {n: hashlib.md5(s.encode()).hexdigest() for n, s in fasta(out + '.fa')}
    exact = sum(1 for n in want if P.get(n, ('',))[0] == want[n]); on_ref = set().union(*(P[n][1] for n in tags if n in P))
    g = sum(map(len, S.values())); rb = sum(map(len, R.values()))
    row = [('family', os.path.basename(out)), ('ref_copies', len(R)), ('ref_bases', rb), ('sequences', n_in + len(R)), ('bases', b_in + rb), ('distinct', len(want)), ('distinct_bases', b_dist + rb),
           ('unaligned', len(want) - len(R) - len(best)), ('nodes', len(S)), ('graph_bases', g), ('bases_off_reference', sum(len(S[x]) for x in S if x not in on_ref)),
           ('graph_over_input', f'{g / (b_in + rb):.4f}'), ('graph_over_ref', f'{g / rb:.3f}'), ('paths_exact', exact), ('paths', len(want))]
    with open(out + '.stats.tsv', 'w') as h: h.write('\t'.join(k for k, _ in row) + '\n' + '\t'.join(str(v) for _, v in row) + '\n')
    print(' '.join(f'{k}={v}' for k, v in row)); return dict(row)

MAXSEG = 20                                                     # longest stretch between two anchors read base by base
def sites(out):
    """seqwish joins identical aligned bases only: a substitution is a one-base node between the same two flanking steps as the
    reference copy's own one-base node, whichever sequence carries it; walks in reverse are read on the other strand"""
    W, of, R = {}, {}, {}
    for l in open(out + '.panel.tsv'):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'name' or not f[4].isdigit(): continue
        W[f[0]] = int(f[1]); of[f[0]] = f[2]
        if f[0] == f[2]: R[f[0]] = (f[3], int(f[4]))
    S, walk = {}, {}
    for l in open(out + '.gfa'):
        if l[0] == 'S': f = l.split('\t'); S[f[1]] = f[2].strip()
        elif l[0] == 'P':
            f = l.split('\t', 3)
            if f[1] in R: walk[f[1]] = f[2].split(',')
    flip = lambda x: x[:-1] + ('-' if x[-1] == '+' else '+'); base = lambda x: S[x[:-1]] if x[-1] == '+' else S[x[:-1]].translate(RC)[::-1]
    # anchors: nodes a reference copy's walk passes once (a repeat inside the copy folds onto itself and names no single position).
    # A sequence is read between two consecutive anchors it shares with its copy: same length there = base by base, so a
    # substitution next to another one is read too (register 2593: the flank-pair reader gave sites no alignment has and missed these)
    idx, off, rs = {}, {}, {}
    for r, w in walk.items():
        n = collections.Counter(x[:-1] for x in w); o = 0; off[r] = []
        for x in w: off[r].append(o); o += len(S[x[:-1]])
        idx[r] = {x: j for j, x in enumerate(w) if n[x[:-1]] == 1}; rs[r] = ''.join(base(x) for x in w)
    cov, alt, covn, covb = collections.Counter(), collections.Counter(), collections.Counter(), collections.Counter()
    for l in open(out + '.gfa'):
        if l[0] != 'P': continue
        f = l.split('\t', 3); r = of.get(f[1])
        if r not in walk: continue
        w = f[2].split(','); k = W[f[1]]; ix = idx[r]; wr = walk[r]
        for x in {x[:-1] for x in w}: cov[r, x] += k
        v = [flip(x) for x in reversed(w)]
        if sum(x in ix for x in v) > sum(x in ix for x in w): w = v
        nodes, bases, got, pi, pj = set(), set(), set(), None, None
        for i, x in enumerate(w):
            j = ix.get(x)
            if j is None: continue
            nodes.add(j)
            if pj is not None and j > pj:
                a0 = off[r][pj] + len(S[wr[pj][:-1]]); m = off[r][j] - a0
                if 0 < m <= MAXSEG:
                    h = ''.join(base(y) for y in w[pi + 1:i])
                    if len(h) == m:
                        for t in range(m):
                            bases.add(a0 + t)
                            if h[t] != rs[r][a0 + t]: got.add((a0 + t, h[t]))
            pi, pj = i, j
        for j in nodes: covn[r, j] += k
        for p in bases: covb[r, p] += k
        for g in got: alt[(r, *g)] += k
    rows, bed = [], []
    for r, w in sorted(walk.items()):
        c, pos = R[r]
        # a run of nodes the walk passes more than once that is longer than MAXSEG (a tandem repeat inside the copy) is not read:
        # its cover is written 0, so nothing downstream takes "no panel sequence carries this base" from it (register 2593)
        dead, run = set(), []
        for j, x in enumerate(w + ['']):
            if x and x not in idx[r]: run.append(j)
            else:
                if sum(len(S[w[q][:-1]]) for q in run) > MAXSEG: dead.update(run)
                run = []
        for j, x in enumerate(w):
            n = len(S[x[:-1]]); bed.append((c, pos - 1, pos - 1 + n, 0 if j in dead else cov[r, x[:-1]], r))
            for t in range(n):
                p = off[r][j] + t; ref = rs[r][p]; an = (covn[r, j] if x in idx[r] else 0) + covb[r, p]
                rows += [(c, pos + t, ref, q, alt[r, p, q], an, r) for q in 'ACGT' if q != ref and alt[r, p, q]]
            pos += n
    rows.sort(key=lambda x: (x[0], x[1], x[3])); bed.sort()
    with open(out + '.sites.vcf.tmp', 'w') as h:
        h.write('##fileformat=VCFv4.2\n##INFO=<ID=AC,Number=1,Type=Integer,Description="panel sequences of this copy with the base">\n##INFO=<ID=AN,Number=1,Type=Integer,Description="panel sequences of this copy with any single base here">\n##INFO=<ID=COPY,Number=1,Type=String,Description="reference copy">\n'
                + ''.join(f'##contig=<ID={c}>\n' for c in sorted({x[0] for x in rows})) + '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
        h.writelines(f'{c}\t{p}\t.\t{a}\t{b}\t.\t.\tAC={ac};AN={an};COPY={r}\n' for c, p, a, b, ac, an, r in rows)
    os.replace(out + '.sites.vcf.tmp', out + '.sites.vcf')
    with open(out + '.cover.bed.tmp', 'w') as h: h.writelines('\t'.join(map(str, x)) + '\n' for x in bed)
    os.replace(out + '.cover.bed.tmp', out + '.cover.bed')
    print(f'{os.path.basename(out)}: {len(rows)} panel substitutions on {len(walk)} reference copies -> {out}.sites.vcf'); return rows

def selftest():
    import random, shutil
    if not (shutil.which('minimap2') and shutil.which('seqwish')): print('selftest skipped: minimap2 / seqwish not on PATH'); return
    random.seed(1); a = ''.join(random.choice('ACGT') for _ in range(3000)); b = a[:1500] + 'T' + a[1501:] if a[1500] != 'T' else a[:1500] + 'G' + a[1501:]
    with tempfile.TemporaryDirectory() as d:
        open(d + '/r.fa', 'w').write(f'>REF_chr1:101-3100\n{a}\n'); open(d + '/h1.fa', 'w').write(f'>H1_c:1-3000\n{b}\n>H1_c:5001-8000\n{a}\n'); open(d + '/h2.fa', 'w').write(f'>H2_c:1-3000\n{b}\n')
        c = b[:2000] + ('C' if b[2000] != 'C' else 'G') + b[2001:]; open(d + '/h3.fa', 'w').write(f'>H3_c:1-3000\n{c}\n')
        r = build(d + '/x', d + '/r.fa', [d + '/h1.fa', d + '/h2.fa', d + '/h3.fa'], 2)
        # H3 shares the first difference: one node for it (3,002 graph bases), not one per sequence (3,003)
        assert r['sequences'] == 5 and r['distinct'] == 3 and r['paths_exact'] == 3 and r['graph_bases'] == 3002 and r['bases_off_reference'] == 2, r
        t = [l.rstrip('\n').split('\t') for l in open(d + '/x.panel.tsv')]
        v = sites(d + '/x'); alt = 'T' if a[1500] != 'T' else 'G'
        assert v == [('chr1', 1601, a[1500], alt, 3, 5, 'REF_chr1:101-3100'), ('chr1', 2101, a[2000], c[2000], 1, 5, 'REF_chr1:101-3100')], v
        assert [l.split('\t')[3] for l in open(d + '/x.cover.bed')] == ['5', '2', '5', '4', '5'], open(d + '/x.cover.bed').read()
        assert t[1][:6] == ['REF_chr1:101-3100', '2', 'REF_chr1:101-3100', 'chr1', '101', '3100'] and t[2][:3] == ['P1', '2', 'REF_chr1:101-3100'] and t[2][6] == 'H1_c:1-3000,H2_c:1-3000', t
        # a gene, its copy without the intron, and a haplotype of that copy given on the other strand
        e1, intr, e2 = a[:80], 'GT' + a[100:500] + 'AG', a[600:2100]; g, rc = e1 + intr + e2, (e1 + e2[:700] + ('A' if e2[700] != 'A' else 'C') + e2[701:]).translate(RC)[::-1]
        open(d + '/r2.fa', 'w').write(f'>G_chr1:1-{len(g)}\n{g}\n>R_chr2:1-{len(e1 + e2)}\n{e1 + e2}\n'); open(d + '/h4.fa', 'w').write(f'>H4_c:1-{len(rc)}\n{rc}\n')
        r = build(d + '/y', d + '/r2.fa', [d + '/h4.fa'], 2); t = [l.rstrip('\n').split('\t') for l in open(d + '/y.panel.tsv')]
        assert r['paths_exact'] == 3 and r['graph_bases'] == len(g) + 1, r                       # the 80-base exon is shared, not stored twice
        assert t[3][2].startswith('R_') and t[3][7] == '-' and not any('-' in l.split('\t')[2] for l in open(d + '/y.gfa') if l[0] == 'P'), t
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[:1] == ['selftest']: selftest()
    elif a[:1] == ['sites'] and len(a) == 2: sites(a[1])
    elif a[:1] == ['build'] and '--ref' in a:
        t = int(a.pop(a.index('-t') + 1)) if '-t' in a else 8
        if '-t' in a: a.remove('-t')
        ref = a.pop(a.index('--ref') + 1); a.remove('--ref'); build(a[1], ref, a[2:], t)
    else: sys.exit(__doc__)
