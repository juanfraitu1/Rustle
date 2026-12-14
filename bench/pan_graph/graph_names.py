#!/usr/bin/env python3
"""Register 2270: do graphs of loci recover gene names? Loci of curated gene groups (HGNC) and unrelated control genes
go into one variation graph per batch without their names; the pairs the graph says splice alike are then compared
with the groups (user 2026-12-09: "take a globin and find another globin").

    graph_names.py panel GENOME.fa ANNOTATION.gff HGNC.txt PARALOGS.tsv OUT_DIR SEEN_GRAPH_DIR...   -> OUT_DIR/panel.tsv
    graph_names.py build GENOME.fa ANNOTATION.gff OUT_DIR BATCH [--codon-links | --orf-links]   (pixi `graph` env + minimap2, samtools on PATH)
    graph_names.py score HGNC.txt PARALOGS.tsv OUT_DIR                -> OUT_DIR/pairs.tsv + the claims on stdout
    graph_names.py orth DIR                                           -> pooled nearest-copy use over gene_graph.py output
    graph_names.py --selftest

A gene is eligible when it is protein-coding, its curated mRNAs (NM_, first copy) lie on one contig and strand, span at
most 100 kb and one has at least two introns. panel: gene groups with 3-12 eligible members, none in a graph seen
before, in md5 order of the group id (40 groups, GRAPH_NAMES_GROUPS=N for another number), no gene twice; per member one control gene (hash order, intron count within 1,
span within 1.5 x, sharing no group with the panel); five groups + their controls = one batch; batch `globin` = the
hemoglobin subunits and the globin family with controls (a chosen example, not part of the claims on the panel).
build: one graph of the batch's loci (gene_graph.build, paths `HSA.SYMBOL`, transcripts = the curated mRNAs), then per
ordered pair a -> b:
  graph    junctions of a that b uses (graph_compare, junctions by position; `column_shared` = with --by-column); shared bases
  direct   introns of a's transcripts spliced-aligned to b's locus (minimap2 -x splice) that are introns of b
  protein  the longest coding sequences translated and aligned (Smith-Waterman, BLOSUM62, 11 / 1): introns of a inside
           the alignment, and those where b has an intron of the same phase within one codon of the aligned residue
--codon-links (register 2273, opt-in; the builder of register 2226 on these loci): besides the DNA alignments the graph
is built from the protein alignments of every two genes that pass the family rule (alignment score >= 80, the floor of
the pipeline's protein stage, added after the first run of register 2273 let three short unrelated proteins link;
identical residues >= 0.5 of the aligned ones, aligned residues >= 0.35 of the shorter protein), written base by base at the codons' places in the two
loci. seqwish still merges identical bases only. `coldirect_shared` = introns of a whose two ends are ALIGNED (match or
substitution, DNA or codon record of this pair, no third copy) to the two ends of an intron of b.
--orf-links (register 2274): the same, but the proteins are the longest open reading frames (ATG to stop, >= 100
residues) of the transcripts given, so no annotated coding sequence is needed. `orf_links(loci)` is what
`gene_graph.build` calls when PAN_CODON_LINKS=1 (opt-in), for any graph it builds.
score: a pair is JOINED when either direction has at least one junction in common. Truth: same = the two genes share an
HGNC gene group; unrelated = no shared group, different name stem (letters before the first digit), not Ensembl
paralogs. shortcut: HGNC groups hold functional groups too, so recall against them is a description, not a claim."""
import sys, os, re, gzip, csv, hashlib, collections, subprocess, bisect
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
MAXSPAN, CODE = 100000, {}
for i, a in enumerate('TCAG'):
    for j, b in enumerate('TCAG'):
        for k, c in enumerate('TCAG'): CODE[a + b + c] = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'[16 * i + 4 * j + k]
md5 = lambda s: hashlib.md5(s.encode()).hexdigest()
stem = lambda g: re.match(r'[A-Za-z]*', g).group(0)

def annotation(gff, only=None):                                 # gene -> {where, tx: {t: [(start0, end)]}, cds: {...}}, curated mRNAs of the first copy
    G = {}
    for l in (gzip.open(gff, 'rt') if gff.endswith('.gz') else open(gff)):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('exon', 'CDS'): continue
        t = re.search(r'(?:^|;)Parent=([^;]+)', f[8]); g = re.search(r'(?:^|;)gene=([^;]+)', f[8])
        if not t or not g or not re.fullmatch(r'NM_\d+\.\d+', t.group(1)) or (only is not None and g.group(1) not in only): continue
        v = G.setdefault(g.group(1), {'where': set(), 'tx': collections.defaultdict(list), 'cds': collections.defaultdict(list)})
        v['where'].add((f[0], f[6])); v['tx' if f[2] == 'exon' else 'cds'][t.group(1)].append((int(f[3]) - 1, int(f[4])))
    return G

def shape(v):                                                   # -> (span, most introns of a transcript) or None when not eligible
    if len(v['where']) != 1 or not v['tx']: return None
    span = max(e for ex in v['tx'].values() for _, e in ex) - min(s for ex in v['tx'].values() for s, _ in ex); n = max(len(ex) for ex in v['tx'].values()) - 1
    return (span, n) if span <= MAXSPAN and n >= 2 else None

def hgnc(path):                                                 # symbol -> (group ids, protein coding, Ensembl id)
    return {r['symbol']: (set(r['gene_group_id'].strip('"').split('|')) - {''}, r['locus_group'] == 'protein-coding gene', r['ensembl_gene_id'])
            for r in csv.DictReader(open(path), delimiter='\t') if r['status'] == 'Approved'}

def paralogs(path, H):
    sym = {v[2]: g for g, v in H.items() if v[2]}; P = set()
    for l in open(path):
        c = l.rstrip('\n').split('\t')
        if len(c) > 1 and c[0] in sym and c[1] in sym: P.add(frozenset((sym[c[0]], sym[c[1]])))
    return P

def panel(genome, gff, hg, out, seen_dirs, n_groups=int(os.environ.get('GRAPH_NAMES_GROUPS', 40)), per_batch=5):
    H = hgnc(hg); A = annotation(gff); S = {g: shape(v) for g, v in A.items()}; seen = set()
    for d in seen_dirs:
        for l in open(os.path.join(d, 'loci.fa')):
            if l[0] == '>': seen.add(l[1:].split()[0].split('.', 1)[-1])
    ok = {g for g in A if S[g] and g in H and H[g][1]}; names = {}
    for r in csv.DictReader(open(hg), delimiter='\t'):
        for i, n in zip(r['gene_group_id'].strip('"').split('|'), r['gene_group'].strip('"').split('|')): names[i] = n
    members = collections.defaultdict(set)
    for g in ok:
        for i in H[g][0]: members[i].add(g)
    globin = sorted(g for g in ok if H[g][0] & {'940', '3974'}); chosen, used = [], set(globin)
    for i in sorted(members, key=md5):
        m = members[i]
        if 3 <= len(m) <= 12 and not m & used and not m & seen and i not in ('940', '3974'):
            chosen.append(i); used |= m
            if len(chosen) == n_groups: break
    busy = set().union(*(H[g][0] for g in used)); pool = sorted((g for g in ok if g not in used and g not in seen and not H[g][0] & busy), key=md5); taken = set()
    def control(g):
        for c in pool:
            if c not in taken and abs(S[c][1] - S[g][1]) <= 1 and max(S[c][0], S[g][0]) <= 1.5 * min(S[c][0], S[g][0]): taken.add(c); return c
    rows = []
    for b, ids in [('globin', None)] + [(f'b{k // per_batch + 1:02d}', chosen[k:k + per_batch]) for k in range(0, len(chosen), per_batch)]:
        mem = [(g, 'globin') for g in globin] if ids is None else [(g, i) for i in ids for g in sorted(members[i])]
        rows += [(b, g, i, names.get(i, i)) for g, i in mem] + [(b, c, 'control', 'control of ' + g) for g, _ in mem for c in [control(g)] if c]
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'panel.tsv'), 'w') as f:
        f.write('batch\tgene\tgroup\tgroup_name\n' + ''.join('\t'.join(r) + '\n' for r in rows))
    print(f'{len(chosen)} groups, {sum(r[2] != "control" for r in rows)} member genes, {sum(r[2] == "control" for r in rows)} controls, {len({r[0] for r in rows})} batches (eligible genes {len(ok)}, eligible groups {sum(3 <= len(m) <= 12 for m in members.values())})')

def protein(seq, v, a, b, strand):                              # locus sequence + gene record -> (protein, [(codon, phase)] of its introns), longest coding sequence
    best = ('', [], [])                                         # protein, introns, locus position of every coding base
    for t, cds in v['cds'].items():
        loc = sorted((s - a, e - a) if strand == '+' else (b - e, b - s) for s, e in cds); nt = ''.join(seq[s:e] for s, e in loc)
        p = ''.join(CODE.get(nt[i:i + 3], 'X') for i in range(0, len(nt) - 2, 3)).rstrip('*'); cut, at = [], 0
        for s, e in loc[:-1]: at += e - s; cut.append((at // 3, at % 3))
        if '*' not in p and len(p) > len(best[0]): best = (p, cut, [x for s, e in loc for x in range(s, e)])
    return best

def orf(nt):                                                    # spliced sequence -> (start, end) of its longest ATG..stop frame, end before the stop
    best = (0, 0)
    for f in range(3):
        aa = ''.join(CODE.get(nt[i:i + 3], 'X') for i in range(f, len(nt) - 2, 3)); segs = aa.split('*'); at = 0
        for seg in segs[:-1]:                                   # the last piece has no stop
            m = seg.find('M')
            if m >= 0 and len(seg) - m > (best[1] - best[0]) // 3: best = (f + 3 * (at + m), f + 3 * (at + len(seg)))
            at += len(seg) + 1
    return best

def orf_protein(seq, T, min_aa=100):                            # locus sequence, {transcript: local exons} -> the record protein() gives, from open reading frames
    best = ('', [], [])
    for ex in T.values():
        ex = sorted(ex); where = [x for s, e in ex for x in range(s, e)]; nt = ''.join(seq[s:e] for s, e in ex); a, b = orf(nt)
        if (b - a) // 3 < max(min_aa, len(best[0]) + 1): continue
        cut, at = [], 0
        for s, e in ex[:-1]:
            at += e - s
            if a < at < b: cut.append(((at - a) // 3, (at - a) % 3))
        best = (''.join(CODE.get(nt[i:i + 3], 'X') for i in range(a, b, 3)), cut, where[a:b])
    return best

def orf_links(loci, skip=()):                                   # gene_graph.build's loci -> PAF lines of the codon links, linked pairs (PAN_CODON_LINKS=1 | unaligned)
    P = {t: orf_protein(seq, T) for t, (seq, T) in loci.items() if T}
    return codon_links(P, {t: len(loci[t][0]) for t in P}, prefix='', skip=skip)

def aligned(pa, pb):                                            # -> SW score (BLOSUM62, 11 / 1), {residue of a: residue of b}, identical residues
    import parasail
    r = parasail.sw_trace_striped_16(pa, pb, 11, 1, parasail.blosum62); q, t = r.traceback.query, r.traceback.ref
    i, j = r.end_query + 1 - sum(c != '-' for c in q), r.end_ref + 1 - sum(c != '-' for c in t); M, same = {}, 0
    for x, y in zip(q, t):
        if x != '-' and y != '-': M[i] = j; same += x == y
        i += x != '-'; j += y != '-'
    return r.score, M, same

def coincide(pa, ia, pb, ib):                                   # -> SW score, introns of a inside the alignment, those b has too (same phase, codon within 1)
    score, M, _ = aligned(pa, pb)
    inside = [(c, ph) for c, ph in ia if c in M]
    return score, len(inside), sum(any(ph == p2 and abs(c2 - M[c]) <= 1 for c2, p2 in ib) for c, ph in inside)

def codon_links(P, n, floor=80, prefix='HSA.', skip=()):                       # {gene: protein record}, {gene: locus length} -> PAF lines, linked pairs; skip = pairs that get none
    out, k = [], 0; G = sorted(g for g in P if P[g][0])
    for i, a in enumerate(G):
        for b in G[i + 1:]:
            if frozenset((a, b)) in skip: continue
            (pa, _, wa), (pb, _, wb) = P[a], P[b]; sc, M, same = aligned(pa, pb)
            if not M or sc < floor or same < 0.5 * len(M) or len(M) < 0.35 * min(len(pa), len(pb)): continue
            k += 1; prs = sorted((wa[3 * x + c], wb[3 * y + c]) for x, y in M.items() for c in range(3)); s = 0
            for e in range(1, len(prs) + 1):                    # maximal runs where both loci step by one base
                if e == len(prs) or prs[e][0] != prs[e - 1][0] + 1 or prs[e][1] != prs[e - 1][1] + 1:
                    (qa, ta), m = prs[s], e - s; out.append(f'{prefix}{a}\t{n[a]}\t{qa}\t{qa + m}\t+\t{prefix}{b}\t{n[b]}\t{ta}\t{ta + m}\t{m}\t{m}\t60\tcg:Z:{m}M\n'); s = e
    return ''.join(out), k

def column_direct(d, own):                                      # -> {(a, b): introns of a whose two ends are aligned to the ends of an intron of b}
    ends = {t: sorted({x for s, e in I for x in (s - 1, e)}) for t, I in own.items()}; M = collections.defaultdict(dict)
    for l in open(os.path.join(d, 'loci.paf')):
        c = l.rstrip('\n').split('\t'); q, t = c[0], c[5]
        if c[4] == '-' or q == t or q not in ends or t not in ends: continue
        qi, ti = int(c[2]), int(c[7])
        for n, op in re.findall(r'(\d+)([MIDNX=])', next(x[5:] for x in c[12:] if x.startswith('cg:Z:'))):
            n = int(n)
            if op in 'M=X':
                for p in ends[q][bisect.bisect_left(ends[q], qi):bisect.bisect_left(ends[q], qi + n)]: M[q, t][p] = ti + p - qi
                for p in ends[t][bisect.bisect_left(ends[t], ti):bisect.bisect_left(ends[t], ti + n)]: M[t, q][p] = qi + p - ti
            if op in 'M=XI': qi += n
            if op in 'M=XDN': ti += n
    return {k: sum(1 for s, e in own[k[0]] if s - 1 in m and e in m and (m[s - 1] + 1, m[e]) in own[k[1]]) for k, m in M.items()}

def build(genome, gff, out, batch, links=False, orfs=False):
    import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
    import gene_graph, graph_compare
    genes = [r['gene'] for r in csv.DictReader(open(os.path.join(out, 'panel.tsv')), delimiter='\t') if r['batch'] == batch]
    A = annotation(gff, set(genes)); loci, P = {}, {}
    for g in genes:
        v = A[g]; (c, strand), = v['where']; ex = [(c, strand, s, e, t) for t, x in v['tx'].items() for s, e in x]
        loci['HSA.' + g] = gene_graph.locus(genome, ex); _, _, a, b = gene_graph.frame(genome, ex); P[g] = orf_protein(*loci['HSA.' + g]) if orfs else protein(loci['HSA.' + g][0], v, a, b, strand)
    paf, n = codon_links(P, {g: len(loci['HSA.' + g][0]) for g in genes}) if links else ('', 0)
    d = os.path.join(out, batch); s = gene_graph.build(d, loci, paf); G = graph_compare.Graph(d); print(batch, s, f'protein links {n}', flush=True)
    R = {(a, b): [sh, nj, uses] for a, b, sh, nj, carried, uses, *_ in graph_compare.g2g(G)}
    RC = {(a, b): uses for a, b, sh, nj, carried, uses, *_ in graph_compare.g2g(graph_compare.Graph(d, column=True))}   # register 2272
    CD = column_direct(d, G.own); txg = graph_compare.gtf_tx(os.path.join(d, 'tx.gtf')); D = collections.Counter()
    for t in G.copies:                                          # every other locus' transcripts spliced-aligned to t
        q = os.path.join(d, f'.q.{os.getpid()}.fa'); ref = os.path.join(d, f'.r.{os.getpid()}.fa'); open(ref, 'w').write(f'>{t}\n{G.seq[t]}\n')
        with open(q, 'w') as f:
            for src in G.copies:
                if src != t:
                    for n, ex in txg.get(src, {}).items(): f.write(f'>{src}||{n}\n' + ''.join(G.seq[src][s:e] for s, e in ex) + '\n')
        r = subprocess.run(['minimap2', '-c', '-x', 'splice', '--secondary=no', ref, q], capture_output=True, text=True); os.remove(q); os.remove(ref)
        if r.returncode: sys.exit('minimap2 failed: ' + r.stderr[-300:])
        got = collections.defaultdict(set)
        for l in r.stdout.splitlines():
            f = l.split('\t')
            if f[4] != '+': continue
            p = int(f[7])
            for n, op in re.findall(r'(\d+)([MIDN=X])', next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))):
                if op == 'N': got[f[0].split('||')[0]].add((p, p + int(n)))
                if op in 'MDN=X': p += int(n)
        for src, I in got.items(): D[src, t] = len(I & G.own[t])
    with open(os.path.join(d, 'pairs.tsv.tmp'), 'w') as f:
        f.write('a\tb\tshared_bases\tjunctions_a\tgraph_shared\tcolumn_shared\tcoldirect_shared\tdirect_shared\tprotein_score\tintrons_in_alignment\tintrons_coincident\n')
        for a in G.copies:
            for b in G.copies:
                if a == b: continue
                (pa, ia, _), (pb, ib, _) = P[a[4:]], P[b[4:]]; sc, n, k = coincide(pa, ia, pb, ib) if pa and pb else ('', '', '')
                sh, nj, uses = R.get((a, b), ['0', len(G.junc[a]), 0]); f.write(f'{a[4:]}\t{b[4:]}\t{sh}\t{nj}\t{uses}\t{RC.get((a, b), 0)}\t{CD.get((a, b), 0)}\t{D[a, b]}\t{sc}\t{n}\t{k}\n')
    os.replace(os.path.join(d, 'pairs.tsv.tmp'), os.path.join(d, 'pairs.tsv'))

def score(hg, par, out):
    H = hgnc(hg); PAR = paralogs(par, H); role = {}; rows = []
    for r in csv.DictReader(open(os.path.join(out, 'panel.tsv')), delimiter='\t'): role[r['batch'], r['gene']] = r['group']
    for b in sorted({k[0] for k in role}):
        p = os.path.join(out, b, 'pairs.tsv')
        if not os.path.exists(p): print(f'batch {b}: NOT BUILT'); continue
        for r in csv.DictReader(open(p), delimiter='\t'):
            a, c = r['a'], r['b']; same = bool(H[a][0] & H[c][0]); para = frozenset((a, c)) in PAR
            rows.append(dict(r, batch=b, truth='same' if same else 'unrelated' if stem(a) != stem(c) and not para else 'other', same_stem=int(stem(a) == stem(c)), paralog=int(para)))
    with open(os.path.join(out, 'pairs.tsv'), 'w') as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
    I = lambda r, k: int(r[k] or 0); F = lambda a, b: f'{a} of {b} ({a / b:.3f})' if b else f'0 of 0'
    for name, R in (('PANEL (40 groups)', [r for r in rows if r['batch'] != 'globin']), ('GLOBIN batch', [r for r in rows if r['batch'] == 'globin'])):
        print(f'\n== {name}: {len({(r["batch"], r["a"]) for r in R})} loci'); U = {}
        for r in R: U.setdefault((r['batch'], frozenset((r['a'], r['b']))), []).append(r)        # unordered pairs
        for kind, key in (('graph', 'graph_shared'), ('graph by column', 'column_shared'), ('aligned columns of the pair', 'coldirect_shared'), ('direct alignment', 'direct_shared')):
            J = {k: v for k, v in U.items() if any(I(r, key) for r in v)}; S = {k for k, v in U.items() if v[0]['truth'] == 'same'}
            print(f'{kind}: joined pairs {len(J)}; same group {F(sum(v[0]["truth"] == "same" for v in J.values()), len(J))}; same group, same stem or paralog '
                  f'{F(sum(v[0]["truth"] != "unrelated" for v in J.values()), len(J))}; recall of same-group pairs {F(len(S & set(J)), len(S))}')
            DJ = {k for k, v in U.items() if any(I(r, 'direct_shared') for r in v)}; print(f'   of the pairs direct alignment joins: {F(len(DJ & set(J)), len(DJ))}')
            N = [k for k, v in U.items() if v[0]['truth'] == 'unrelated']; print(f'   unrelated pairs joined: {F(sum(k in J for k in N), len(N))}')
            best = {}
            for r in R:
                if I(r, key) and (I(r, key), float(r['shared_bases'])) > best.get((r['batch'], r['a']), ((0, 0.0), None))[0]: best[r['batch'], r['a']] = ((I(r, key), float(r['shared_bases'])), r)
            print(f'   nearest locus in the same group: {F(sum(v[1]["truth"] == "same" for v in best.values()), len(best))}; loci with a nearest {len(best)}')
        N = [v for v in U.values() if v[0]['truth'] == 'unrelated']
        print(f'unrelated pairs sharing any graph base: {F(sum(any(float(r["shared_bases"]) > 0 for r in v) for v in N), len(N))}; sharing over 0.05 of the bases {F(sum(any(float(r["shared_bases"]) > 0.05 for r in v) for v in N), len(N))}')
        gj = lambda v: any(I(r, 'graph_shared') for r in v)
        for label, sel in (('same group, joined in the DNA graph', lambda v: v[0]['truth'] == 'same' and gj(v)), ('same group, NOT joined, protein score >= 80', lambda v: v[0]['truth'] == 'same' and not gj(v) and max(I(r, 'protein_score') for r in v) >= 80),
                           ('same group, NOT joined, protein score < 80', lambda v: v[0]['truth'] == 'same' and not gj(v) and max(I(r, 'protein_score') for r in v) < 80), ('unrelated', lambda v: v[0]['truth'] == 'unrelated')):
            V = [r for v in U.values() if sel(v) for r in v]
            print(f'protein intron positions, {label}: pairs {len(V) // 2}; introns coincident {F(sum(I(r, "introns_coincident") for r in V), sum(I(r, "introns_in_alignment") for r in V))}')
    g = [r for r in rows if r['batch'] == 'globin' and role['globin', r['a']] == 'globin' and role['globin', r['b']] == 'globin']
    if g:
        print('\n== globins, pair by pair (a b: junctions of a that b uses in the DNA graph / protein score / introns coincident of those inside the alignment)')
        for r in g: print(f"{r['a']}\t{r['b']}\t{r['graph_shared']}\t{r['protein_score']}\t{r['introns_coincident']}/{r['introns_in_alignment']}")

def orth(d):                                                    # the nearest-copy figure of row 2249's scorer, pooled over gene directories with g2g.tsv
    uses = carried = genes = 0
    for g in sorted(os.listdir(d)):
        p = os.path.join(d, g, 'g2g.tsv')
        if not os.path.exists(p): continue
        by = collections.defaultdict(list)
        for r in csv.DictReader(open(p), delimiter='\t'): by[r['copy']].append(r)
        genes += bool(by)
        for rows in by.values():
            n = max(rows, key=lambda r: (float(r['shared_bases']), r['other'])); uses += int(n['other_uses']); carried += int(n['carried'])
    print(f'{genes} genes with two or more spliced species; nearest species uses {uses} of {carried} carried junctions ({uses / max(carried, 1):.3f})')

def selftest():
    assert stem('HBG2') == 'HBG' and stem('KRT18') == 'KRT' and stem('C1orf21') == 'C'
    p = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV'
    assert coincide(p, [(10, 1), (40, 0)], p, [(10, 1), (41, 0), (60, 2)])[1:] == (2, 2)          # same phase, within one codon
    assert coincide(p, [(10, 1), (40, 0)], p, [(10, 2), (44, 0)])[1:] == (2, 0)                    # other phase; too far
    assert coincide(p, [(10, 1)], p[20:], [])[1:] == (0, 0)                                        # the intron lies outside the alignment
    v = {'cds': {'t': [(10, 16), (20, 26)]}}; seq = 'N' * 10 + 'ATGGCT' + 'GTAG' + 'TTTTAA' + 'N' * 10
    assert protein(seq, v, 0, len(seq), '+') == ('MAF', [(2, 0)], [10, 11, 12, 13, 14, 15, 20, 21, 22, 23, 24, 25])
    Q = {'x': ('MAFMAFMAF', [], list(range(5, 32))), 'y': ('MAFMAFMAF', [], list(range(0, 12)) + list(range(20, 35))), 'z': ('WWWWWWWWW', [], list(range(27)))}
    assert codon_links(Q, {'x': 40, 'y': 40, 'z': 40}) == ('', 0)                                # under the score floor
    assert codon_links(Q, {'x': 40, 'y': 40, 'z': 40}, 0) == ('HSA.x\t40\t5\t17\t+\tHSA.y\t40\t0\t12\t12\t12\t60\tcg:Z:12M\nHSA.x\t40\t17\t32\t+\tHSA.y\t40\t20\t35\t15\t15\t60\tcg:Z:15M\n', 1)
    assert orf('CCATGGCTTTTTAGATGA') == (2, 11) and orf('ATGGCT') == (0, 0)                        # no stop, no frame
    cds = 'ATG' + 'GCT' * 120 + 'TAA'; s2 = 'CC' + cds[:100] + 'GTAAGTTTTTTTTAG' + cds[100:] + 'CC'
    pr = orf_protein(s2, {'t': [(0, 102), (117, len(s2))], 'short': [(0, 60)]})
    assert pr[0] == 'M' + 'A' * 120 and pr[1] == [(33, 1)] and pr[2][:3] == [2, 3, 4] and pr[2][99:101] == [101, 117] and len(pr[2]) == 363
    L, k = orf_links({'a': (s2, {'t': [(0, 102), (117, len(s2))]}), 'b': ('GG' + s2, {'t': [(2, 104), (119, len(s2) + 2)]}), 'c': (s2, {})})
    assert orf_links({'a': (s2, {'t': [(0, 102), (117, len(s2))]}), 'b': ('GG' + s2, {'t': [(2, 104), (119, len(s2) + 2)]})}, skip={frozenset('ab')}) == ('', 0)
    assert k == 1 and L.split('\n')[0].split('\t')[:9] == ['a', str(len(s2)), '2', '102', '+', 'b', str(len(s2) + 2), '4', '104'], L
    rc = seq[::-1].translate(str.maketrans('ACGTN', 'TGCAN')); v = {'cds': {'t': [(len(seq) - 16, len(seq) - 10), (len(seq) - 26, len(seq) - 20)]}}
    assert protein(seq, v, 0, len(seq), '-')[:2] == ('MAF', [(2, 0)]) and rc                           # minus-strand gene on a locus already turned
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif len(a) >= 6 and a[0] == 'panel': panel(a[1], a[2], a[3], a[5], a[6:])
    elif len(a) in (5, 6) and a[0] == 'build' and a[5:] in ([], ['--codon-links'], ['--orf-links']): build(*a[1:5], links=len(a) == 6, orfs=a[5:] == ['--orf-links'])
    elif len(a) == 4 and a[0] == 'score': score(*a[1:])
    elif len(a) == 2 and a[0] == 'orth': orth(a[1])
    else: sys.exit(__doc__)
