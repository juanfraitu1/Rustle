#!/usr/bin/env python3
"""Step 0 (2026-12-04, description, no register row): reading frame on a family graph. User: "a phase-expanded
splice / variation graph with a 64 x 21 translation matrix T".

    codon_graph.py [--pairwise] SPECIES.tsv COPY_AGE_OUT GRAPHS_DIR FAMILY OUT.tsv [REF_MEMBER]
    codon_graph.py score TAG OUT.tsv [OUT.tsv ...]     the members of one species pooled, each member once (row 2117)
    codon_graph.py --selftest

GRAPHS_DIR/FAMILY/graph.gfa is family_splicing.py's graph (one path per member locus, on the gene's strand).
Each member is read in the frame of a REFERENCE member: by default its nearest other protein-coding member whose
annotated coding sequence is one open frame (copy_age distance; the member itself is left out, so a coding member is
not judged by its own annotation); with REF_MEMBER, that one member for all (a single human frame fails across
species: the ape copies start and end elsewhere). The reference's coding bases give every graph position it
visits a PHASE (index in the coding sequence mod 3): the phase-expanded graph is the set of (node offset, phase).
Every other member is walked along the same nodes (heaviest colinear chain of shared positions); where it leaves
the reference and rejoins it, the difference is read through T (64 codons x 20 amino acids + stop):
  synonymous   both codons have the same row of T        missense   different rows
  nonsense     the member's codon is a stop              frameshift / inframe_indel   length difference mod 3
A member is `intact` when >= 0.90 of the reference coding bases are reached, <= 0.05 of them are walked out of the
reference phase and its own walk has no stop before 0.95 of the protein (two indels that cancel within a few bases
are how the graph writes some substitutions, so the count of frameshift events is reported, not judged; last column (row 2225) = the missense changes as
reference residue + member residue; rule set
after seeing CT47A). Compared with the annotation's gene_biotype; `low_quality` = the annotation itself says the
genome sequence breaks the frame (Gnomon "LOW QUALITY PROTEIN"); own_cds = the member's annotated coding length
over the reference's.
--pairwise (row 2120): the shared positions come from one alignment of the reference's locus to the member's
locus (minimap2 -x asm20, exact-match runs of its cs string, kept where the reference is coding) instead of the shared graph nodes: the
graph folds the repeats of GOLGA8 / GOLGA6L / NPIP (a node walked thousands of times), row 2117 did not finish.
The graph then only supplies the locus sequences. Everything after the anchors is the same code.
shortcut: one reference frame per member; a member that codes in another frame or with other exons reads as broken.
shortcut: between two reference exons the member's exon ends are taken ungapped (no splice-site check).
shortcut: Gnomon itself calls a pseudogene from a broken frame, so agreement with the ape biotypes is partly circular."""
import sys, os, re, gzip, pickle, collections, subprocess, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import copy_age

BASES = 'TCAG'
COMP = str.maketrans('ACGTN', 'TGCAN')
AAS = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
ALPHA = 'ACDEFGHIKLMNPQRSTVWY*'
T = [[int(ALPHA[j] == AAS[i]) for j in range(21)] for i in range(64)]    # the 64 x 21 translation matrix

def row(codon):                                                 # row of T of a codon, None when it holds an N
    if len(codon) != 3 or any(b not in BASES for b in codon): return None
    return T[BASES.index(codon[0]) * 16 + BASES.index(codon[1]) * 4 + BASES.index(codon[2])]

def gfa(path):                                                  # -> {node: sequence}, {path: [node]}
    S, P = {}, {}
    for l in open(path):
        f = l.rstrip('\n').split('\t')
        if f[0] == 'S': S[f[1]] = f[2].upper()
        elif f[0] == 'P':
            P[f[1]] = f[2].split(',')                              # steps keep their sign: a reversed node is another node
    for n in {x for v in P.values() for x in v}: S[n] = S[n[:-1]] if n[-1] == '+' else S[n[:-1]].translate(COMP)[::-1]
    return S, P

def chain(anch, bounds):                                        # heaviest colinear chain of (member pos, coding index, length)
    anch.sort(); best = [a[2] for a in anch]; prev = [-1] * len(anch)
    ex = lambda c: next(i for i, e in enumerate(bounds) if c < e)
    exon_of = [(ex(c), ex(c + n - 1)) for _, c, n in anch]      # an indel inside an exon costs half a base: a tandem repeat that the
                                                                # graph folds gives two equal chains, one with a false insertion
    for i, (m, c, n) in enumerate(anch):                        # shortcut: quadratic, fine for one gene (a few thousand anchors)
        for j in range(i):
            mj, cj, nj = anch[j]
            if mj + nj <= m and cj + nj <= c:
                v = best[j] + n - (0.5 if exon_of[j][1] == exon_of[i][0] and m - mj - nj != c - cj - nj else 0)
                if v > best[i]: best[i], prev[i] = v, j
    if not anch: return []
    i = max(range(len(anch)), key=best.__getitem__); out = []
    while i >= 0: out.append(anch[i]); i = prev[i]
    return out[::-1]

def judge(cds, bounds, seq, anch):                              # reference coding seq, exon end indexes, member locus seq, anchors -> counts
    C = collections.Counter(); C.changes = []; L = len(cds); ch = chain(anch, bounds)
    if not ch: return C, 0.0, 0.0
    proj, touched, shift, own = {}, set(), 0, []                # proj: coding index -> member base, where the member is in the reference phase
    exon = lambda c: next(i for i, e in enumerate(bounds) if c < e)
    def same_len(c0, mseq, differs=True):
        own.append(mseq)
        if shift % 3 == 0:
            for k, b in enumerate(mseq):
                proj[c0 + k] = b
                if differs and b != cds[c0 + k]: touched.add((c0 + k) // 3)
        else: C['shifted_bases'] += len(mseq)
    for i, (m, c, n) in enumerate(ch):
        if i:
            pm, pc, pn = ch[i - 1]; m1, c1 = pm + pn, pc + pn; gm, gc = m - m1, c - c1
            if exon(c1 - 1) == exon(c):                         # inside one exon: substitution or indel
                if gm == gc: same_len(c1, seq[m1:m])
                else:
                    C['frameshift' if (gm - gc) % 3 else 'inframe_indel'] += 1; own.append(seq[m1:m]); shift += gm - gc
            else:                                               # an intron of the member lies between: keep its exon ends ungapped
                ta, hb = bounds[exon(c1 - 1)] - c1, c - bounds[exon(c) - 1]
                if exon(c) - exon(c1 - 1) == 1 and gm >= ta + hb: same_len(c1, seq[m1:m1 + ta]); same_len(c - hb, seq[m - hb:m])
                else:
                    C['exon_gap'] += 1; own.append(seq[m1:m1 + min(gm, gc)])
                    if (min(gm, gc) - gc) % 3: C['frameshift'] += 1
                    shift += min(gm, gc) - gc
        same_len(c, seq[m:m + n], differs=False)
    for k in sorted(touched):                                   # the changed codons, through T
        a, b = row(cds[3 * k:3 * k + 3]), row(''.join(proj.get(3 * k + x, 'N') for x in range(3)))
        if a is None or b is None: continue
        C['synonymous' if a == b else 'nonsense' if b[20] else 'missense'] += 1
        if a != b and not b[20] and not a[20]: C.changes.append(ALPHA[a.index(1)] + ALPHA[b.index(1)])     # row 2225: the amino-acid pair of a missense change
    c0 = ch[0][1]; own = ''.join(own)[(-c0) % 3:]; first = (c0 + 2) // 3; stop = None    # the member's own walk, translated
    for k in range(len(own) // 3):
        r = row(own[3 * k:3 * k + 3])
        if r and r[20]: stop = first + k; break
    covered = sum(n for _, _, n in ch) / L
    return C, covered, (stop if stop is not None else first + len(own) // 3) / (L // 3 - 1)

def anchors(S, ref_path, cds_local, mem_path):                  # cds_local: coding intervals on the reference locus, in order
    idx, k = {}, 0                                              # reference locus position -> coding index
    for s, e in cds_local:
        for p in range(s, e): idx[p] = k; k += 1
    occ, p = collections.defaultdict(list), 0
    for n in ref_path: occ[n].append(p); p += len(S[n])
    out, m = [], 0
    for n in mem_path:
        for p in occ.get(n, ()):
            run = None
            for o in range(len(S[n]) + 1):                      # maximal runs of coding positions inside the node
                c = idx.get(p + o) if o < len(S[n]) else None
                if run and (c is None or c != run[1] + run[2]): out.append(tuple(run)); run = None
                if c is not None:
                    if run: run[2] += 1
                    else: run = [m + o, c, 1]
        m += len(S[n])
    return out

def cs_anchors(q, t, cs):                                       # cs string from coding index q, member pos t -> exact-match runs
    out = []
    for op, v in re.findall(r'([:*+~-])([0-9a-z]+)', cs):
        if op == ':': n = int(v); out.append((t, q, n)); q += n; t += n
        elif op == '*': q += 1; t += 1
        elif op == '+': q += len(v)                             # coding bases the member lacks
        elif op == '-': t += len(v)
        else: t += int(v[2:-2])                                 # intron
    return out

def pairwise(rseq, cds_local, mseq, tmpdir):                    # anchors of one member, from minimap2 (on PATH): locus against locus,
    idx, k = {}, 0                                              # so an exon end stays where the reference has it (the coding
    for a, b in cds_local:                                      # sequence alone, spliced, slides junctions by a base or two)
        for q in range(a, b): idx[q] = k; k += 1
    for n, x in (('q', rseq), ('t', mseq)): open(f'{tmpdir}/{n}.fa', 'w').write(f'>{n}\n{x}\n')
    r = subprocess.run(['minimap2', '-c', '--cs', '-x', 'asm20', '--secondary=no', f'{tmpdir}/t.fa', f'{tmpdir}/q.fa'], capture_output=True, text=True, check=True)
    out = []
    for l in r.stdout.splitlines():                             # hits on the gene's strand; the chain keeps the colinear ones
        f = l.split('\t')
        if f[4] != '+': continue
        for t, q, n in cs_anchors(int(f[2]), int(f[7]), next(x[5:] for x in f[12:] if x.startswith('cs:Z:'))):
            for a, b in cds_local:                              # the part of a run inside each coding interval
                lo, hi = max(q, a), min(q + n, b)
                if lo < hi: out.append((t + lo - q, idx[lo], hi - lo))
    return out

def annotation(gff, want):                                      # gene symbol -> biotype, {transcript: [(start0, end)]} of its CDS
    bio, cds, low = {}, collections.defaultdict(lambda: collections.defaultdict(list)), set()
    for l in (gzip.open(gff, 'rt') if gff.endswith('.gz') else open(gff)):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('gene', 'pseudogene', 'CDS'): continue
        g = re.search(r'(?:^|;)gene=([^;]+)', f[8])
        if not g or g.group(1) not in want: continue
        if f[2] == 'CDS':
            cds[g.group(1)][re.search(r'Parent=([^;]+)', f[8]).group(1)].append((int(f[3]) - 1, int(f[4])))
            if 'LOW QUALITY PROTEIN' in f[8]: low.add(g.group(1))
        else: bio[g.group(1)] = (re.search(r'gene_biotype=([^;]+)', f[8]) or [0, f[2]])[1]
    return bio, cds, low

def selftest():
    cds = 'ATGGCTGAAAAGCTTTGCTAA'                               # M A E K L C *
    assert row('TAA')[20] and row('ATG')[ALPHA.index('M')] and sum(map(sum, T)) == 64
    full = lambda s: judge(cds, [len(cds)], s, [(0, 0, len(s))] if s == cds else None)
    C, cov, frac = full(cds); assert cov == 1 and frac == 1 and not C, (C, cov, frac)
    def two(mem, a):                                            # anchors given by hand: (member pos, coding index, length)
        return judge(cds, [len(cds)], mem, a)
    C, _, frac = two('ATGGCCGAAAAGCTTTGCTAA', [(0, 0, 5), (6, 6, 15)]); assert C == {'synonymous': 1} and frac == 1, C
    C, _, _ = two('ATGGTTGAAAAGCTTTGCTAA', [(0, 0, 4), (5, 5, 16)]); assert C == {'missense': 1} and C.changes == ['AV'], (C, C.changes)
    C, _, frac = two('ATGGCTTAAAAGCTTTGCTAA', [(0, 0, 6), (7, 7, 14)]); assert C == {'nonsense': 1} and frac < 0.5, (C, frac)
    C, _, _ = two('ATGGCTGAAAGCTTTGCTAA', [(0, 0, 9), (9, 10, 11)]); assert C['frameshift'] == 1 and C['shifted_bases'] == 11, C
    C, _, _ = two('ATGGCTGAAAAGCTTGGGTGCTAA', [(0, 0, 15), (18, 15, 6)]); assert C == {'inframe_indel': 1}, C
    S = {'1': 'ATGGC', '2': 'T', '3': 'C', '4': 'GAAAAGCTTTGCTAA'}  # the graph route: a one-base bubble
    a = anchors(S, ['1', '2', '4'], [(0, 21)], ['1', '3', '4']); assert sorted(a) == [(0, 0, 5), (6, 6, 15)], a
    # a folded repeat: the member's intron starts like the next exon; the chain must not read it as an insertion
    C, _, frac = judge(cds, [9, 21], 'ATGGCTGAAAAGCnnnnAAGCTTTGCTAA', [(0, 0, 9), (9, 9, 4), (17, 9, 12)]); assert not C and frac == 1, (C, frac)
    a = cs_anchors(2, 10, ':5*ag:3+ac:2~gt100ag:4-t:1'); assert a == [(10, 2, 5), (16, 8, 3), (19, 13, 2), (121, 15, 4), (126, 19, 1)], a
    print('selftest ok')

def score(tag, files):                                          # pooled table of one species; a member in two families counts once
    seen, tab = set(), collections.Counter()
    for f in files:
        for l in open(f):
            c = l.rstrip('\n').split('\t')
            if l[0] == '#' or c[0] == 'member' or not c[0].startswith(tag + '.') or c[0] in seen: continue
            seen.add(c[0]); tab['coding' if c[1] == 'protein_coding' else 'pseudogene' if c[1].endswith('pseudogene') else 'other', c[2]] += 1
    for k in ('coding', 'pseudogene', 'other'):
        i, b, n = (tab[k, x] for x in ('intact', 'broken', 'not_comparable'))
        print(f'{tag} {k:10s} intact {i:3d}  broken {b:3d}  not comparable {n:3d}  intact share {i / (i + b) if i + b else float("nan"):.3f}')
    return tab

def main(a):
    if a == ['--selftest']: return selftest()
    if a and a[0] == 'score': return score(a[1], a[2:])
    pw = '--pairwise' in a; a = [x for x in a if x != '--pairwise']
    sp_file, cao, gdir, fam, out = a[:5]; ref = a[5] if len(a) > 5 else None
    gff = {l.split('\t')[0]: l.split('\t')[2] for l in open(sp_file) if l.strip()}
    fai = {t: dict(l.split('\t')[:2] for l in open(l0.split('\t')[1] + '.fai')) for t, l0 in ((l.split('\t')[0], l) for l in open(sp_file) if l.strip())}
    A = pickle.load(open(os.path.join(cao, 'genes.pkl'), 'rb')); S, P = gfa(os.path.join(gdir, fam, 'graph.gfa'))
    seq = {p: ''.join(S[n] for n in P[p]) for p in P}; mem = {p: p.split('.', 1) for p in P}
    ann = {t: annotation(gff[t], {A[t][g]['symbol'] for tt, g in mem.values() if tt == t}) for t in gff}
    def info(p):                                                # -> biotype, coding intervals of the longest coding transcript, on the locus path
        t, g = mem[p]; v = A[t][g]; bio, cds, low = ann[t]; ex = [x for tx in v['tx'].values() for x in tx]
        lo, hi = max(0, min(s for s, _ in ex) - 2000), min(int(fai[t][v['contig']]), max(e for _, e in ex) + 2000)
        assert hi - lo == len(seq[p]), f'{p}: locus {hi - lo} bp, path {len(seq[p])} bp'
        c = max(cds.get(v['symbol'], {}).values(), key=lambda iv: sum(e - s for s, e in iv), default=[])
        return bio.get(v['symbol'], '?') + ('(low_quality)' if v['symbol'] in low else ''), sorted((s - lo, e - lo) if v['strand'] == '+' else (hi - e, hi - s) for s, e in c)
    I = {p: info(p) for p in P}
    def frame(r):                                               # a usable reference: its coding sequence is one open frame
        loc = I[r][1]; cds = ''.join(seq[r][s:e] for s, e in loc); bounds = []; k = 0
        for s, e in loc: k += e - s; bounds.append(k)
        prot = [row(cds[i:i + 3]) for i in range(0, len(cds) - 2, 3)]
        ok = bool(cds) and len(cds) % 3 == 0 and None not in prot and prot[-1][20] and not any(q[20] for q in prot[:-1])
        return (loc, cds, bounds) if ok else None
    F = {r: frame(r) for r in ([ref] if ref else P) if I[r][0] == 'protein_coding' or ref}
    F = {r: v for r, v in F.items() if v}
    if not F: sys.exit('no member with an open annotated coding sequence')
    D = {(a.replace('|', '.'), b.replace('|', '.')): n / d for (a, b), (n, d) in copy_age.distances(os.path.join(cao, fam, 'pairs.paf')).items() if d}
    rows, tab = [], collections.Counter(); tmpdir = tempfile.mkdtemp(dir=os.path.dirname(os.path.abspath(out)))
    for p in sorted(P):
        near = sorted((D[p, r], r) for r in F if r != p and (p, r) in D) if not ref else [(0, ref)]
        if not near: tab['no_reference'] += 1; continue
        r = near[0][1]; loc, cds, bounds = F[r]
        C, cov, frac = judge(cds, bounds, seq[p], pairwise(seq[r], loc, seq[p], tmpdir) if pw else anchors(S, P[r], loc, P[p]))
        call = 'not_comparable' if cov < 0.5 else 'intact' if cov >= 0.9 and C['shifted_bases'] <= 0.05 * len(cds) and frac >= 0.95 else 'broken'
        kind = 'coding' if I[p][0] == 'protein_coding' else 'coding_low_quality' if 'low_quality' in I[p][0] else 'pseudogene' if 'pseudo' in I[p][0] else 'other'
        tab[kind, call] += 1
        rows.append([p, I[p][0], call, r, f'{near[0][0]:.4f}', f'{sum(e - s for s, e in I[p][1]) / len(cds):.2f}', f'{cov:.3f}', f'{frac:.3f}'] + [C[x] for x in ('synonymous', 'missense', 'nonsense', 'frameshift', 'inframe_indel', 'exon_gap', 'shifted_bases')] + [','.join(C.changes) or '.'])
    for n in os.listdir(tmpdir): os.remove(f'{tmpdir}/{n}')
    os.rmdir(tmpdir); tmp = f'{out}.tmp.{os.getpid()}'
    with open(tmp, 'w') as f:
        f.write(f'# family {fam}  reference: {ref or "the nearest other protein-coding member (copy_age distance)"}\n')
        f.write('member\tbiotype\tcall\treference\tdistance\town_cds\tcovered\tprotein_before_stop\tsynonymous\tmissense\tnonsense\tframeshift\tinframe_indel\texon_gap\tshifted_bases\tmissense_changes\n')
        for r in rows: f.write('\t'.join(map(str, r)) + '\n')
    os.replace(tmp, out)
    print(f'{fam}: {len(P)} members, {len(F)} usable references, {tab["no_reference"]} members without one')
    for kind in ('coding', 'coding_low_quality', 'pseudogene', 'other'):
        print(f'  {kind:18s} intact {tab[kind, "intact"]:3d}  broken {tab[kind, "broken"]:3d}  not comparable {tab[kind, "not_comparable"]:3d}')

if __name__ == '__main__': main(sys.argv[1:])
