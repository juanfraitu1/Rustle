#!/usr/bin/env python3
"""Description (2026-12-04, step 4 of the RNA-to-protein goal, no register row): the protein family rule of Yoo 2025 /
Makova 2024 run on the proteins of tools/transcript_proteins.py, set against the RNA families of the same run.

    protein_families.py PREFIX OUT [THREADS]        (PREFIX.gtf / .faa / .tsv of transcript_proteins.py; blastp on PATH)

Unit = transcripts whose coding regions share bases on the same strand (single linkage): one gene, however many
gene_ids the assembly gave it (a gene_id as the unit made 8 of 20 sampled "protein families" one gene with itself).
A unit with a transcript in a locus of an RNA family (the clusters table) is that locus. Its protein = the longest
among its transcripts. Edge = a blastp hit (e <= 1e-5) of >= 50 % identity whose alignment covers >= 35 % of the
longer protein; protein family = connected component (single linkage, as Yoo's transitive closure).
Reported twice: proteins of every frame source, and without `open_frame` (many are chance frames of non-coding RNA).
shortcut: one HSP per pair (the best), not chained HSPs; a pair that only passes over several HSPs is missed.
PF_ALIGN=sw (row 2195, opt-in): no blastp. Every pair of proteins is aligned by exact Smith-Waterman (parasail, BLOSUM62,
gap 11 / 1; no seeds, no database, no e-value); a pair is written when its score is >= PF_SW_SCORE (112 = the raw score
that an e-value of 1e-5 means for 400 residues against 6 million) and then meets the same identity and cover rule.
PF_IDENT = the identity floor in percent (50 = Yoo's rule).
Row 2196, with PF_ALIGN=sw: PF_MATRIX = name,open,extend (blosum62,11,1; any matrix of parasail: blosum45, pam250, ...);
PF_MEASURE=similar counts a position as agreeing when its substitution scores above zero in the matrix (a conservative
change), in place of identity; PF_SW_SCORE=decoy sets the score floor from the data: the lowest score that at most one
in a million pairs of a protein with a REVERSED protein reaches (works for any matrix, no statistics table).
Row 2240 (opt-in): PF_SW_SCALE=x lowers the floor for short proteins to x times the shorter protein's length (never above
PF_SW_SCORE): a pair of 100-residue proteins cannot reach a floor set for 400."""
import sys, os, re, subprocess, collections
IDENT = float(os.environ.get('PF_IDENT', '50'))
MASK_BED = os.environ.get('PF_MASK_BED'); MASK = float(os.environ.get('PF_MASK', '0.5'))   # row 2231: transposable-element intervals; a coding sequence with this share of its bases inside them gets no protein unit (off without the file)
MAX = int(os.environ.get('PF_MAX', '0'))   # row 2229: a family above this many units is split (0 = off)
COVER = float(os.environ.get('PF_COVER', '0.35'))   # row 2166: share of the longer protein the alignment must cover (0.35 = Yoo's rule)
# row 2291 (opt-in; PF_SHORT_AA unset or 0 = off): a pair with a protein under PF_SHORT_AA residues is linked only at PF_SHORT_IDENT percent
# over PF_SHORT_COVER of the longer protein, and its score floor is PF_SHORT_SCALE per residue of the shorter (never above PF_SW_SCORE)
SHORT = int(os.environ.get('PF_SHORT_AA', '0')); S_IDENT = float(os.environ.get('PF_SHORT_IDENT', '60')); S_COVER = float(os.environ.get('PF_SHORT_COVER', '0.70')); S_SCALE = float(os.environ.get('PF_SHORT_SCALE', '0.8'))

def linked(pid, n, ql, sl):
    if SHORT and min(ql, sl) < SHORT: return pid >= S_IDENT and n >= S_COVER * max(ql, sl)
    return pid >= IDENT and n >= COVER * max(ql, sl)

_S = None; _LO = None
def _mat():
    import parasail
    m, o, e = (os.environ.get('PF_MATRIX') or 'blosum62,11,1').split(','); return getattr(parasail, m), int(o), int(e)

def _decoy(i):                                                  # score histogram of one protein against all reversed ones
    import parasail
    M, o, e = _mat(); p = parasail.profile_create_sat(_S[i][1], M); h = collections.Counter()
    for _, s in _S[i + 1:]: h[parasail.sw_striped_profile_sat(p, s[::-1], o, e).score] += 1
    return h

def _sw(i):                                                     # one protein against all later ones, exact
    import parasail
    M, o, e = _mat(); q = _S[i][1]; p = parasail.profile_create_sat(q, M); out = []; sim = os.environ.get('PF_MEASURE') == 'similar'
    sc = float(os.environ.get('PF_SW_SCALE', '0'))   # row 2240 (opt-in): floor = this x the shorter protein's length, never above PF_SW_SCORE
    for name, s in _S[i + 1:]:
        if SHORT and min(len(q), len(s)) < SHORT:
            if parasail.sw_striped_profile_sat(p, s, o, e).score < min(_LO, S_SCALE * min(len(q), len(s))): continue
        elif parasail.sw_striped_profile_sat(p, s, o, e).score < (min(_LO, sc * min(len(q), len(s))) if sc else _LO): continue
        r = parasail.sw_stats_striped_sat(q, s, o, e, M); x = f'{100 * (r.similar if sim else r.matches) / r.length:.2f}\t{r.length}'
        out.append(f'{_S[i][0]}\t{name}\t{x}\t{len(q)}\t{len(s)}\n{name}\t{_S[i][0]}\t{x}\t{len(s)}\t{len(q)}\n')
    return ''.join(out)

def _init(S, lo):
    global _S, _LO
    _S, _LO = S, lo

def sw_table(faa, table, threads):
    import multiprocessing
    S, k = [], None
    for l in open(faa):
        if l[0] == '>': S.append([l[1:].strip(), ''])
        else: S[-1][1] += l.strip()
    S = [(n, s.replace('.', 'X').replace('*', 'X')) for n, s in S if s]; lo = os.environ.get('PF_SW_SCORE', '112')
    if lo == 'decoy':
        h = collections.Counter()
        with multiprocessing.Pool(int(threads), _init, (S, 0)) as pool:
            for c in pool.imap_unordered(_decoy, range(len(S)), chunksize=8): h.update(c)
        allow = sum(h.values()) / 1e6; above = 0; lo = max(h, default=0) + 1
        for sc in sorted(h, reverse=True):                      # the lowest floor that at most one decoy pair in a million reaches
            if above + h[sc] > allow: break
            above += h[sc]; lo = sc
        print(f'decoy floor: score >= {lo} ({sum(h.values())} reversed pairs, {above} at or above it)')
    with multiprocessing.Pool(int(threads), _init, (S, int(lo))) as pool, open(table + '.tmp', 'w') as o:
        for chunk in pool.imap(_sw, range(len(S)), chunksize=8): o.write(chunk)   # in order: the kept table is the same from run to run
    os.replace(table + '.tmp', table)

def split(U, E, th, mx, step=5):
    """Pieces of the unit set U no larger than mx: links (E: unit pair -> identity in percent) under a rising bar th are dropped."""
    par = {u: u for u in U}
    def find(u):
        while par[u] != u: par[u] = par[par[u]]; u = par[u]
        return u
    for (x, y), p in E.items():
        if p >= th and x in par and y in par: par[find(x)] = find(y)
    G = collections.defaultdict(set)
    for u in U: G[find(u)].add(u)
    out = []
    for P in G.values():
        out += [P] if len(P) <= mx else [{u} for u in P] if th >= 100 else split(P, {k: v for k, v in E.items() if k[0] in P and k[1] in P}, th + step, mx, step)
    return out

def label(ts, top, own, tc):
    """Unit name of each transcript of one stretch of overlapping coding pieces: the stretch's commonest stage locus. A
    transcript whose coding pieces lie outside that locus does not take its name (DEFAULT, user 2026-12-09, row 2237;
    PF_UNIT_OWN=0 = the old naming): a neighbouring gene chained in by a read-through transcript otherwise gives the locus
    its protein (CYP3A7 named as a zinc finger)."""
    if not top: return {t: 'gene|' + min(ts) for t in ts}
    if os.environ.get('PF_UNIT_OWN') == '0': return {t: top for t in ts}
    s, e = map(int, top.rsplit(':', 1)[1].split('-')); out = [t for t in ts if not any(a <= e and b >= s for a, b in tc[t])]
    far = [t for t in out if own.get(t, top) == top]   # shortcut: all outside transcripts without a stage locus share one unit, split by place if two genes show up there
    return {t: top if t not in out else own[t] if t not in far else 'gene|' + min(far) for t in ts}

def every_protein(ts, seq, unit):                               # row 2281: transcript -> unit for every distinct protein of a unit that is not inside a longer one of that unit
    kept = collections.defaultdict(list); more = {}
    for t in sorted(ts, key=lambda t: (-len(seq[t]), t)):
        if not any(seq[t] in s for s in kept[unit[t]]): kept[unit[t]].append(seq[t]); more[t] = unit[t]
    return more

def apart(ts, tc):
    """Of the transcripts ts (longest protein first), the first and every later one whose coding pieces share no base with
    one already kept: two genes that a read-through transcript chained into one unit each keep their protein."""
    keep = []
    for t in ts:
        if not any(a < d and c < b for k in keep for a, b in tc[t] for c, d in tc[k]): keep.append(t)
    return keep

def main(prefix, out, threads='8'):
    fam = {}; src = {}
    for l in list(open(prefix + '.tsv'))[1:]:
        x = l.rstrip('\n').split('\t'); fam[x[0]] = (x[1], x[2])
    unit = {}; cds = collections.defaultdict(list); par = {}
    def find(u):
        while par.setdefault(u, u) != u: par[u] = par[par[u]]; u = par[u]
        return u
    for l in open(prefix + '.gtf'):
        f = l.split('\t')
        if len(f) < 9: continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'transcript': src[t] = re.search(r'frame_source "([^"]+)"', f[8]).group(1)
        elif f[2] == 'CDS': cds[f[0], f[6]].append((int(f[3]), int(f[4]), t))
    for v in cds.values():                                      # sweep: coding pieces that overlap join their transcripts
        v.sort(); end, cur = -1, None
        for a, b, t in v:
            if a <= end: par[find(t)] = find(cur)
            else: cur = t; find(t)                           # row 2199: a transcript alone in its stretch is a unit too
            end = max(end, b) if a <= end else b
    comp = collections.defaultdict(list)
    for t in list(par): comp[find(t)].append(t)
    tc = collections.defaultdict(list)
    for v in cds.values():
        for a, b, t in v: tc[t].append((a, b))
    for r, ts in comp.items():
        loci = collections.Counter(fam[t][0] + '|' + fam[t][1] for t in ts if t in fam)
        unit.update(label(ts, loci.most_common(1)[0][0] if loci else None, {t: fam[t][0] + '|' + fam[t][1] for t in ts if t in fam}, tc))
    with open(out + '.units.tsv', 'w') as o:
        for t, u in unit.items(): o.write(f'{t}\t{u}\n')
    seq, k = collections.defaultdict(str), None
    for l in open(prefix + '.faa'):
        if l[0] == '>': k = l[1:].split()[0]
        else: seq[k] += l.strip().rstrip('.*')
    masked = set()
    if MASK_BED:
        import bisect
        iv = collections.defaultdict(list); low = collections.Counter(); tot = collections.Counter()
        for l in open(MASK_BED):
            f = l.split('\t'); iv[f[0]].append((int(f[1]), int(f[2])))
        for c, v in iv.items():                                 # merged, so a base counts once
            v.sort(); m = [list(v[0])]
            for a, b in v[1:]:
                if a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
                else: m.append([a, b])
            iv[c] = m
        st = {c: [a for a, _ in v] for c, v in iv.items()}
        for (c, _), v in cds.items():
            for a, b, t in v:
                tot[t] += b - a + 1; k = max(0, bisect.bisect_right(st.get(c, []), a - 1) - 1)
                while c in iv and k < len(iv[c]) and iv[c][k][0] < b: low[t] += max(0, min(b, iv[c][k][1]) - max(a - 1, iv[c][k][0])); k += 1
        masked = {t for t in tot if low[t] >= MASK * tot[t]}
        with open(out + '.masked.tsv', 'w') as o:
            for t in sorted(tot): o.write(f'{t}\t{low[t] / max(1, tot[t]):.3f}\n')
        print(f'coding sequences with >= {MASK:g} of their bases in transposable elements, left out: {len(masked)} of {len(tot)}')
    every = []
    best = {}                                                   # unit -> its transcript with the longest protein, per source set
    for t, s in seq.items():
        if t not in unit or t in masked: continue
        every.append(t)
        for tag in ('all', 'no_open'):
            if tag == 'no_open' and src[t] == 'open_frame': continue
            if len(s) > len(seq.get(best.get((tag, unit[t])), '')): best[tag, unit[t]] = t
    if os.environ.get('PF_UNIT_SPLIT') == '1':                  # row 2239 (opt-in): a unit that holds two genes keeps a protein for each
        mem = collections.defaultdict(list)
        for t in seq:
            if t in unit and t not in masked: mem[unit[t]].append(t)
        for (tag, u), t0 in list(best.items()):
            for k, t in enumerate(apart([t0] + sorted((t for t in mem[u] if t != t0 and (tag == 'all' or src[t] != 'open_frame')), key=lambda t: (-len(seq[t]), t)), tc)[1:], 2): best[tag, f'{u}#{k}'] = t
    ts = sorted({t for t in best.values()})
    more = every_protein(every, seq, unit) if os.environ.get('PF_UNIT_PROTEINS') == 'all' else {}   # row 2281 (opt-in): every distinct protein of a unit is aligned, a pair of units takes its best pair of proteins
    ts = sorted(set(ts) | set(more))
    with open(out + '.faa', 'w') as o:
        for t in ts: o.write(f'>{t}\n{seq[t]}\n')
    hits = out + ('.sw.tsv' if os.environ.get('PF_ALIGN') == 'sw' else '.blastp.tsv')
    if hits.endswith('.sw.tsv'):
        if not os.path.exists(hits): sw_table(out + '.faa', hits, threads)
    elif not os.path.exists(out + '.blastp.tsv'):
        subprocess.run(['makeblastdb', '-in', out + '.faa', '-dbtype', 'prot', '-out', out + '_db'], check=True, stdout=subprocess.DEVNULL)
        subprocess.run(['blastp', '-query', out + '.faa', '-db', out + '_db', '-evalue', '1e-5', '-num_threads', threads, '-outfmt', '6 qseqid sseqid pident length qlen slen', '-out', out + '.blastp.tmp'], check=True)
        os.replace(out + '.blastp.tmp', out + '.blastp.tsv')
        import glob
        for f in glob.glob(out + '_db.*'): os.remove(f)      # the BLAST database is read once (speed audit 2026-12-07)
    edges = set(); wt = {}; pidv = {}
    for l in open(hits):
        q, s, pid, n, ql, sl = l.split('\t')
        if q != s and linked(float(pid), int(n), int(ql), int(sl)): edges.add((q, s))
        if (q, s) in edges: pidv[q, s] = max(pidv.get((q, s), 0), float(pid))
        if (q, s) in edges: wt[q, s] = max(wt.get((q, s), 0), float(pid) / 100 * int(n) / max(int(ql), int(sl)))
    rna = collections.defaultdict(set)
    for t, (f, loc) in fam.items(): rna[f].add(f + '|' + loc)
    for tag in ('all', 'no_open'):
        rep = {u: t for (g, u), t in best.items() if g == tag}; of = {t: u for u, t in rep.items()}; par = {u: u for u in rep}
        of.update((t, u) for t, u in more.items() if u in rep and (tag == 'all' or src[t] != 'open_frame'))
        def find(u):
            while par[u] != u: par[u] = par[par[u]]; u = par[u]
            return u
        if os.environ.get('PF_CLUSTER') == 'mcl':   # row 2167: the stage's clustering instead of components
            sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench')); import mcl_port
            E = {}
            for (q, s2), w in wt.items():
                if q in of and s2 in of and of[q] != of[s2]: k = tuple(sorted((of[q], of[s2]))); E[k] = max(E.get(k, 0), w)
            for cl in mcl_port.mcl(E, inflation=float(os.environ.get('PF_INFLATION', '2.0'))):   # row 2236
                for u in cl: par[u] = cl[0]
            edges_used = ()
        else: edges_used = edges
        for q, s in edges_used:
            if q in of and s in of: par[find(of[q])] = find(of[s])
        comp = collections.defaultdict(set)
        for u in rep: comp[find(u)].add(u)
        if MAX and any(len(U) > MAX for U in comp.values()):
            E = {}
            for (q, s2), v in pidv.items():
                if q in of and s2 in of and of[q] != of[s2]: k = (of[q], of[s2]); E[k] = max(E.get(k, 0), v)
            for U in [U for U in comp.values() if len(U) > MAX]:
                P = split(U, E, IDENT + 5, MAX); print(f'  family of {len(U)} units split into {len(P)} pieces, largest {max(map(len, P))}, {sum(len(x) > 1 for x in P)} with two or more')
                for x in P:
                    r = min(x)
                    for u in x: par[u] = r
            comp = collections.defaultdict(set)
            for u in rep: comp[find(u)].add(u)
        c = collections.Counter(); extra = collections.Counter()
        for f, L in rna.items():
            P = [u for u in L if u in rep]
            if len(L) < 2: c['RNA family with one transcribed locus'] += 1; continue
            if len(P) < 2: c['fewer than two loci with a protein: cannot be compared'] += 1; continue
            roots = collections.Counter(find(u) for u in P); n = roots.most_common(1)[0][1]
            c['all its protein loci in one protein family' if n == len(P) else 'some of its protein loci linked, not all' if n > 1 else 'no two of its protein loci linked'] += 1
            c['pairs of loci, both with a protein'] += len(P) * (len(P) - 1) // 2; c['of them in one protein family'] += sum(v * (v - 1) // 2 for v in roots.values())
        for r, U in comp.items():
            if len(U) < 2: continue
            fs = {u.split('|')[0] for u in U}; g = 'gene' in fs; fs.discard('gene')
            extra['protein families (two or more units)'] += 1
            extra['  inside one RNA family' if len(fs) == 1 and not g else '  one RNA family plus genes outside any' if len(fs) == 1 else '  joining two or more RNA families' if fs else '  only genes outside any RNA family'] += 1
        print(f'== proteins: {tag}; units with a protein {len(rep)}, RNA families {len(rna)}')
        for k, v in list(c.items()) + list(extra.items()): print(f'  {v:7d}  {k}')
        with open(f'{out}.{tag}.tsv', 'w') as o:
            o.write('unit\tprotein_family\ttranscript\tprotein_aa\tframe_source\n')
            name = {r: min(U) for r, U in comp.items()}   # row 2392: a family is named by its first unit, not by the union-find root (which changed from run to run)
            for u, t in sorted(rep.items()): o.write(f'{u}\t{name[find(u)]}\t{t}\t{len(seq[t])}\t{src[t]}\n')

def selftest():
    global SHORT
    assert linked(55, 40, 100, 110) and not linked(45, 40, 100, 110) and not linked(55, 30, 100, 110)   # unset: the rule as before, whatever the lengths
    assert linked(55, 30, 60, 80)
    SHORT = 100; assert not linked(55, 60, 60, 80) and not linked(65, 50, 60, 80) and linked(65, 56, 60, 80) and linked(55, 40, 100, 110); SHORT = 0
    import tempfile
    assert every_protein('abcd', {'a': 'MKTAYI', 'b': 'KTAY', 'c': 'MKTAYL', 'd': 'MKTAYI'}, dict.fromkeys('abcd', 'u')) == {'a': 'u', 'c': 'u'}
    tc = {'in': [(100, 200)], 'far': [(900, 950)], 'other': [(900, 950)]}; own = {'in': 'F|c:50-300', 'other': 'G|c:800-990'}
    assert label(['in', 'far', 'other'], 'F|c:50-300', own, tc) == {'in': 'F|c:50-300', 'far': 'gene|far', 'other': 'G|c:800-990'}
    assert apart(['in', 'far', 'other'], {'in': [(100, 200)], 'far': [(150, 300)], 'other': [(900, 950)]}) == ['in', 'other']
    os.environ['PF_UNIT_OWN'] = '0'; assert label(['in', 'far', 'other'], 'F|c:50-300', own, tc) == dict.fromkeys(['in', 'far', 'other'], 'F|c:50-300'); del os.environ['PF_UNIT_OWN']
    a = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERAIAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELGHAGLNGDILVWNPVLEDAFELSSMGIRVDADTLKHQLALTGDEDRLELEWHQALLRGEMPQTIGGGIGQSRLTMLLLQLPHIGQVQAGVWPAAVRESVPSLL'
    b = a[:150] + a[150:].replace('L', 'I').replace('E', 'D'); c = 'GSGSGSPPPPWWWWHHHHCCCC' * 12
    with tempfile.TemporaryDirectory() as d:
        open(d + '/x.faa', 'w').write(f'>a\n{a}\n>b\n{b}\n>c\n{c}\n'); sw_table(d + '/x.faa', d + '/x.sw.tsv', 2)
        rows = [l.split('\t') for l in open(d + '/x.sw.tsv')]
    assert {(r[0], r[1]) for r in rows} == {('a', 'b'), ('b', 'a')} and float(rows[0][2]) > 70 and int(rows[0][3]) >= 300, rows
    os.environ.update(PF_MEASURE='similar', PF_MATRIX='blosum45,15,2', PF_SW_SCORE='decoy')
    with tempfile.TemporaryDirectory() as d:
        open(d + '/x.faa', 'w').write(f'>a\n{a}\n>b\n{b}\n>c\n{c}\n'); sw_table(d + '/x.faa', d + '/x.sw.tsv', 2)
        sim = [l.split('\t') for l in open(d + '/x.sw.tsv')]
    assert {(r[0], r[1]) for r in sim} == {('a', 'b'), ('b', 'a')} and float(sim[0][2]) > float(rows[0][2]), (sim, rows)   # L>I, E>D are conservative
    with tempfile.TemporaryDirectory() as d:                    # row 2199: a gene with one coding transcript keeps its unit
        os.environ.update(PF_ALIGN='sw', PF_MEASURE='', PF_MATRIX='', PF_SW_SCORE='112')
        g = lambda t, s0: f'c\tx\ttranscript\t{s0}\t{s0 + 999}\t.\t+\t.\ttranscript_id "{t}"; frame_source "open_frame";\nc\tx\tCDS\t{s0}\t{s0 + 999}\t.\t+\t.\ttranscript_id "{t}";\n'
        open(d + '/p.gtf', 'w').write(g('t1', 1) + g('t2', 5000) + g('t3', 5100)); open(d + '/p.tsv', 'w').write('transcript\tfamily\tlocus\n')
        open(d + '/p.faa', 'w').write(f'>t1\n{a}\n>t2\n{b}\n>t3\n{b[:200]}\n')
        import io, contextlib
        with contextlib.redirect_stdout(io.StringIO()): main(d + '/p', d + '/o', '2')
        u = dict(l.split()[:2] for l in open(d + '/o.units.tsv')); r = [l.split('\t') for l in list(open(d + '/o.all.tsv'))[1:]]
    assert set(u) == {'t1', 't2', 't3'} and u['t2'] == u['t3'] != u['t1'] and len(r) == 2 and len({x[1] for x in r}) == 1, (u, r)
    E = {(f'u{i}', f'u{i + 1}'): 90 for i in range(3)}; E['u3', 'u4'] = 52; E.update({(f'u{i}', f'u{i + 1}'): 80 for i in range(4, 6)})
    P = sorted(map(sorted, split({f'u{i}' for i in range(7)}, E, 55, 4)))   # the weak link goes, both pieces fit
    assert P == [['u0', 'u1', 'u2', 'u3'], ['u4', 'u5', 'u6']], P
    assert max(map(len, split({f'u{i}' for i in range(7)}, E, 55, 2))) <= 2
    with tempfile.TemporaryDirectory() as d:                    # row 2231: an open frame in masked sequence gets no unit
        import io, contextlib
        open(d + '/te.bed', 'w').write('c\t0\t600\tLINE\nc\t500\t1000\tLINE\n')
        g = lambda t, s0: f'c\tx\ttranscript\t{s0}\t{s0 + 899}\t.\t+\t.\ttranscript_id "{t}"; frame_source "open_frame";\nc\tx\tCDS\t{s0}\t{s0 + 899}\t.\t+\t.\ttranscript_id "{t}";\n'
        open(d + '/p.gtf', 'w').write(g('t1', 1) + g('t2', 3000)); open(d + '/p.tsv', 'w').write('transcript\tfamily\tlocus\n'); open(d + '/p.faa', 'w').write(f'>t1\n{a}\n>t2\n{b}\n')
        global MASK_BED; MASK_BED = d + '/te.bed'
        with contextlib.redirect_stdout(io.StringIO()): main(d + '/p', d + '/o', '2')
        assert open(d + '/o.masked.tsv').read().split()[:2] == ['t1', '1.000'], open(d + '/o.masked.tsv').read()
        MASK_BED = None; r = [l.split('\t')[2] for l in list(open(d + '/o.all.tsv'))[1:]]
    assert r == ['t2'], r
    assert len(split({'a', 'b', 'c'}, {('a', 'b'): 100, ('b', 'c'): 100}, 55, 2)) == 3   # identical and too many: dissolved
    print('protein_families selftest ok')

if __name__ == '__main__': selftest() if sys.argv[1:] == ['--selftest'] else main(*sys.argv[1:])
