#!/usr/bin/env python3
"""Register 2279: introns for a copy without transcripts from ANOTHER copy's curated RefSeq model, against the routes of
register 2277 (junctions carried through the family graph; re-splicing of the source's assembled isoforms). Reads the
family folders of `silent_copies.py build` and writes nothing into them.

    annotated_source.py place PANEL_DIR GENOME.fa.fai ANNOTATION.gff OUT_DIR [THREADS]   (minimap2, miniprot; liftoff when on PATH)
    annotated_source.py score PANEL_DIR OUT_DIR
    annotated_source.py --selftest                                                       (pixi `graph` env, as silent_copies.py)

place: per locus of PANEL_DIR/panel.tsv its curated models (NM_ / NR_ of the annotation that overlap the locus on its
strand, exons and coding segments cut to the locus window, in locus coordinates) -> OUT_DIR/FAMILY/models.tsv. Then
every model of every copy against every OTHER copy's bare sequence -> OUT_DIR/FAMILY/annot.tsv.gz:
  dna      the model's spliced sequence (two exons or more), `minimap2 -c -x splice --secondary=no` (as resplice.py)
  protein  the translation of an NM_ model's coding segments (frame from the annotation's phase, up to the first stop,
           no length minimum), `miniprot` with default settings
  liftoff  Liftoff with default settings, the source's locus and models as reference, the target's sequence as
           target; only from the two sources chosen below (description)
score: targets as register 2277 (a copy with a truth and another spliced copy): hidden = its own transcripts are not
read, silent = it has none, genome = a silent copy found in the genome (register 2278, locus G*). Per target ONE source
among the other copies that carry a curated model with an intron:
  a  the one sharing most graph bases with the target     b  the one with the highest locus-to-locus DNA identity
A target with no such copy gets no intron. Beside them, unchanged from register 2277 with its own source (the graph's
nearest spliced copy): `graph` (junctions carried by position), `iso_dna`, `iso_protein` (its assembled isoforms).
Two truths: curated = the target's curated introns (truth.introns.tsv); assembled = the introns of a hidden target's
own assembled transcripts. No method reads either. The target's own model only classes the curated truth introns:
coding = inside the coding span of one of its NM_ models, untranslated = the rest."""
import sys, os, re, csv, gzip, shutil, collections, subprocess, tempfile
from multiprocessing.pool import ThreadPool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
import graph_compare as C, silent_copies as SC, resplice as RS, graph_names as N
ARMS = ('graph', 'iso_dna', 'iso_protein', 'ann_dna_a', 'ann_protein_a', 'ann_dna_b', 'ann_protein_b', 'liftoff_a', 'liftoff_b')
ANN = ARMS[3:]

def models(gff):                                                # -> {(chrom, strand): [(id, exons, coding segments with phase)]}
    E, D = collections.defaultdict(list), collections.defaultdict(list)
    for l in (gzip.open(gff, 'rt') if gff.endswith('.gz') else open(gff)):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] not in ('exon', 'CDS'): continue
        m = re.search(r'(?:^|;)Parent=(?:rna-)?(N[MR]_\d+\.\d+(?:_\d+)?)(?:;|$)', f[8])
        if not m: continue
        k = (f[0], f[6], m.group(1))
        if f[2] == 'exon': E[k].append((int(f[3]) - 1, int(f[4])))
        else: D[k].append((int(f[3]) - 1, int(f[4]), int(f[7]) if f[7] in ('0', '1', '2') else 0))
    out = collections.defaultdict(list)
    for (c, st, t), ex in E.items(): out[c, st].append((t, sorted(ex), sorted(D.get((c, st, t), []))))
    return out

def to_local(ex, cds, st, wa, wb):                              # genome exons / coding segments -> locus coordinates, cut to the window; frame offset
    loc = (lambda s, e: (s - wa, e - wa)) if st == '+' else (lambda s, e: (wb - e, wb - s)); n = wb - wa
    lex = sorted((max(s, 0), min(e, n)) for s, e in (loc(s, e) for s, e in ex) if s < n and e > 0)
    seg = sorted(loc(s, e) + (ph,) for s, e, ph in cds); kept, off, cum = [], 0, -seg[0][2] if seg else 0
    for s, e, _ in seg:                                         # transcript order; cum = coding bases before this segment minus the first phase
        cs, ce = max(s, 0), min(e, n)
        if cs < ce:
            if not kept: off = (-(cum + cs - s)) % 3
            kept.append((cs, ce))
        cum += e - s
    return lex, kept, off

def translate(seq, kept, off):
    nt = ''.join(seq[s:e] for s, e in kept)[off:]
    return ''.join(N.CODE.get(nt[i:i + 3], 'X') for i in range(0, len(nt) - 2, 3)).split('*')[0]

def local_models(rows, fai, M, seq):                            # panel rows of one family -> {copy: {model: (exons, coding segments, protein)}}
    out = {}
    for r in rows:
        c, st, a, b = r['chrom'], r['strand'], int(r['start']), int(r['end']); wa, wb = max(0, a - SC.PAD), min(fai[c], b + SC.PAD); tag = f"HSA.{r['locus']}"
        if tag not in seq: continue
        assert len(seq[tag]) == wb - wa, (tag, len(seq[tag]), wb - wa)
        for t, ex, cds in M.get((c, st), ()):
            if ex[0][0] >= b or ex[-1][1] <= a: continue
            lex, kept, off = to_local(ex, cds, st, wa, wb)
            if lex: out.setdefault(tag, {})[t] = (lex, kept, translate(seq[tag], kept, off) if kept and t.startswith('NM_') else '')
    return out

introns_of = lambda ex: {(p[1], q[0]) for p, q in zip(ex, ex[1:])}
def carriers(L): return {c for c, m in L.items() if any(len(ex) > 1 for ex, _, _ in m.values())}   # copies with a curated model that has an intron

def choose(G, idn, t, cur):                                     # -> source a (most graph bases shared), source b (highest DNA identity)
    pool = [o for o in G.copies if o != t and o in cur]; cand = [o for o in pool if frozenset((t, o)) in idn]
    return (max(pool, key=lambda o: (G.share(t, o), o)) if pool else None), (max(cand, key=lambda o: (idn[frozenset((t, o))], o)) if cand else None)

def liftoff_pair(w, s, sseq, ms, t, tseq):                      # -> [(model, introns)] of the source's models lifted to the target, None when Liftoff fails
    d = tempfile.mkdtemp(dir=w)
    try:
        open(d + '/src.fa', 'w').write(f'>src\n{sseq}\n'); open(d + '/tgt.fa', 'w').write(f'>tgt\n{tseq}\n')
        with open(d + '/src.gff3', 'w') as f:
            f.write('##gff-version 3\n')
            for i, (m, (ex, _, _)) in enumerate(sorted(ms.items())):
                f.write(f'src\tx\tgene\t{ex[0][0] + 1}\t{ex[-1][1]}\t.\t+\t.\tID=g{i}\nsrc\tx\tmRNA\t{ex[0][0] + 1}\t{ex[-1][1]}\t.\t+\t.\tID={m};Parent=g{i}\n')
                for a, b in ex: f.write(f'src\tx\texon\t{a + 1}\t{b}\t.\t+\t.\tParent={m}\n')
        r = subprocess.run(['liftoff', '-g', 'src.gff3', '-o', 'out.gff3', '-u', 'unmapped.txt', '-dir', 'inter', 'tgt.fa', 'src.fa'], cwd=d, capture_output=True, text=True)
        if r.returncode or not os.path.exists(d + '/out.gff3'): return None
        E = collections.defaultdict(list)
        for l in open(d + '/out.gff3'):
            f = l.rstrip('\n').split('\t')
            if len(f) > 8 and f[2] == 'exon' and f[6] == '+': E[re.search(r'Parent=([^;]+)', f[8]).group(1)].append((int(f[3]) - 1, int(f[4])))
        return [(m, introns_of(sorted(ex))) for m, ex in sorted(E.items())]
    finally: shutil.rmtree(d, ignore_errors=True)

def place_family(d, L, out, threads=8):                         # d: family folder of silent_copies.py; L: local models; out: my folder
    os.makedirs(out, exist_ok=True); seq = C.fasta(os.path.join(d, 'loci.fa'))
    with open(os.path.join(out, 'models.tsv'), 'w') as f:
        f.write('locus\tmodel\textra_copy\texons\tintrons\tcoding_start\tcoding_end\tprotein_aa\n')
        for c in sorted(L):
            for m, (ex, kept, pr) in sorted(L[c].items()):
                f.write(f"{c}\t{m}\t{int(bool(re.search(r'_[0-9]+$', m.split('.')[-1])))}\t{len(ex)}\t{','.join(f'{a}-{b}' for a, b in sorted(introns_of(ex)))}\t{kept[0][0] if kept else ''}\t{kept[-1][1] if kept else ''}\t{len(pr)}\n")
    dna = {f'{c}|{m}': ''.join(seq[c][s:e] for s, e in ex) for c in L for m, (ex, _, _) in L[c].items() if len(ex) > 1}
    prot = collections.defaultdict(list)                        # identical proteins of one copy are aligned once
    for c in L:
        for m, (_, _, pr) in L[c].items():
            if pr: prot[c, pr].append(f'{c}|{m}')
    P = list(prot); targets = list(seq); G = C.Graph(d); idn = SC.identities(d); cur = carriers(L); truth = SC.read_truth(d); nfail = 0
    with tempfile.TemporaryDirectory(dir=out) as w:
        def one(j):
            t = targets[j]; ref = f'{w}/t{j}.fa'; open(ref, 'w').write(f'>{t}\n{seq[t]}\n'); rows = []
            q = {k: v for k, v in dna.items() if k.split('|')[0] != t}; p = [i for i, (c, _) in enumerate(P) if c != t]
            if q:
                open(f'{w}/q{j}.fa', 'w').write(''.join(f'>{k}\n{v}\n' for k, v in q.items()))
                r = subprocess.run(['minimap2', '-c', '-x', 'splice', '--secondary=no', ref, f'{w}/q{j}.fa'], capture_output=True, text=True)
                if r.returncode: raise RuntimeError('minimap2 failed: ' + r.stderr[-300:])
                rows += [(k, 'dna', m, I) for k, (m, I) in RS.paf_dna(r.stdout).items()]
            if p:
                open(f'{w}/p{j}.faa', 'w').write(''.join(f'>{i}\n{P[i][1]}\n' for i in p))
                r = subprocess.run(['miniprot', '-t', '1', ref, f'{w}/p{j}.faa'], capture_output=True, text=True)
                if r.returncode: raise RuntimeError('miniprot failed: ' + r.stderr[-300:])
                rows += [(k, 'protein', m, I) for i, (m, I) in RS.paf_protein(r.stdout).items() for k in prot[P[int(i)]]]
            fail = 0
            if shutil.which('liftoff') and t in truth:
                for s in sorted({x for x in choose(G, idn, t, cur) if x}):
                    got = liftoff_pair(w, s, seq[s], {m: v for m, v in L[s].items() if len(v[0]) > 1}, t, seq[t])
                    if got is None: fail += 1; rows.append((f'{s}|FAILED', 'liftoff', 0, set()))
                    else: rows += [(f'{s}|{m}', 'liftoff', 0, I) for m, I in got] or [(f'{s}|NONE', 'liftoff', 0, set())]
            return ''.join(f"{k.split('|')[0]}\t{k.split('|')[1]}\t{t}\t{route}\t{m}\t{','.join(f'{a}-{b}' for a, b in sorted(I))}\n" for k, route, m, I in sorted(rows, key=lambda r: r[:2])), fail
        with ThreadPool(threads) as pool, gzip.open(os.path.join(out, 'annot.tsv.gz.tmp'), 'wt') as f:
            f.write('source\tmodel\ttarget\troute\tmatching_bases\tintrons\n')
            for s, fail in pool.imap(one, range(len(targets))): f.write(s); nfail += fail
    os.replace(os.path.join(out, 'annot.tsv.gz.tmp'), os.path.join(out, 'annot.tsv.gz'))
    return dict(copies=len(seq), with_model=len(cur), models=sum(len(m) for m in L.values()), proteins=len(P), liftoff='yes' if shutil.which('liftoff') else 'not installed', liftoff_failed=nfail)

def place(pdir, fai, gff, out, threads=8):
    M = models(gff); fai = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai)}; F = collections.defaultdict(list)
    for r in csv.DictReader(open(os.path.join(pdir, 'panel.tsv')), delimiter='\t'): F[r['family']].append(r)
    for f, rows in sorted(F.items()):
        d = os.path.join(pdir, f)
        if not os.path.exists(os.path.join(d, 'resplice.tsv.gz')): print(f, 'not built, left out', flush=True); continue
        L = local_models(rows, fai, M, C.fasta(os.path.join(d, 'loci.fa'))); truth = SC.read_truth(d)
        same = sum({i for ex, _, _ in L.get(t, {}).values() for i in introns_of(ex)} == I for t, (I, _) in truth.items())
        print(f, place_family(d, L, os.path.join(out, f), threads), f'curated introns equal to truth.introns.tsv in {same} of {len(truth)} loci', flush=True)

def score(pdir, out, show=True):
    cut = collections.Counter(); tot = collections.Counter(); cod = collections.Counter(); rec = collections.Counter(); fams = set()
    F = sorted(f for f in os.listdir(out) if os.path.exists(os.path.join(out, f, 'annot.tsv.gz')))
    for fam in F:
        d = os.path.join(pdir, fam); G = C.Graph(d); truth = SC.read_truth(d); idn = SC.identities(d); own = C.gtf_tx(os.path.join(d, 'tx.gtf'))
        iso = collections.defaultdict(lambda: {'dna': set(), 'protein': set()}); ann = collections.defaultdict(lambda: {'dna': set(), 'protein': set(), 'liftoff': set()})
        for l in list(gzip.open(os.path.join(d, 'resplice.tsv.gz'), 'rt'))[1:]:
            s, k, t, route, m, I = l.rstrip('\n').split('\t'); iso[t, s][route] |= {tuple(map(int, x.split('-'))) for x in I.split(',') if x}
        for l in list(gzip.open(os.path.join(out, fam, 'annot.tsv.gz'), 'rt'))[1:]:
            s, k, t, route, m, I = l.rstrip('\n').split('\t'); ann[t, s][route] |= {tuple(map(int, x.split('-'))) for x in I.split(',') if x}; tot['', 'liftoff failed'] += k == 'FAILED'
        cur, span, extra = set(), collections.defaultdict(list), set()
        for r in csv.DictReader(open(os.path.join(out, fam, 'models.tsv')), delimiter='\t'):
            if int(r['exons']) > 1: cur.add(r['locus'])
            if r['coding_start']: span[r['locus']].append((int(r['coding_start']), int(r['coding_end'])))
            if r['extra_copy'] == '1': extra.add(r['locus'])
        for t in G.copies:
            if t not in truth: continue
            kind = 'genome' if t.startswith('HSA.G') else 'hidden' if t in G.spliced else 'silent'
            if not [o for o in G.spliced if o != t]: tot[kind, 'no spliced copy beside it (left out, as register 2277)'] += 1; continue
            sa = G.nearest(t); A, B = choose(G, idn, t, cur); T1, coding = truth[t]; T2 = C.introns(own.get(t, {}))[0] if kind == 'hidden' else None
            P = {'graph': {i for e in G.junc[sa] for i in G.carry_all(e, t)}, 'iso_dna': iso[t, sa]['dna'], 'iso_protein': iso[t, sa]['protein'],
                 'ann_dna_a': ann[t, A]['dna'], 'ann_protein_a': ann[t, A]['protein'], 'ann_dna_b': ann[t, B]['dna'], 'ann_protein_b': ann[t, B]['protein'],
                 'liftoff_a': ann[t, A]['liftoff'], 'liftoff_b': ann[t, B]['liftoff']}
            src = {a: (B if a.endswith('_b') else A) if a in ANN else sa for a in ARMS}; fams.add((kind, fam))
            tot[kind, 'targets'] += 1; tot[kind, 'with an annotated source'] += A is not None; tot[kind, 'annotated source a = the source of register 2277'] += A == sa; tot[kind, 'source a = source b'] += A is not None and A == B
            tot[kind, 'annotated source a is not a spliced copy'] += A is not None and A not in G.spliced
            for tn, T in (('curated', T1), ('assembled', T2)):
                if T is None: continue
                for arm, I in P.items():
                    x = idn.get(frozenset((t, src[arm])), (None,))[0] if src[arm] else None
                    keys = [('all', ''), ('annotated source', 'yes' if A else 'none'), ('identity', 'no source' if not src[arm] else 'no alignment' if x is None else RS.bin_of(x, SC.IDB)),
                            ('model', 'protein-coding' if coding else 'non-coding'), ('curated model of the target', 'an extra copy placed by Liftoff' if t in extra else 'lifted from its own reference place')]
                    if A: keys.append(('source', 'the copy of register 2277' if A == sa else 'another copy'))
                    for k in keys:
                        k = (kind, tn, arm) + k; cut[k, 'targets'] += 1; cut[k, 'truth'] += len(T); cut[k, 'placed'] += len(I); cut[k, 'hit'] += len(I & T)
            cls = {i: 'coding' if any(a <= i[0] and i[1] <= b for a, b in span[t]) else 'untranslated' for i in T1}
            for arm, I in P.items():
                for i, c in cls.items(): cod[kind, arm, c, 'truth'] += 1; cod[kind, arm, c, 'hit'] += i in I
            for name, lost, by in (('iso_protein misses', T1 - P['iso_protein'], 'ann_protein_a'), ('graph carries, iso_protein misses', (T1 & P['graph']) - P['iso_protein'], 'ann_protein_a'),
                                   ('iso_dna misses', T1 - P['iso_dna'], 'ann_dna_a'), ('graph misses', T1 - P['graph'], 'ann_dna_a'), ('graph misses ', T1 - P['graph'], 'ann_protein_a')):
                rec[kind, name, by, 'lost'] += len(lost); rec[kind, name, by, 'found'] += len(lost & P[by])
    if not show: return cut, tot, cod, rec
    f = lambda a, b: f'{a / b:.3f}' if b else 'NA'
    line = lambda k: f"{cut[k, 'targets']}\t{cut[k, 'truth']}\t{cut[k, 'hit']}/{cut[k, 'placed']}\t{f(cut[k, 'hit'], cut[k, 'placed'])}\t{f(cut[k, 'hit'], cut[k, 'truth'])}"
    print(f'families scored {len(F)}; Liftoff runs that failed {tot["", "liftoff failed"]}')
    for kind in ('hidden', 'silent', 'genome'):
        if not tot[kind, 'targets']: continue
        print(f"\n==== {kind} targets: {tot[kind, 'targets']} in {sum(1 for k in fams if k[0] == kind)} families; " + '; '.join(f'{k[1]} {v}' for k, v in sorted(tot.items()) if k[0] == kind and k[1] != 'targets'))
        for tn in ('curated', 'assembled'):
            if not cut[(kind, tn, 'graph', 'all', ''), 'targets']: continue
            print(f'\n== truth: {tn}\narm\ttargets\ttruth\tin truth/placed\tprecision\trecall')
            for arm in ARMS: print(arm + '\t' + line((kind, tn, arm, 'all', '')))
            g = (kind, tn, 'graph', 'all', '')
            if cut[g, 'placed'] and cut[g, 'truth']:
                for arm in ANN:
                    k = (kind, tn, arm, 'all', ''); dp = cut[k, 'hit'] / max(cut[k, 'placed'], 1) - cut[g, 'hit'] / cut[g, 'placed']; dr = (cut[k, 'hit'] - cut[g, 'hit']) / cut[g, 'truth']
                    print(f"bar {arm} ({tn} truth): precision {dp:+.3f} against the graph (needs >= +0.05), recall {dr:+.3f} (needs >= -0.02): {'HOLDS' if dp >= 0.05 and dr >= -0.02 else 'FAILS'}")
            for split in ('annotated source', 'source', 'identity', 'model', 'curated model of the target'):
                bins = sorted({k[0][4] for k in cut if k[0][:2] == (kind, tn) and k[0][3] == split})
                print(f'-- by {split}\narm\tbin\ttargets\ttruth\tin truth/placed\tprecision\trecall')
                for arm in ARMS:
                    for b in bins:
                        if cut[(kind, tn, arm, split, b), 'targets']: print(f'{arm}\t{b}\t' + line((kind, tn, arm, split, b)))
        print('\n-- recall on curated truth introns inside the coding span against untranslated ones\narm\tcoding hit/truth\trecall\tuntranslated hit/truth\trecall')
        for arm in ARMS:
            c, u = (kind, arm, 'coding'), (kind, arm, 'untranslated')
            print(f"{arm}\t{cod[c + ('hit',)]}/{cod[c + ('truth',)]}\t{f(cod[c + ('hit',)], cod[c + ('truth',)])}\t{cod[u + ('hit',)]}/{cod[u + ('truth',)]}\t{f(cod[u + ('hit',)], cod[u + ('truth',)])}")
        print('\n-- curated truth introns one route misses that an annotated route (source a) places\nmissed by\tplaced by\tfound/missed\tshare')
        for (kd, name, by, _), v in sorted(rec.items()):
            if kd == kind and _ == 'lost': print(f"{name.strip()}\t{by}\t{rec[kd, name, by, 'found']}/{v}\t{f(rec[kd, name, by, 'found'], v)}")
    return cut, tot, cod, rec

def selftest():
    import random; rnd = random.Random(5); R = lambda n: ''.join(rnd.choice('ACGT') for _ in range(n))
    # coordinates and frame: a minus-strand model cut by the window on its 5' side
    lex, kept, off = to_local([(100, 200), (300, 400)], [(120, 200, 2), (300, 380, 0)], '-', 50, 370)
    assert lex == [(0, 70), (170, 270)] and kept == [(0, 70), (170, 250)] and off == 2, (lex, kept, off)   # 10 coding bases are outside the window: (0 - 10) % 3 = 2
    assert to_local([(100, 200), (300, 400)], [(120, 200, 0), (300, 380, 1)], '+', 0, 1000) == ([(100, 200), (300, 400)], [(120, 200), (300, 380)], 0)
    assert translate('CCATGAAATAGGG', [(2, 13)], 0) == 'MK' and translate('CATGAAATAGGG', [(0, 12)], 1) == 'MK'
    with tempfile.TemporaryDirectory() as w:
        g = w + '/a.gff'; open(g, 'w').write('c\tx\texon\t1\t10\t.\t+\t.\tParent=rna-NM_1.2;gene=G\nc\tx\tCDS\t3\t10\t.\t+\t0\tParent=rna-NM_1.2\nc\tx\texon\t21\t30\t.\t+\t.\tParent=NR_9.1_2;x=1\nc\tx\texon\t5\t9\t.\t+\t.\tParent=XM_3.1\n')
        assert dict(models(g)) == {('c', '+'): [('NM_1.2', [(0, 10)], [(2, 10, 0)]), ('NR_9.1_2', [(20, 30)], [])]}
        # a family of three copies: A and B assembled, C silent. The gene has an untranslated intron and a coding one.
        codons = [c for c, a in N.CODE.items() if a != '*']; cds = 'ATG' + ''.join(rnd.choice(codons) for _ in range(140)) + 'TAA'
        u1, iu, u2, ic, three = R(80), 'GT' + R(300) + 'AG', R(40), 'GT' + R(400) + 'AG', R(60)
        def copy(rate, lead):
            mut = lambda s: ''.join(rnd.choice('ACGT') if rnd.random() < rate else x for x in s)
            s = R(lead) + mut(u1) + 'GT' + mut(iu[2:-2]) + 'AG' + mut(u2 + cds[:199]) + 'GT' + mut(ic[2:-2]) + 'AG' + mut(cds[199:] + three)
            a = lead + 80; b = a + len(iu); c = b + 40 + 199; e = c + len(ic)
            return s, [(lead, a), (b, c), (e, len(s))], [(b + 40, c), (e, len(s) - 60)]
        (A, exA, cdA), (B, exB, cdB), (Cc, exC, cdC) = copy(0, 20), copy(0.02, 35), copy(0.03, 50)
        d = w + '/panel/fam'; loci = {'HSA.A': (A, {'t1': exA}), 'HSA.B': (B, {'t2': exB[1:]}), 'HSA.C': (Cc, {})}   # B's assembled transcript lacks the untranslated intron
        SC.finish(d, loci, {'HSA.C': (introns_of(exC), True), 'HSA.B': (introns_of(exB), True)}, 2)
        L = {'HSA.A': {'NM_1.1': (exA, cdA, translate(A, cdA, 0))}, 'HSA.B': {'NR_2.1': (exB, [], '')}, 'HSA.C': {'NM_3.1': (exC, cdC, translate(Cc, cdC, 0))}}
        assert L['HSA.A']['NM_1.1'][2] == ''.join(N.CODE[cds[i:i + 3]] for i in range(0, len(cds) - 3, 3))
        info = place_family(d, L, w + '/out/fam', 2); assert info['with_model'] == 3 and info['proteins'] == 2 and info['liftoff_failed'] == 0, info
        cut, tot, cod, rec = score(w + '/panel', w + '/out', show=False)
        got = lambda kind, tn, arm: (cut[(kind, tn, arm, 'all', ''), 'hit'], cut[(kind, tn, arm, 'all', ''), 'placed'], cut[(kind, tn, arm, 'all', ''), 'truth'])
        assert tot['silent', 'targets'] == 1 and tot['hidden', 'targets'] == 1 and tot['silent', 'with an annotated source'] == 1, tot
        assert got('silent', 'curated', 'ann_dna_a') == (2, 2, 2) and got('silent', 'curated', 'ann_protein_a') == (1, 1, 2), (got('silent', 'curated', 'ann_dna_a'), got('silent', 'curated', 'ann_protein_a'))
        assert got('hidden', 'curated', 'ann_dna_a') == (2, 2, 2) and got('hidden', 'assembled', 'ann_dna_a') == (1, 2, 1) and got('hidden', 'assembled', 'ann_protein_a') == (1, 1, 1)
        assert got('silent', 'curated', 'iso_dna')[2] == 2 and cut[('silent', 'assembled', 'graph', 'all', ''), 'targets'] == 0
        assert (cod['silent', 'ann_protein_a', 'coding', 'hit'], cod['silent', 'ann_protein_a', 'coding', 'truth'], cod['silent', 'ann_protein_a', 'untranslated', 'hit'], cod['silent', 'ann_protein_a', 'untranslated', 'truth']) == (1, 1, 0, 1)
        assert cod['silent', 'ann_dna_a', 'untranslated', 'hit'] == 1
        if info['liftoff'] == 'yes': assert got('silent', 'curated', 'liftoff_a') == (2, 2, 2), got('silent', 'curated', 'liftoff_a')
        import io, contextlib; buf = io.StringIO()
        with contextlib.redirect_stdout(buf): score(w + '/panel', w + '/out')
        assert 'bar ann_dna_a (curated truth)' in buf.getvalue() and '== truth: assembled' in buf.getvalue()
    print('selftest ok' + ('' if shutil.which('liftoff') else ' (Liftoff not on PATH: its arm not tested)'))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif len(a) in (5, 6) and a[0] == 'place': place(a[1], a[2], a[3], a[4], int(a[5]) if len(a) == 6 else 8)
    elif len(a) == 3 and a[0] == 'score': score(a[1], a[2])
    else: sys.exit(__doc__)
