#!/usr/bin/env python3
"""Register 2277: introns for a copy without transcripts, by protein re-splicing from ONE source copy, against carrying
junctions through the family graph. Families = a sample's own multi-copy families (the families stage's copy table).

    silent_copies.py panel FAM.copies.tsv ASSEMBLY.gtf ANNOTATION.gff OUT_DIR [SEEN]
    silent_copies.py build GENOME.fa ASSEMBLY.gtf OUT_DIR FAMILY [THREADS]     (pixi `graph` env, minimap2, samtools, miniprot)
    silent_copies.py score DIR...                                              (family folders, also those of family_splicing.py with truth.gtf)
    silent_copies.py --selftest

panel: a locus = a row of the copy table (its span +- 2 kb, on its strand) with the assembled transcripts inside it;
spliced = it has a transcript with an intron, silent = it has none. Truth of a locus = the introns of curated RefSeq
transcripts (NM_ / NR_) on its strand inside that window; coding = one of them is an NM_. The truth is never given to a
method. A family is taken when it has 2-40 loci, none over 100 kb, no gene and no place of SEEN (lines `name` or
`chrom start end`), and a locus with a truth that has a spliced copy beside it.
build: the family's graph (`gene_graph.build`, DNA only), the truth in locus coordinates, and the re-splice table of
every copy's isoforms on every other copy (`resplice.table(every=True)`).
score: target = a copy with a truth and at least one OTHER spliced copy. silent targets have no spliced transcript;
hidden targets have their own, which no method uses. Per target one source copy, picked two ways:
  a  the graph's nearest copy: the other spliced copy sharing most graph bases (as register 2249)
  b  no graph: the other spliced copy with the highest identity in the locus-to-locus DNA alignment (`loci.paf`: per
     pair the plus-strand record with most matching bases, identity = matching bases / alignment length)
The target's introns: carried through the graph by position from source a (`graph`); placed by miniprot from the
proteins of the source's isoforms (`a_protein`, `b_protein`); placed by spliced DNA alignment of them (`a_dna`, `b_dna`)."""
import sys, os, re, csv, gzip, collections, subprocess, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import graph_compare as C, sample_graphs as S, resplice as RS
PAD, MAXSPAN, MAXLOCI = 2000, 100000, 40
ARMS = ('graph', 'a_protein', 'a_dna', 'b_protein', 'b_dna')
IDB = [(0, 'under 0.90'), (0.90, '0.90-0.95'), (0.95, '0.95-0.98'), (0.98, '0.98 and over')]

def curated(gff):                                               # -> Index of curated transcripts: (id, gene, exons)
    T = collections.defaultdict(list); G = {}
    for l in (gzip.open(gff, 'rt') if gff.endswith('.gz') else open(gff)):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        t = re.search(r'(?:^|;)Parent=(?:rna-)?(N[MR]_\d+\.\d+)', f[8])
        if not t: continue
        k = (f[0], f[6], t.group(1)); T[k].append((int(f[3]) - 1, int(f[4]))); g = re.search(r'(?:^|;)gene=([^;]+)', f[8]); G[k] = g.group(1) if g else ''
    return S.Index((c, st, min(x)[0], max(e for _, e in x), (t, G[c, st, t], sorted(x))) for (c, st, t), x in T.items())

def tx_of(asm, c, st, a, b):                                    # assembled transcripts inside the locus window
    return {t: x for s, e, (t, x) in asm.hits(c, st, a, b) if s >= a - PAD and e <= b + PAD}

def truth_of(cur, c, st, a, b):                                 # -> introns of curated transcripts inside the window, coding, genes
    I, coding, genes = set(), False, set()
    for _, _, (t, g, ex) in cur.hits(c, st, a, b):
        mine = {(p[1], q[0]) for p, q in zip(ex, ex[1:]) if p[1] >= a - PAD and q[0] <= b + PAD}
        if mine: I |= mine; coding |= t.startswith('NM_')
        genes.add(g)
    return I, coding, genes

def panel(fam, gtf, gff, out, seen=None):
    asm = S.assembly(gtf); cur = curated(gff); lines = [l.split() for l in open(seen)] if seen else []
    names = {l[0] for l in lines if len(l) == 1}; reg = S.Index((l[0], st, int(l[1]), int(l[2]), 1) for l in lines if len(l) == 3 for st in '+-')
    F = collections.defaultdict(list); why = collections.Counter()
    for r in csv.DictReader(open(fam), delimiter='\t'):
        c, st, a, b = r['chrom'], r['strand'], int(r['locus_start']) - 1, int(r['locus_end'])
        T = tx_of(asm, c, st, a, b) if st in '+-' else {}; I, coding, genes = truth_of(cur, c, st, a, b) if st in '+-' else (set(), False, set())
        F[r['family_id']].append(dict(c=c, st=st, a=a, b=b, spliced=sum(len(x) > 1 for x in T.values()), truth=I, coding=coding, genes=genes))
    os.makedirs(out, exist_ok=True); n = collections.Counter()
    with open(os.path.join(out, 'panel.tsv'), 'w') as w, open(os.path.join(out, 'truth.tsv'), 'w') as tw:
        w.write('family\tlocus\tchrom\tstrand\tstart\tend\tclass\tspliced_transcripts\ttruth_introns\tcoding\tgenes\n'); tw.write('family\tlocus\tstart\tend\n')
        for f, L in sorted(F.items()):
            bad = ('size' if not 2 <= len(L) <= MAXLOCI else 'strand' if any(x['st'] not in '+-' for x in L) else 'span' if any(x['b'] - x['a'] > MAXSPAN for x in L) else
                   'seen' if any(x['genes'] & names or reg.hits(x['c'], x['st'], x['a'], x['b']) for x in L) else
                   '' if any(x['truth'] and any(y['spliced'] for y in L if y is not x) for x in L) else 'no target')
            why[bad or 'taken'] += 1
            if bad: continue
            for i, x in enumerate(L):
                k = 'spliced' if x['spliced'] else 'silent'; n[k] += 1; n[k + ' with a truth'] += bool(x['truth'])
                w.write(f"{f}\tL{i + 1}\t{x['c']}\t{x['st']}\t{x['a']}\t{x['b']}\t{k}\t{x['spliced']}\t{len(x['truth'])}\t{int(x['coding'])}\t{','.join(sorted(g for g in x['genes'] if g))}\n")
                for p, q in sorted(x['truth']): tw.write(f'{f}\tL{i + 1}\t{p}\t{q}\n')
    print(f"families {dict(why)}; loci {dict(n)}")

def finish(d, loci, truth, threads=8):                          # loci: {tag: (sequence, {transcript: local exons})}; truth: {tag: (local introns, coding)}
    import gene_graph
    os.environ['PAN_CODON_LINKS'] = '0'; s = gene_graph.build(d, loci)
    with open(os.path.join(d, 'truth.introns.tsv'), 'w') as f:
        f.write('locus\tstart\tend\tcoding\n')
        for t, (I, coding) in sorted(truth.items()):
            for a, b in sorted(I): f.write(f'{t}\t{a}\t{b}\t{int(coding)}\n')
    RS.table(d, threads, every=True); return s

def build(genome, gtf, out, fam, threads=8):
    rows = [r for r in csv.DictReader(open(os.path.join(out, 'panel.tsv')), delimiter='\t') if r['family'] == fam]; asm = S.assembly(gtf)
    if not rows: sys.exit(f'{fam}: not in the panel')
    fai = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(genome + '.fai')}; loci, truth = {}, {}
    T = collections.defaultdict(set)
    for r in csv.DictReader(open(os.path.join(out, 'truth.tsv')), delimiter='\t'):
        if r['family'] == fam: T[r['locus']].add((int(r['start']), int(r['end'])))
    for r in rows:
        c, st, a, b = r['chrom'], r['strand'], int(r['start']), int(r['end']); wa, wb = max(0, a - PAD), min(fai[c], b + PAD)
        loc = (lambda s, e: (s - wa, e - wa)) if st == '+' else (lambda s, e: (wb - e, wb - s))
        seq = ''.join(subprocess.run(['samtools', 'faidx', genome, f'{c}:{wa + 1}-{wb}'], capture_output=True, text=True, check=True).stdout.split('\n')[1:]).upper()
        if st == '-': seq = seq.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]
        tag = f"HSA.{r['locus']}"; loci[tag] = (seq, {t: sorted(loc(s, e) for s, e in x) for t, x in tx_of(asm, c, st, a, b).items()})
        if T[r['locus']]: truth[tag] = ({loc(s, e) for s, e in T[r['locus']]}, r['coding'] == '1')
    print(fam, finish(os.path.join(out, fam), loci, truth, threads), flush=True)

def read_truth(d):                                              # -> {copy: (introns, coding)}
    p = os.path.join(d, 'truth.introns.tsv'); R = {}
    if os.path.exists(p):
        for r in csv.DictReader(open(p), delimiter='\t'): R.setdefault(r['locus'], (set(), r['coding'] == '1'))[0].add((int(r['start']), int(r['end'])))
        return R
    for t, tx in C.gtf_tx(os.path.join(d, 'truth.gtf')).items():
        I = C.introns(tx)[0]
        if I: R[t] = (I, any(re.match(r'(?:rna-)?[NX]M_', x.split('|')[-1]) for x in tx))
    return R

def identities(d):                                              # -> {pair: (identity, matching bases)} from the locus-to-locus DNA alignments
    best = {}
    for l in open(os.path.join(d, 'loci.paf')):
        f = l.split('\t')
        if len(f) < 12 or f[4] != '+' or f[0] == f[5]: continue
        k = frozenset((f[0], f[5])); m, bl = int(f[9]), int(f[10])
        if m > best.get(k, (0, 0))[1]: best[k] = (m / bl, m)
    return best

def score(dirs):
    tot = collections.Counter(); cut = collections.Counter(); fams = collections.Counter()
    for d in dirs:
        G = C.Graph(d); truth = read_truth(d); idn = identities(d); rows = collections.defaultdict(lambda: {'dna': set(), 'protein': set()})
        for l in list(gzip.open(os.path.join(d, 'resplice.tsv.gz'), 'rt'))[1:]:
            s, k, t, route, m, I = l.rstrip('\n').split('\t'); rows[t, s][route] |= {tuple(map(int, x.split('-'))) for x in I.split(',') if x}
        for t in G.copies:
            if t not in truth: continue
            pool = [o for o in G.spliced if o != t]; tj, coding = truth[t]; kind = 'hidden' if t in G.spliced else 'silent'
            if not pool: tot[kind, 'no source'] += 1; continue
            sa = G.nearest(t); cand = [o for o in pool if frozenset((t, o)) in idn]; sb = max(cand, key=lambda o: (idn[frozenset((t, o))], o)) if cand else None
            P = {'graph': {i for e in G.junc[sa] for i in G.carry_all(e, t)}, 'a_protein': rows[t, sa]['protein'], 'a_dna': rows[t, sa]['dna'],
                 'b_protein': rows[t, sb]['protein'] if sb else set(), 'b_dna': rows[t, sb]['dna'] if sb else set()}
            tot[kind, 'targets'] += 1; tot[kind, 'truth'] += len(tj); tot[kind, 'same source'] += sa == sb; tot[kind, 'no b source'] += sb is None; fams[kind, os.path.basename(d.rstrip('/'))] += 1
            for arm, I in P.items():
                src = sb if arm[0] == 'b' else sa; x = idn.get(frozenset((t, src)), (None,))[0] if src else None
                keys = [(kind, arm), (kind, arm, 'identity', 'no alignment' if x is None else RS.bin_of(x, IDB)), (kind, arm, 'model', 'protein-coding' if coding else 'non-coding')]
                for k in keys:
                    cut[k, 'targets'] += 1; cut[k, 'truth'] += len(tj); cut[k, 'placed'] += len(I); cut[k, 'hit'] += len(I & tj); cut[k, 'canonical'] += sum(G.canonical(t, i) for i in I)
    f = lambda a, b: f'{a / b:.3f}' if b else 'NA'
    line = lambda k: f"{cut[k, 'targets']}\t{cut[k, 'truth']}\t{cut[k, 'hit']}/{cut[k, 'placed']}\t{f(cut[k, 'hit'], cut[k, 'placed'])}\t{f(cut[k, 'hit'], cut[k, 'truth'])}\t{f(cut[k, 'canonical'], cut[k, 'placed'])}"
    for kind in ('silent', 'hidden'):
        print(f"\n== {kind} targets: {tot[kind, 'targets']} in {sum(1 for k in fams if k[0] == kind)} families, truth introns {tot[kind, 'truth']}; without another spliced copy (left out) {tot[kind, 'no source']}; "
              f"source a = source b in {tot[kind, 'same source']}, no DNA alignment to any spliced copy {tot[kind, 'no b source']}")
        print('arm\ttargets\ttruth\tin truth/placed\tprecision\trecall\tcanonical')
        for arm in ARMS: print(arm + '\t' + line((kind, arm)))
        g = (kind, 'graph')
        if cut[g, 'placed'] and cut[g, 'truth']:
            for arm in ('a_protein', 'b_protein'):
                k = (kind, arm); dp = cut[k, 'hit'] / max(cut[k, 'placed'], 1) - cut[g, 'hit'] / cut[g, 'placed']; dr = (cut[k, 'hit'] - cut[g, 'hit']) / cut[g, 'truth']
                print(f"bar {arm}: precision {dp:+.3f} against the graph (needs >= +0.05), recall {dr:+.3f} (needs >= -0.02): {'HOLDS' if dp >= 0.05 and dr >= -0.02 else 'FAILS'}")
        for split, bins in (('identity', [n for _, n in IDB] + ['no alignment']), ('model', ['protein-coding', 'non-coding'])):
            print(f'-- by {split} (source to target for identity)\narm\tbin\ttargets\ttruth\tin truth/placed\tprecision\trecall\tcanonical')
            for arm in ('graph', 'a_protein', 'b_protein'):
                for b in bins:
                    if cut[(kind, arm, split, b), 'targets']: print(f'{arm}\t{b}\t' + line((kind, arm, split, b)))

def selftest():
    import random; rnd = random.Random(11); R = lambda n: ''.join(rnd.choice('ACGT') for _ in range(n)); N = RS.N
    codons = [c for c, a in N.CODE.items() if a != '*']; cds = 'ATG' + ''.join(rnd.choice(codons) for _ in range(140)) + 'TAA'
    intron = 'GT' + R(400) + 'AG'; five, three = R(40), R(60); A = five + cds[:199] + intron + cds[199:] + three
    def copy(rate, lead):                                       # a diverged copy with the intron kept: sequence, exons of the same transcript, its intron
        mut = lambda s: ''.join(rnd.choice('ACGT') if rnd.random() < rate else x for x in s)
        s = R(lead) + mut(five + cds[:199]) + 'GT' + mut(intron[2:-2]) + 'AG' + mut(cds[199:] + three)
        return s, [(lead, lead + 239), (lead + 239 + len(intron), len(s))], (lead + 239, lead + 239 + len(intron))
    B, exB, inB = copy(0.02, 30); Cc, exC, inC = copy(0.04, 55)
    assert RS.bin_of(0.951, IDB) == '0.95-0.98' and RS.bin_of(0.5, IDB) == 'under 0.90'
    with tempfile.TemporaryDirectory() as w:
        d = os.path.join(w, 'fam'); loci = {'HSA.A': (A, {'t1': [(0, 239), (239 + len(intron), len(A))]}), 'HSA.B': (B, {'t2': exB}), 'HSA.C': (Cc, {})}
        finish(d, loci, {'HSA.C': ({inC}, True), 'HSA.B': ({inB}, False)}, 2)
        idn = identities(d); assert idn[frozenset(('HSA.A', 'HSA.B'))][0] > idn[frozenset(('HSA.A', 'HSA.C'))][0] > 0.9
        import io, contextlib; buf = io.StringIO()
        with contextlib.redirect_stdout(buf): score([d])
        out = buf.getvalue(); L = {tuple(l.split('\t')[:1]) + (sec,): l.split('\t') for sec, part in (('silent', out.split('== hidden')[0]), ('hidden', out.split('== hidden')[1])) for l in part.split('-- by')[0].splitlines() if l.split('\t')[0] in ARMS}
        for sec in ('silent', 'hidden'):
            for arm in ('a_protein', 'b_protein', 'a_dna', 'b_dna'): assert L[arm, sec][3:6] == ['1/1', '1.000', '1.000'], (sec, arm, L[arm, sec], out)
        assert 'non-coding' in out.split('== hidden')[1] and 'protein-coding' in out.split('== hidden')[0]
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif len(a) in (5, 6) and a[0] == 'panel': panel(*a[1:])
    elif len(a) in (5, 6) and a[0] == 'build': build(a[1], a[2], a[3], a[4], int(a[5]) if len(a) == 6 else 8)
    elif len(a) >= 2 and a[0] == 'score': score(a[1:])
    else: sys.exit(__doc__)
