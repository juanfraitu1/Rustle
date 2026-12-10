#!/usr/bin/env python3
"""Row 2303: is recognition of a related pair a predictable function of its divergence?
(docs/PREREG_spectrum_2026-12-10.md). A measure at level A; nothing of the pipeline is touched.

    spectrum.py table A.gtf TX.fa ANNOTATED.faa STAGE.hits.tsv UNION.hits.tsv BRIDGE.hits.tsv MISSED_PAIRS.tsv OUT
    spectrum.py --selftest

Every truth pair (level eutheria, both genes at level A) gets two divergence values that do not come from the
pipeline: nucleotide identity (exact local alignment of the two genes' longest curated transcripts, repeats masked,
EDNAFULL gap 16 / 4) and protein identity (exact local alignment of the two genes' longest ANNOTATED proteins,
BLOSUM62 gap 11 / 1); identity = matches / alignment columns. A value counts only above chance (score above the 99th
percentile of 1,000 random gene pairs outside the truth), else the pair is in the class "none".
Per class: pairs, share found by the stage, by the two tiers, by the two tiers + bridge. Claims S1-S4 at the end."""
import sys, os, csv, random, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
NT = ((0.95, '>= 0.95'), (0.90, '0.90-0.95'), (0.85, '0.85-0.90'), (0.80, '0.80-0.85'), (0.75, '0.75-0.80'), (0.70, '0.70-0.75'), (0.60, '0.60-0.70'), (0.0, '< 0.60'))
AA = ((0.90, '>= 0.90'), (0.80, '0.80-0.90'), (0.70, '0.70-0.80'), (0.60, '0.60-0.70'), (0.50, '0.50-0.60'), (0.40, '0.40-0.50'), (0.30, '0.30-0.40'), (0.0, '< 0.30'))
NONE = 'none'; MIN_N = 50; TOL = 0.05
FRAME = ('no open frame of 100 amino acids', "other: the locus's protein is a neighbour's", 'other: open frame inside repeats')


def klass(bins, v): return NONE if v is None else next(n for lo, n in bins if v >= lo)

def monotone(rows):                                             # rows in order of falling identity: [(pairs, recall)]; -> worst rise among classes of MIN_N or more
    r = [x for n, x in rows if n >= MIN_N]; return max((b - min(r[:i + 1]) for i, b in enumerate(r)), default=0.0)

def claims(nt, aa, exc, frame):                                 # nt / aa: [(class, pairs, stage, two tiers)] in order; exc, frame: pairs missed at protein identity >= 0.60 and those with a frame cause
    big = lambda rows: [r for r in rows if r[1] >= MIN_N]
    s1 = monotone([(r[1], r[2]) for r in nt]) <= TOL
    hi = [r[2] for r in big(nt) if r[0] in ('>= 0.95', '0.90-0.95', '0.85-0.90')]; lo = [r[2] for r in big(nt) if r[0] in ('0.70-0.75', '0.60-0.70', '< 0.60')]
    s2 = bool(hi and lo) and min(hi) >= 0.5 and max(lo) <= 0.2
    s3 = monotone([(r[1], r[3]) for r in aa]) <= TOL and all(r[3] >= 0.90 for r in big(aa) if r[0] in ('>= 0.90', '0.80-0.90', '0.70-0.80', '0.60-0.70'))
    s4 = exc > 0 and frame / exc >= 0.80
    ok = lambda b: 'HOLDS' if b else 'FAILS'
    return dict(S1=s1, S2=s2, S3=s3, S4=s4), [
        f'S1 stage recall never rises by more than {TOL} as nucleotide identity falls (classes of {MIN_N} pairs or more): {ok(s1)}',
        f'S2 handover: stage recall >= 0.5 in every class at 0.85 or more ({", ".join(f"{x:.3f}" for x in hi)}) and <= 0.2 in every class under 0.75 ({", ".join(f"{x:.3f}" for x in lo)}): {ok(s2)}',
        f'S3 two-tier recall never rises by more than {TOL} as protein identity falls, and is >= 0.90 in every class at 0.60 or more: {ok(s3)}',
        f'S4 of {exc} pairs missed by the two tiers at protein identity 0.60 or more, {frame} are missed for the frame call (0.80 needed): {ok(s4)}']

def fasta(path):
    S = {}; n = None
    for l in open(path):
        if l[0] == '>': n = l[1:].split()[0]; S[n] = []
        else: S[n].append(l.strip().upper())
    return {k: ''.join(v).rstrip('*.') for k, v in S.items()}          # gffread -y ends a protein with '.'

def table(gtf, txfa, protfa, stage, union, bridge, missed, out):
    import parasail, ceiling as C, famtruth as F
    T = C.read_gtf(gtf); G, idx, tg = C.gene_map(T); S = fasta(txfa); P = fasta(protfa)
    nt = {}; aa = {}
    for t, g in tg.items():
        if not g: continue
        if t in S and len(S[t]) > len(nt.get(g, '')): nt[g] = S[t]
        p = P.get(t) or P.get(t[4:] if t.startswith('rna-') else t, '')   # NCBI's own file names transcripts rna-NM_..., the Liftoff file NM_...
        if '*' not in p and '.' not in p and len(p) > len(aa.get(g, '')): aa[g] = p
    U = sorted(p for p in {tuple(sorted(p)) for p in F.truth_pairs(G, F.need(F.PARALOGS, 'DENOVO_PARALOGS'), F.levels('eutheria'))[0]} if p[0] in nt and p[1] in nt)
    prim = {tuple(sorted(p)) for p in F.truth_pairs(G, F.need(F.PARALOGS, 'DENOVO_PARALOGS'), F.levels('primates'))[0]}
    H = [{tuple(sorted(l.split('\t')[:2])) for l in open(h) if l.strip()} for h in (stage, union, bridge)]
    name = lambda g: G[g].get('name', g); cause = {tuple(sorted((r['gene_a'], r['gene_b']))): r['cause'] for r in csv.DictReader(open(missed), delimiter='\t')}
    rnd = random.Random(1); genes = sorted(nt); Us = set(U); null = set()
    while len(null) < 1000:
        p = tuple(sorted(rnd.sample(genes, 2)))
        if p not in Us: null.add(p)
    def swn(p): r = parasail.sw_stats_striped_sat(nt[p[0]], nt[p[1]], 16, 4, parasail.dnafull); return r.score, r.matches, r.length
    def swa(p):
        if p[0] not in aa or p[1] not in aa: return None
        r = parasail.sw_stats_striped_sat(aa[p[0]], aa[p[1]], 11, 1, parasail.blosum62); return r.score, r.matches, r.length
    cn = sorted(swn(p)[0] for p in sorted(null))[989]; ca = sorted(x[0] for x in (swa(p) for p in sorted(null)) if x)
    ca = ca[int(0.99 * (len(ca) - 1))]
    print(f'truth pairs {len(U)}; chance cuts: nucleotide score {cn}, protein score {ca}; genes with an annotated protein {len(aa)} of {len(nt)}')
    def val(x, cut): return None if x is None or x[0] <= cut or not x[2] else x[1] / x[2]
    R = []
    with open(out + '.pairs.tsv', 'w') as o:
        o.write('gene_a\tgene_b\tname_a\tname_b\tage\tnucleotide_identity\tprotein_identity\tboth_proteins\tstage\ttwo_tiers\tbridge\tcause_if_missed\n')
        for p in U:
            n = val(swn(p), cn); x = swa(p); a = val(x, ca); f = [int(p in h) for h in H]; c = cause.get(tuple(sorted(map(name, p))), '')
            R.append((klass(NT, n), klass(AA, a) if x is not None else 'no annotated protein on a gene', f, c, a))
            o.write('\t'.join(map(str, (*p, name(p[0]), name(p[1]), 'within primates' if p in prim else 'before', '' if n is None else f'{n:.3f}', '' if a is None else f'{a:.3f}', int(x is not None), *f, c))) + '\n')
    def rows(col, order):
        out_ = []
        for k in order:
            s = [r for r in R if r[col] == k]; n = len(s)
            out_.append((k, n, *(sum(r[2][i] for r in s) / n if n else 0.0 for i in range(3))))
        return out_
    tn = rows(0, [n for _, n in NT] + [NONE]); ta = rows(1, [n for _, n in AA] + [NONE, 'no annotated protein on a gene'])
    for title, t in (('nucleotide identity', tn), ('protein identity', ta)):
        print(f'\n{title}\tpairs\tfound by the stage\tby the two tiers\twith the bridge')
        for k, n, a, b, c in t: print(f'{k}\t{n}\t{a:.3f}\t{b:.3f}\t{c:.3f}')
    print('\nnucleotide identity (rows) by protein identity (columns): pairs found by the two tiers / pairs')
    cols = [n for _, n in AA] + [NONE, 'no annotated protein on a gene']; print('\t' + '\t'.join(cols))
    for k in [n for _, n in NT] + [NONE]:
        print(k + '\t' + '\t'.join(f"{sum(r[2][1] for r in R if r[0] == k and r[1] == c)} / {sum(1 for r in R if r[0] == k and r[1] == c)}" for c in cols))
    exc = [r for r in R if r[4] is not None and r[4] >= 0.60 and not r[2][1]]; fc = collections.Counter(r[3] or 'not in the list of missed pairs' for r in exc)
    print('\npairs missed by the two tiers at protein identity 0.60 or more, by cause: ' + '; '.join(f'{k} {v}' for k, v in fc.most_common()))
    print('\n' + '\n'.join(claims([r[:4] for r in tn if r[0] != NONE], [r[:4] for r in ta if r[0] not in (NONE, 'no annotated protein on a gene')], len(exc), sum(fc[k] for k in FRAME))[1]))

def selftest():
    assert klass(NT, 0.951) == '>= 0.95' and klass(NT, 0.72) == '0.70-0.75' and klass(NT, None) == NONE and klass(AA, 0.29) == '< 0.30'
    assert monotone([(100, 0.9), (100, 0.7), (10, 0.99), (100, 0.72)]) < 0.03 and abs(monotone([(100, 0.9), (100, 0.5), (100, 0.8)]) - 0.3) < 1e-9
    nt = [('>= 0.95', 100, 0.9, 1), ('0.90-0.95', 100, 0.8, 1), ('0.85-0.90', 100, 0.6, 1), ('0.80-0.85', 100, 0.4, 1), ('0.75-0.80', 100, 0.3, 1), ('0.70-0.75', 100, 0.1, 1), ('0.60-0.70', 100, 0.05, 1), ('< 0.60', 10, 0.9, 1)]
    aa = [(n, 100, 0, x) for (_, n), x in zip(AA, (0.99, 0.97, 0.95, 0.92, 0.8, 0.6, 0.3, 0.1))]
    assert claims(nt, aa, 100, 85)[0] == dict(S1=True, S2=True, S3=True, S4=True)
    nt[5] = ('0.70-0.75', 100, 0.5, 1); aa[3] = ('0.60-0.70', 100, 0, 0.85)
    assert claims(nt, aa, 100, 50)[0] == dict(S1=False, S2=False, S3=False, S4=False)
    print('spectrum selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    elif sys.argv[1:2] == ['table'] and len(sys.argv) == 10: table(*sys.argv[2:])
    else: sys.exit(__doc__)
