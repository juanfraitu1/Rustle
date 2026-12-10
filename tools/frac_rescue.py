#!/usr/bin/env python3
"""Keep the fraction-dropped chains the chain score rates highly (register 2244; driver step final_frac_rescue).

    frac_rescue.py PREFIX.gtf PREFIX.polish_reasons.tsv BAM GENOME.fa PREFIX.final.gtf MODEL.json OUT.gtf [THREADS] [--cut 0.2] [--trunc5 3.22]

The isoform-fraction rule (a chain under 2% of the reads of its locus's main chain) is the step that removes the most
annotated chains. Every multi-exon chain it dropped is scored with the frozen chain score (bench/famcmp/chainscore.py, the
model the final GTF is already filtered with), together with the kept chains of PREFIX.gtf, on the same BAM. A dropped chain
is written to OUT.gtf (attributes rescued "frac", chain_score) when its score >= --cut, its 5' truncation ratio is within
--trunc5 (the rule of register 1815) and it is not a contiguous part of a longer chain of PREFIX.final.gtf (the layered
run's own rule). The driver appends OUT.gtf to PREFIX.final.gtf. Nothing else is changed. Last stdout line = summary."""
import sys, os, re, json, collections

def choose(cand, final, cut, t5):
    """cand {(chrom, chain): (score, trunc5 ratio)}; final = set of (chrom, chain) -> kept keys. chain = tuple of introns."""
    has = collections.defaultdict(list)
    for c, ch in final:
        for i in ch: has[(c, i)].append(ch)
    def inside(c, ch):
        return any(len(cu) > len(ch) and cu[cu.index(ch[0]):cu.index(ch[0]) + len(ch)] == ch for cu in has.get((c, ch[0]), ()))
    return {k for k, (s, r) in cand.items() if s >= cut and (t5 <= 0 or r <= t5) and k not in final and not inside(*k)}

def selftest():
    f = {('c', ((10, 20), (30, 40), (50, 60)))}
    cand = {('c', ((30, 40), (50, 60))): (0.9, 1.0),          # part of a final chain
            ('c', ((10, 20), (35, 40))): (0.9, 1.0),          # kept
            ('c', ((10, 20), (36, 40))): (0.4, 1.0),          # score under the cut
            ('c', ((10, 20), (37, 40))): (0.9, 5.0)}          # 5' truncation ratio
    assert choose(cand, f, 0.5, 3.22) == {('c', ((10, 20), (35, 40)))} and len(choose(cand, f, 0.5, 0)) == 2
    print('frac_rescue selftest ok')

def main():
    a = sys.argv[1:]
    if '--selftest' in a: return selftest()
    cut, t5 = 0.2, 3.22
    if '--cut' in a: i = a.index('--cut'); cut = float(a[i + 1]); del a[i:i + 2]
    if '--trunc5' in a: i = a.index('--trunc5'); t5 = float(a[i + 1]); del a[i:i + 2]
    base, reasons, bam, fa, final, model, out = a[:7]; thr = int(a[7]) if len(a) > 7 else 16
    import multiprocessing, numpy as np
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'famcmp')); import chain_rules as R, chain_rules_feat as F
    m = json.load(open(model))
    if m.get('design') != 'frozen9': sys.exit('frac_rescue: needs a frozen chain score model (design frozen9)')
    def chains(path):                                           # {(chrom, 1-based (exon end, next exon start) introns): gene}
        ex = collections.defaultdict(list); meta = {}
        for l in open(path):
            f = l.split('\t')
            if len(f) > 8 and f[2] == 'exon':
                t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); ex[t].append((int(f[3]), int(f[4]))); meta[t] = (f[0], re.search(r'gene_id "([^"]+)"', f[8]).group(1))
        return {(meta[t][0], tuple((x[1], y[0]) for x, y in zip(sorted(e), sorted(e)[1:]))): meta[t][1] for t, e in ex.items() if len(e) > 1}
    have = chains(base); gene = {(c, i): g for (c, ch), g in have.items() for i in ch}; fin = set(chains(final))
    tmp = out + '.union.tmp'; rows = {}
    with open(tmp, 'w') as w:
        w.write(open(base).read())
        for n, l in enumerate(list(open(reasons))[1:]):
            f = l.rstrip('\n').split('\t'); e = [tuple(map(int, x.split('-'))) for x in f[3].split(',')]
            if f[5] != 'frac' or len(e) < 2: continue
            k = (f[1], tuple((x[1], y[0]) for x, y in zip(e, e[1:])))
            if k in have or k in fin or k in rows: continue
            g = next((gene[(f[1], i)] for i in k[1] if (f[1], i) in gene), f'FR{n}'); rows[k] = (f[2], e, int(f[4]), g, f'{g}.fr{n}')
            at = f'gene_id "{g}"; transcript_id "{g}.fr{n}"; reads "{f[4]}";'
            w.write(f'{f[1]}\tRustle\ttranscript\t{e[0][0]}\t{e[-1][1]}\t.\t{f[2]}\t.\t{at}\n' + ''.join(f'{f[1]}\tRustle\texon\t{x}\t{y}\t.\t{f[2]}\t.\t{at}\n' for x, y in e))
    D = F.load(tmp); per = collections.defaultdict(dict)
    for (ctg, c), (r, s, g, e) in D.items(): per[ctg][c] = (r, s, g, e, 0, r)
    with multiprocessing.Pool(thr) as pool:
        feat = [r for rs in pool.imap(F.work, [(bam, fa, ctg, cand) for ctg, cand in sorted(per.items(), key=lambda x: -len(x[1]))]) for r in rs]
    os.remove(tmp)
    d = {k: np.array([r[i] for r in feat]) if k in ('chrom', 'strand', 'key') else np.array([float(r[i]) for r in feat]) for i, k in enumerate(F.COLS)}
    keep = np.ones(len(feat), bool); X, names = R.design(d, 'default_reads', keep, raw=True); assert names == m['names'], 'feature set differs from the model'
    p = 1 / (1 + np.exp(-np.clip(R.design_frozen(X, *R.intron_extras(d, keep, fa), m) @ np.array(m['w']), -30, 30)))
    cand = {}
    for c, k, x, a5, full in zip(d['chrom'], d['key'], p, d['cont5'], d['full']):
        kk = (c, tuple((int(i.split('-')[0]), int(i.split('-')[1]) + 1) for i in k.split(',')))   # the score's key is 0-based half-open
        if kk in rows: cand[kk] = (float(x), (a5 + 1) / (full + 1))
    good = choose(cand, fin, cut, t5)
    with open(out + '.tmp', 'w') as w:
        for k in sorted(good):
            st, e, n, g, t = rows[k]; at = f'gene_id "{g}"; transcript_id "{t}"; reads "{n}"; rescued "frac"; chain_score "{cand[k][0]:.3f}";'
            w.write(f'{k[0]}\tRustle\ttranscript\t{e[0][0]}\t{e[-1][1]}\t.\t{st}\t.\t{at}\n' + ''.join(f'{k[0]}\tRustle\texon\t{x}\t{y}\t.\t{st}\t.\t{at}\n' for x, y in e))
    os.replace(out + '.tmp', out)
    print(f'{len(good)} of {len(rows)} fraction-dropped chains kept (chain score >= {cut:g})')

if __name__ == '__main__':
    main()
