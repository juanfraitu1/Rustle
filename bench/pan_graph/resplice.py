#!/usr/bin/env python3
"""Register 2275: re-splice the isoforms of a family's spliced copies on the copies without transcripts, as a table,
without the graph. Input: a family folder of `family_splicing.py` (loci.fa, tx.gtf in locus coordinates).

    resplice.py table DIR [THREADS] [--every]   -> DIR/resplice.tsv.gz, DIR/resplice.isoforms.tsv   (minimap2, miniprot on PATH)
                                                --every: each copy is a target of the other copies' isoforms (register 2277)
    resplice.py score DIR...                 (each DIR also holds truth.gtf: the hidden models of the silent copies)
    resplice.py --selftest

table: isoform = a transcript with an intron; target = a copy with no such transcript. Every isoform of every spliced
copy against every target's bare locus sequence, two routes:
  dna      the spliced sequence, `minimap2 -c -x splice --secondary=no` (the `--direct` route of graph_compare.py)
  protein  its longest open reading frame (ATG to stop, >= 100 residues), `miniprot` with default settings
One row per isoform x target x route that aligns on the locus strand: matching bases, the introns placed (start0-end).
Nothing of the target but its sequence is used.
score (targets with a hidden model): per target ONE source copy = the spliced copy whose best isoform has the most
matching bases by dna (by protein when no isoform aligns as dna; ties by name); the target's introns = those placed
by that copy's isoforms, by dna, by protein, by both together. Also stated: every source copy together, introns placed
from two or more source copies, canonical introns, and per isoform by length and shortest exon."""
import sys, os, re, gzip, subprocess, collections, tempfile
from multiprocessing.pool import ThreadPool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
import graph_compare as C, graph_names as N
MIN_AA = 100

def paf_dna(out):                                               # minimap2 PAF -> {query: (matching bases, introns)}
    R = {}
    for l in out.splitlines():
        f = l.split('\t')
        if len(f) < 13 or f[4] != '+': continue
        p, I = int(f[7]), set()
        for n, op in re.findall(r'(\d+)([MIDN=X])', next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))):
            if op == 'N': I.add((p, p + int(n)))
            if op in 'MDN=X': p += int(n)
        m, J = R.get(f[0], (0, set())); R[f[0]] = (m + int(f[9]), J | I)
    return R

def paf_protein(out):                                           # miniprot PAF -> {query: (matching bases, introns)} of its best alignment
    R = {}
    for l in out.splitlines():
        f = l.split('\t')
        if len(f) < 13 or f[4] != '+' or (f[0] in R and R[f[0]][0] >= int(f[9])): continue
        t, I = int(f[7]), set()
        for n, op in re.findall(r'(\d+)([MIDFGNUV])', next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))):
            n = int(n)
            if op == 'M' or op == 'D': t += 3 * n
            elif op in 'FG': t += n
            elif op == 'N': I.add((t, t + n)); t += n
            elif op in 'UV': k = 1 if op == 'U' else 2; I.add((t + k, t + n - (3 - k))); t += n   # a codon split 1 | 2 (U) or 2 | 1 (V): n covers the intron and the codon
        R[f[0]] = (int(f[9]), I)
    return R

def isoforms(seq, T):                                           # -> {isoform id: (copy, spliced sequence, exons, protein)}, targets
    iso = {}
    for c in sorted(T):
        for t, ex in sorted(T[c].items()):
            if len(ex) < 2 or c not in seq: continue
            nt = ''.join(seq[c][s:e] for s, e in ex); a, b = N.orf(nt)
            iso[f'{c}|{t}'] = (c, nt, ex, ''.join(N.CODE.get(nt[i:i + 3], 'X') for i in range(a, b, 3)) if b - a >= 3 * MIN_AA else '')
    src = {v[0] for v in iso.values()}
    return iso, [c for c in seq if c not in src]

def table(d, threads=8, every=False):
    seq = C.fasta(os.path.join(d, 'loci.fa')); iso, targets = isoforms(seq, C.gtf_tx(os.path.join(d, 'tx.gtf')))
    if every: targets = list(seq)
    with open(os.path.join(d, 'resplice.isoforms.tsv'), 'w') as f:
        f.write('isoform\tsource\tlength\tintrons\tshortest_exon\tprotein_aa\n')
        for k, (c, nt, ex, pr) in iso.items(): f.write(f'{k}\t{c}\t{len(nt)}\t{len(ex) - 1}\t{min(e - s for s, e in ex)}\t{len(pr)}\n')
    prot = collections.defaultdict(list)                        # identical proteins are aligned once
    for k, v in iso.items():
        if v[3]: prot[v[3]].append(k)
    P = list(prot)
    with tempfile.TemporaryDirectory(dir=d) as w:
        with open(w + '/q.fa', 'w') as f:
            for k, v in iso.items(): f.write(f'>{k}\n{v[1]}\n')
        with open(w + '/p.faa', 'w') as f:
            for i, p in enumerate(P): f.write(f'>{i}\n{p}\n')
        def one(j):
            t = targets[j]; ref = f'{w}/t{j}.fa'; open(ref, 'w').write(f'>{t}\n{seq[t]}\n'); rows = []
            if iso:
                r = subprocess.run(['minimap2', '-c', '-x', 'splice', '--secondary=no', ref, w + '/q.fa'], capture_output=True, text=True)
                if r.returncode: raise RuntimeError('minimap2 failed: ' + r.stderr[-300:])
                rows += [(k, 'dna', m, I) for k, (m, I) in paf_dna(r.stdout).items()]
            if P:
                r = subprocess.run(['miniprot', '-t', '1', ref, w + '/p.faa'], capture_output=True, text=True)
                if r.returncode: raise RuntimeError('miniprot failed: ' + r.stderr[-300:])
                rows += [(k, 'protein', m, I) for i, (m, I) in paf_protein(r.stdout).items() for k in prot[P[int(i)]]]
            os.remove(ref)
            return ''.join(f"{iso[k][0]}\t{k}\t{t}\t{route}\t{m}\t{','.join(f'{a}-{b}' for a, b in sorted(I))}\n" for k, route, m, I in sorted(rows, key=lambda r: r[:2]) if iso[k][0] != t)
        with ThreadPool(threads) as pool, gzip.open(os.path.join(d, 'resplice.tsv.gz.tmp'), 'wt') as f:
            f.write('source\tisoform\ttarget\troute\tmatching_bases\tintrons\n')
            for s in pool.imap(one, range(len(targets))): f.write(s)
    os.replace(os.path.join(d, 'resplice.tsv.gz.tmp'), os.path.join(d, 'resplice.tsv.gz'))
    print(f'{d}: isoforms {len(iso)} of {len({v[0] for v in iso.values()})} spliced copies, with a protein {sum(bool(v[3]) for v in iso.values())}; targets {len(targets)}', flush=True)

LEN = [(0, '< 500'), (500, '500-999'), (1000, '1,000-1,999'), (2000, '2,000-3,999'), (4000, '>= 4,000')]
EXON = [(0, '< 20'), (20, '20-49'), (50, '50-99'), (100, '>= 100')]
def bin_of(x, B): return [n for lo, n in B if x >= lo][-1]

def score(dirs):
    tot = collections.Counter(); bins = collections.Counter(); arms = ('dna', 'protein', 'both', 'all_dna', 'all_both', 'two_sources')
    r = lambda C, a: f"{C[a, 'hit']}/{C[a, 'placed']}\t{C[a, 'hit'] / C[a, 'placed']:.3f}\t{C[a, 'hit'] / C['truth']:.3f}" if C[a, 'placed'] and C['truth'] else f"{C[a, 'hit']}/{C[a, 'placed']}\tNA\tNA"
    print('family\ttargets_with_model\ttruth_introns\t' + '\t'.join(f'{a}_hit/placed\t{a}_prec\t{a}_rec' for a in arms))
    for d in dirs:
        seq = C.fasta(os.path.join(d, 'loci.fa')); truth = C.gtf_tx(os.path.join(d, 'truth.gtf')); Cn = collections.Counter()
        info = {r['isoform']: r for r in (dict(zip(('isoform', 'source', 'length', 'introns', 'shortest_exon', 'protein_aa'), l.rstrip('\n').split('\t'))) for l in list(open(os.path.join(d, 'resplice.isoforms.tsv')))[1:])}
        rows = collections.defaultdict(list)
        for l in list(gzip.open(os.path.join(d, 'resplice.tsv.gz'), 'rt'))[1:]:
            s, k, t, route, m, I = l.rstrip('\n').split('\t'); rows[t].append((s, k, route, int(m), {tuple(map(int, x.split('-'))) for x in I.split(',') if x}))
        _, targets = isoforms(seq, C.gtf_tx(os.path.join(d, 'tx.gtf')))
        for t in targets:
            tj = C.introns(truth.get(t, {}))[0]
            if not tj: continue
            Cn['targets'] += 1; Cn['truth'] += len(tj); best = {'dna': {}, 'protein': {}}; by = collections.defaultdict(lambda: {'dna': set(), 'protein': set()})
            for s, k, route, m, I in rows.get(t, ()): best[route][s] = max(best[route].get(s, 0), m); by[s][route] |= I
            pick = best['dna'] or best['protein']; src = max(pick, key=lambda s: (pick[s], s)) if pick else None
            S = {'dna': by[src]['dna'] if src else set(), 'protein': by[src]['protein'] if src else set()}; S['both'] = S['dna'] | S['protein']
            S['all_dna'] = {i for s in by for i in by[s]['dna']}; S['all_both'] = {i for s in by for x in by[s].values() for i in x}
            n = collections.Counter(i for s in by for i in by[s]['dna'] | by[s]['protein']); S['two_sources'] = {i for i, k in n.items() if k >= 2}
            for a in arms: Cn[a, 'placed'] += len(S[a]); Cn[a, 'hit'] += len(S[a] & tj)
            Cn['canonical'] += sum(seq[t][a:a + 2] in ('GT', 'GC') and seq[t][b - 2:b] == 'AG' for a, b in S['both']); Cn['added'] += len(S['protein'] - S['dna']); Cn['added_hit'] += len((S['protein'] - S['dna']) & tj)
            Cn['no_source'] += src is None; Cn['protein_source'] += bool(src) and not best['dna']
            got = {(k, route): I for s, k, route, m, I in rows.get(t, ())}
            for k, v in info.items():                           # per isoform x target, every source copy
                for route in ('dna', 'protein'):
                    if route == 'protein' and not int(v['protein_aa']): continue
                    for kind, b in (('length', bin_of(int(v['length']), LEN)), ('shortest exon', bin_of(int(v['shortest_exon']), EXON))):
                        key = (route, kind, b); I = got.get((k, route)); bins[key, 'pairs'] += 1; bins[key, 'own'] += int(v['introns'])
                        if I is not None: bins[key, 'aligned'] += 1; bins[key, 'placed'] += len(I); bins[key, 'hit'] += len(I & tj)
        print(os.path.basename(d.rstrip('/')), Cn['targets'], Cn['truth'], *(r(Cn, a) for a in arms), sep='\t'); tot.update(Cn)
    print('POOLED', tot['targets'], tot['truth'], *(r(tot, a) for a in arms), sep='\t')
    print(f"\ntargets with a model {tot['targets']}: no isoform aligns {tot['no_source']}, source chosen by protein {tot['protein_source']}")
    print(f"both routes, one source: canonical {tot['canonical']} of {tot['both', 'placed']}; introns the protein route adds to the dna route {tot['added']}, of them in the hidden models {tot['added_hit']}")
    print('\nper isoform x target (every source copy; targets with a model)\nroute\tsplit\tbin\tpairs\taligned\tintrons placed / own introns\tplaced in the hidden models')
    f = lambda a, b: f'{a / b:.3f}' if b else 'NA'
    for route in ('dna', 'protein'):
        for kind, B in (('length', LEN), ('shortest exon', EXON)):
            for _, b in B:
                k = (route, kind, b)
                if bins[k, 'pairs']: print(route, kind, b, bins[k, 'pairs'], f(bins[k, 'aligned'], bins[k, 'pairs']), f(bins[k, 'placed'], bins[k, 'own']), f(bins[k, 'hit'], bins[k, 'placed']), sep='\t')

def selftest():
    import random; rnd = random.Random(7); R = lambda n: ''.join(rnd.choice('ACGT') for _ in range(n))
    assert paf_dna('q\t9\t0\t9\t+\tt\t99\t10\t40\t18\t20\t60\tcg:Z:5M20N4M1D\n')['q'] == (18, {(15, 35)})
    assert paf_protein('0\t9\t0\t9\t+\tt\t99\t10\t80\t27\t27\t0\tcg:Z:2M30U1M20V1M10N1M\n')['0'] == (27, {(17, 44), (51, 68), (72, 82)})
    assert bin_of(499, LEN) == '< 500' and bin_of(2000, LEN) == '2,000-3,999' and bin_of(20, EXON) == '20-49'
    codons = [c for c, a in N.CODE.items() if a != '*']; cds = 'ATG' + ''.join(rnd.choice(codons) for _ in range(140)) + 'TAA'
    intron = 'GT' + R(400) + 'AG'; five, three = R(40), R(60); A = five + cds[:199] + intron + cds[199:] + three        # the intron splits a codon 1 | 2
    mut = lambda s: ''.join(rnd.choice('ACGT') if rnd.random() < 0.03 else x for x in s)
    B = R(30) + mut(five + cds[:199]) + intron[:2] + mut(intron[2:-2]) + intron[-2:] + mut(cds[199:] + three)
    want = (30 + 40 + 199, 30 + 40 + 199 + len(intron))
    with tempfile.TemporaryDirectory() as d:
        open(d + '/loci.fa', 'w').write(f'>A\n{A}\n>B\n{B}\n')
        ex = [(0, 239), (239 + len(intron), len(A))]
        open(d + '/tx.gtf', 'w').write(''.join(f'A\tx\texon\t{s + 1}\t{e}\t.\t+\t.\ttranscript_id "t1";\n' for s, e in ex))
        open(d + '/truth.gtf', 'w').write(''.join(f'B\tx\texon\t{s + 1}\t{e}\t.\t+\t.\ttranscript_id "m";\n' for s, e in [(30, want[0]), (want[1], len(B))]))
        table(d, 1); rows = [l.rstrip('\n').split('\t') for l in gzip.open(d + '/resplice.tsv.gz', 'rt')][1:]
        assert [(r[0], r[1], r[2], r[3], r[5]) for r in rows] == [('A', 'A|t1', 'B', 'dna', f'{want[0]}-{want[1]}'), ('A', 'A|t1', 'B', 'protein', f'{want[0]}-{want[1]}')], rows
        score([d])
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a[:1] == ['table'] and len([x for x in a if x != '--every']) in (2, 3): e = '--every' in a; a = [x for x in a if x != '--every']; table(a[1], int(a[2]) if len(a) == 3 else 8, e)
    elif len(a) >= 2 and a[0] == 'score': score(a[1:])
    else: sys.exit(__doc__)
