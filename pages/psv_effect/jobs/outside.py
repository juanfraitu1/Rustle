#!/usr/bin/env python3
"""outside.py RUN_FOLDER_OF_ROW_2611 GENOME OUT.json [ROWS.tsv]: row 2638. Each gene with a partner >= 0.995 identical (the partner reduce.py takes): the two gene spans
with 10 kb on each side aligned directly (minimap2 asm20 --cs); substitutions and indels sorted by the place in the gene: exon, intron, flank.   --selftest"""
import collections, csv, json, os, re, statistics, subprocess, sys, tempfile
from multiprocessing import Pool
CS = re.compile(r'(:\d+|\*[a-z][a-z]|[+-][a-z]+)'); F = 10000; KIND = ('exon', 'intron', 'flank')
def place(ex, p): return 'flank' if p < ex[0][0] or p >= ex[-1][1] else 'exon' if any(a <= p < b for a, b in ex) else 'intron'
def covered(ex, a, b):
    o = lambda x, y: max(0, min(b, y) - max(a, x)); e = sum(o(x, y) for x, y in ex); g = o(ex[0][0], ex[-1][1]); return dict(exon=e, intron=g - e, flank=b - a - g)
def count(line, ex, off):   # target = the gene itself, forward on the genome; ex in genome coordinates, off = start of the target sequence
    f = line.split('\t'); t = int(f[7]) + off; c = {k: [0, 0, 0] for k in KIND}
    for k, v in covered(ex, t, int(f[8]) + off).items(): c[k][0] = v
    for o in CS.findall(next(x[5:] for x in f[12:] if x.startswith('cs:Z:'))):
        if o[0] == ':': t += int(o[1:])
        elif o[0] == '*': c[place(ex, t)][1] += 'n' not in o; t += 1
        else: c[place(ex, t)][2] += 1; t += len(o) - 1 if o[0] == '-' else 0
    return c
def paired(line, A, a0, B, b0):   # matched bases in an exon of the gene that lie opposite an exon of the partner (a tandem neighbour in the flank is not the partner)
    f = line.split('\t'); t = int(f[7]) + a0; fw = f[4] == '+'; q = (int(f[2]) if fw else int(f[3])) + b0; n = 0; s = 1 if fw else -1
    for o in CS.findall(next(x[5:] for x in f[12:] if x.startswith('cs:Z:'))):
        k = int(o[1:]) if o[0] == ':' else 1 if o[0] == '*' else len(o) - 1
        if o[0] == ':':
            for x, y in A:
                u, v = max(t, x), min(t + k, y)
                if u < v: g, h = sorted((q + s * (u - t), q + s * (v - t))); n += sum(max(0, min(h, d) - max(g, c)) for c, d in B)
        if o[0] != '+': t += k
        if o[0] != '-': q += s * k
    return n
def one(a):
    g, p, A, B, fa = a; import pysam; G = pysam.FastaFile(fa); s = {}
    for n, x in (('t', A), ('q', B)): c, ex = x; o = max(0, ex[0][0] - F); s[n] = (o, G.fetch(c, o, min(ex[-1][1] + F, G.get_reference_length(c))).upper())
    with tempfile.TemporaryDirectory() as d:
        for n in s: open(f'{d}/{n}.fa', 'w').write(f'>{n}\n{s[n][1]}\n')
        L = subprocess.run(['minimap2', '-c', '--cs', '-x', 'asm20', '-t', '1', 't.fa', 'q.fa'], capture_output=True, text=True, check=True, cwd=d).stdout.splitlines()
    ex = A[1]; o = s['t'][0]; body = lambda l: (lambda c: c['exon'] + c['intron'])(covered(ex, int(l.split('\t')[7]) + o, int(l.split('\t')[8]) + o))
    if not L: return g, p, None, 0
    l = max(L, key=lambda l: paired(l, ex, o, B[1], s['q'][0]))
    if not paired(l, ex, o, B[1], s['q'][0]): return g, p, None, 0
    return g, p, count(l, ex, o), body(l) / (ex[-1][1] - ex[0][0])
def main(R, fa, out, rows=None):
    T = {}
    for r in csv.DictReader(open(f'{R}/genes.tsv'), delimiter='\t'): T[r['gene']] = (r['chrom'], [tuple(map(int, x.split('-'))) for x in r['exons'].split(',')], r['name'])
    best = {}; tx = {}
    for r in csv.DictReader(open(f'{R}/pairs.tsv'), delimiter='\t'):
        i, p = float(r['identity']), int(r['psv'])
        if i >= .995:
            for g, h in ((r['a'], r['b']), (r['b'], r['a'])):
                if g not in best or (i, -p) > best[g][:2]: best[g] = (i, -p, h); tx[g] = int(r['matches']) + p
    with Pool() as P: V = P.map(one, [(g, h, T[g][:2], T[h][:2], fa) for g, (_, _, h) in best.items()], 1)
    psv = {g: -b[1] for g, b in best.items()}; ok = [v for v in V if v[2] and v[3] >= .8]; no = [v for v in ok if psv[v[0]] == 0 and v[2]['exon'][1] == 0]
    size = lambda g: sum(b - a for a, b in T[g][1]); fu = [v for v in ok if tx[v[0]] >= .97 * size(v[0])]
    if rows:
        with open(rows, 'w') as w:
            w.write('gene\tname\tpartner\tpsv_transcript\tspan_aligned\t' + '\t'.join(f'{k}_{x}' for k in KIND for x in ('bases', 'sub', 'indel')) + '\n')
            for g, h, c, b in V: w.write('\t'.join(map(str, [g, T[g][2], T[h][2], psv[g], f'{b:.3f}', *([x for k in KIND for x in c[k]] if c else ['NA'] * 9)])) + '\n')
    def group(S):
        hit = lambda f: sum(map(f, S)); r = {k: dict(bases=sum(v[2][k][0] for v in S), sub=sum(v[2][k][1] for v in S), indel=sum(v[2][k][2] for v in S), median=statistics.median(v[2][k][1] for v in S), genes=hit(lambda v: v[2][k][1] > 0)) for k in KIND}
        return dict(n=len(S), introns=hit(lambda v: v[2]['intron'][0] > 0), outside=hit(lambda v: v[2]['intron'][1] + v[2]['flank'][1] > 0), nothing=hit(lambda v: not sum(sum(v[2][k][1:]) for k in KIND)), **r)
    D = dict(genes=len(V), no_psv=sum(p == 0 for p in psv.values()), aligned=len(ok), full=len(fu), agree=sum(abs(v[2]['exon'][1] - psv[v[0]]) <= 1 for v in fu), all=group(ok), none=group(no), some=group([v for v in ok if v not in no]))
    json.dump(D, open(out, 'w'), indent=1); print(json.dumps(D, indent=1))
def selftest():
    ex = [(100, 110), (120, 130)]; l = '\t'.join(['q', '50', '0', '50', '+', 't', '60', '5', '55', '0', '0', '0', 'cs:Z::10*ac:7+gg:3-tt:8*ga:18'])
    c = count(l, ex, 90); assert c == {'exon': [20, 2, 0], 'intron': [10, 0, 2], 'flank': [20, 0, 0]} or print(c)
    B = [(1, 11), (21, 31)]; assert paired(l, ex, 90, B, 0) == 5 + 6 and paired(l, ex, 90, [(60, 90)], 0) == 0 or print(paired(l, ex, 90, B, 0))
    assert [place(ex, p) for p in (99, 100, 110, 129, 130)] == ['flank', 'exon', 'intron', 'exon', 'flank']; print('ok')
if __name__ == '__main__': selftest() if sys.argv[1:] == ['--selftest'] else main(*sys.argv[1:])
