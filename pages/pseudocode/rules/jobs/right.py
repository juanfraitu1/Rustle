#!/usr/bin/env python3
"""right.py RUN_DIR REF.gtf ES.bam HEART.bam > ../tables/right.json: what the Rules tab draws. RUN_DIR = the folder rules/ of arms.sbatch. Needs pysam, about 40 s on 16 cores.
sirv = spike-in transcripts with introns, reported and right, per library and arm; gene = the spike-in gene with most known transcripts; genes = one example per rule.
Examples (fixed before looking, 30 Dec 2026): mouse ES and heart; named protein-coding gene that no other annotated gene overlaps, span up to 30 kb, main transcript with 3 to 9 exons, every transcript
Rustle reports there is in the annotation. 'clean': without the rule the same transcripts plus others; 'gain': one of them is reported only with the rule. Order: most transcripts (up to 3), then most reads."""
import collections, glob, json, os, random, sys
from multiprocessing import Pool
PICK = [('floor1', 'clean'), ('frac0', 'clean'), ('end_resc0', 'gain'), ('oneread0', 'gain')]
chain = lambda t: (t['c'], t['s'], tuple((a[1], b[0]) for a, b in zip(t['e'], t['e'][1:])))
att = lambda s, k: s.split(k + ' "')[1].split('"')[0] if k + ' "' in s else ''
def gtf(p, pre):
    d = {}
    for l in open(p):
        if not l.startswith(pre): continue
        f = l.rstrip('\n').split('\t')
        if f[2] == 'transcript': d.setdefault(att(f[8], 'transcript_id'), {}).update(c=f[0], s=f[6], g=att(f[8], 'gene_id'), n=att(f[8], 'gene_name'), t=att(f[8], 'gene_type'), r=float(att(f[8], 'reads') or 0), k=float(att(f[8], 'count') or 0))
        elif f[2] == 'exon': d.setdefault(att(f[8], 'transcript_id'), {}).setdefault('e', []).append((int(f[3]), int(f[4])))
    for i, t in d.items(): t['e'].sort(); t['id'] = i
    return list(d.values())
def load(a): return a, gtf(a[2], a[3])
def reads(bam, c, a, b):
    import pysam
    for r in pysam.AlignmentFile(bam).fetch(c, a, b):
        if r.is_secondary or r.is_supplementary: continue
        p = s = r.reference_start; e = []
        for o, n in r.cigartuples:
            if o == 3: e.append((s + 1, p)); p += n; s = p
            elif o in (0, 2, 7, 8): p += n
        yield e + [(s + 1, p)]
def main(run, ref, *bams):
    bams = dict(zip(('es', 'heart'), bams)); jobs = [('ref', '', ref, ('chr', 'SIRV'))]
    for s in bams:
        for d in glob.glob(f'{run}/{s}/*/'):
            p = d + 'x.final.gtf'; p = p if os.path.exists(p) else d + 'x.gtf'; n = d.split('/')[-2]; jobs.append((s, n, p, ('chr', 'SIRV') if n in ['base'] + [x for x, _ in PICK] else ('SIRV',)))
    with Pool(16) as P: R = {a[:2]: v for a, v in P.imap_unordered(load, jobs, 1)}
    sv = lambda k: {chain(t): t for t in R[k] if t['c'].startswith('SIRV') and len(t['e']) > 1}
    T = sv(('ref', '')); out = dict(known=len(T), sirv={s: {n: [len(sv((s, n))), len(T.keys() & sv((s, n)))] for q, n in sorted(R) if q == s} for s in bams})
    top = collections.Counter(c[0] for c in T).most_common(1)[0][0]; B = sv(('es', 'base'))
    out['gene'] = dict(name=top, tx=[dict(e=t['e'], found=B[c]['e'] if c in B else None, r=B[c]['r'] if c in B else 0) for c, t in T.items() if c[0] == top], extra=[t['e'] for c, t in B.items() if c[0] == top and c not in T])
    g = collections.defaultdict(list)
    for t in R['ref', '']:
        if t['c'].startswith('chr'): g[t['g']].append(t)
    span = {k: (v[0]['c'], min(t['e'][0][0] for t in v), max(t['e'][-1][1] for t in v)) for k, v in g.items()}; bins = collections.defaultdict(list)
    for k, (c, a, b) in span.items():
        for i in range(a // 10000, b // 10000 + 1): bins[c, i].append(k)
    over = lambda c, a, b: {k for i in range(a // 10000, b // 10000 + 1) for k in bins.get((c, i), ()) if span[k][1] <= b and span[k][2] >= a}
    ok = {k for k, (c, a, b) in span.items() if b - a <= 30000 and g[k][0]['t'] == 'protein_coding' and g[k][0]['n'] and over(c, a, b) == {k}}
    def by(k):
        d = collections.defaultdict(list)
        for t in R[k]:
            for x in over(t['c'], t['e'][0][0], t['e'][-1][1]) & ok: d[x].append(t)
        return d
    on = {s: by((s, 'base')) for s in bams}; out['genes'] = []
    for arm, kind in PICK:
        best = []
        for s in bams:
            off = by((s, arm))
            for k, v in on[s].items():
                A = collections.defaultdict(list); [A[chain(t)].append(t) for t in g[k] if len(t['e']) > 1]; b = {chain(t): t for t in v}; o = {chain(t): t for t in off.get(k, []) if len(t['e']) > 1}
                if any(c not in A for c in b) or not 3 <= len(max(v, key=lambda t: t['k'])['e']) <= 9: continue
                if (b.keys() <= o.keys() and o.keys() - b.keys()) if kind == 'clean' else b.keys() - o.keys(): best.append((min(3, len(b)), sum(t['k'] for t in v), s, k, A, b, o))
        _, _, s, k, A, b, o = max(best, key=lambda x: x[:2]); c, lo, hi = span[k]; Q = collections.defaultdict(list); rnd = random.Random(1); allr = list(reads(bams[s], c, lo, hi))
        for e in allr: Q[tuple((x[1], y[0]) for x, y in zip(e, e[1:]))].append(e)
        def some(ch, n): v = Q[ch[2]]; return rnd.sample(v, min(n, len(v)))
        near = lambda t: min(A[chain(t)], key=lambda r: abs(r['e'][0][0] - t['e'][0][0]) + abs(r['e'][-1][1] - t['e'][-1][1]))
        rows = [dict(ann=near(t)['e'], id=near(t)['id'], e=t['e'], r=t['r'], exact=len(Q[ch[2]]), reads=some(ch, 4), new=ch not in o) for ch, t in sorted(b.items(), key=lambda x: -x[1]['k'])]
        rest = sorted((ch for ch in o if ch not in b), key=lambda ch: -o[ch]['r'])
        only = next((ch for ch in b if ch not in o), None) if arm == 'oneread0' else None
        prove = [] if not only else [dict(i=i, n=sum(any(x[1] == i[0] and y[0] == i[1] for x, y in zip(e, e[1:])) for e in allr) - 1) for i in only[2]]
        part = [e for e in allr if only and len(e) > 1 and tuple((x[1], y[0]) for x, y in zip(e, e[1:])) != only[2] and any((x[1], y[0]) in only[2] for x, y in zip(e, e[1:]))]
        out['genes'].append(dict(arm=arm, kind=kind, candidates=len(best), name=g[k][0]['n'], id=k, set=s, c=c, s=g[k][0]['s'], tx=rows, others=[dict(e=o[ch]['e'], r=o[ch]['r'], reads=some(ch, 2)) for ch in rest], prove=prove, part=sorted(part, key=lambda e: -sum(q - p for p, q in e))[:4]))
        print(arm, kind, len(best), g[k][0]['n'], s, [(t['r'], t['exact'], t['new']) for t in rows], [x['r'] for x in out['genes'][-1]['others']], prove, len(part), file=sys.stderr)
    json.dump(out, sys.stdout, separators=(',', ':'))
if __name__ == '__main__': main(*sys.argv[1:])
