#!/usr/bin/env python3
"""PREREG row 2045 (docs/PREREG_new_copy_alleles_2026-12-01.md): are the molecules row 1823's copy_phasing put on "new" copies
HG002's own alleles of a reference copy?
  new_copy_alleles.py names RUN.copies.tsv TRUTH.tsv TIE_SPLIT.tsv > NAMES      kind-one molecules assigned new:* or ABSTAIN, in
                                                                             families with a new:* molecule
  new_copy_alleles.py score RUN.copies.tsv TRUTH.tsv TIE_SPLIT.tsv SEL.bam MAT.mmi PAT.mmi OUT.tsv
D = NM on the truth's origin CHM13 locus - lowest NM over HG002 mat / pat hits: the read's differences from CHM13 that the
individual's genome explains."""
import sys, os, csv, collections
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, '..', 'famwise_eval'))
os.environ.setdefault('NT_REPAIR', '1')
import records as R

def pick(run, truth, ts):
    T = R.load_truth(truth, ts); A = {}; fam = {}
    for r in csv.DictReader(open(run), delimiter='\t'):
        t = T.get(r['read'])
        if t is None or t.kind != 'one': continue
        g = 'new' if r['assigned'].startswith('new:') else 'abstain' if r['assigned'] == 'ABSTAIN' else None
        if g: A[r['read']] = (g, r['assigned'], r['family']); fam.setdefault(r['family'], set()).add(g)
    keep = {f for f, gs in fam.items() if 'new' in gs}
    return T, {q: v for q, v in A.items() if v[2] in keep}

def score(run, truth, ts, bam, mat, pat, out):
    import pysam, neutral_truth as NT
    T, A = pick(run, truth, ts); recs = R.load_records(bam); nm = collections.defaultdict(list); seq = {}
    for r in pysam.AlignmentFile(bam):
        if r.is_unmapped or r.is_supplementary or r.query_name not in A: continue
        nm[r.query_name].append((r.reference_name, r.reference_start, r.reference_end, '-' if r.is_reverse else '+', r.get_tag('NM')))
        if not r.is_secondary and r.query_sequence: seq[r.query_name] = r.query_sequence
    tmp = os.environ.get('TMPDIR', '.'); fa = f'{tmp}/q.fa'
    with open(fa, 'w') as w:
        for q, s in seq.items(): w.write(f'>{q}\n{s}\n')
    HH = collections.defaultdict(list)
    for hap, mmi in (('mat', mat), ('pat', pat)):
        for k, v in NT.hap_hits(fa, mmi, hap).items(): HH[k] += v
    C = collections.defaultdict(collections.Counter); CL = collections.defaultdict(collections.Counter); n_new_clear = 0
    with open(out, 'w') as w:
        w.write('read\tgroup\tnear\tfamily\tassigned\tNM_ref\tNM_mat\tNM_pat\tD\tbetter_hap\taligned\n')
        for q, (g, asg, f) in sorted(A.items()):
            t = T[q]
            if q not in recs or q not in seq: C[g]['no records'] += 1; continue
            near = 'near' if R.near_tied(recs[q], 'ms') else 'clear'
            o = next(iter(t.origin)); c, s, e, st, _ = t.loci[o]
            on = [x[4] for x in nm[q] if x[0] == c and x[3] == st and x[1] < e and s < x[2]]
            hm = {h: min((x[4] for x in HH.get(q, []) if x[0] == h), default=None) for h in ('mat', 'pat')}
            if not on or all(v is None for v in hm.values()): C[g + ':' + near]['unmeasured'] += 1; continue
            ref = min(on); hg = min(v for v in hm.values() if v is not None); d = ref - hg
            bh = 'equal' if hm['mat'] == hm['pat'] else 'mat' if hm['pat'] is None or (hm['mat'] is not None and hm['mat'] < hm['pat']) else 'pat'
            al = max((x[5] for x in HH.get(q, [])), default=0)
            w.write(f'{q}\t{g}\t{near}\t{f}\t{asg}\t{ref}\t{hm["mat"]}\t{hm["pat"]}\t{d}\t{bh}\t{al}\n')
            k = g + ':' + near; C[k]['n'] += 1; C[k]['D>=2' if d >= 2 else 'D=1' if d == 1 else 'D<=0'] += 1; C[k]['better ' + bh] += 1
            if g == 'new' and near == 'clear': CL[(f, asg)]['n'] += 1; CL[(f, asg)]['D>=2'] += d >= 2; CL[(f, asg)][bh] += 1
    for k in ('new:clear', 'abstain:clear', 'new:near', 'abstain:near'):
        c = C[k]; n = c['n']
        print(f'== {k}: {n} molecules' + (f"; unmeasured {c['unmeasured']}" if c['unmeasured'] else ''))
        for x in ('D>=2', 'D=1', 'D<=0', 'better mat', 'better pat', 'better equal'):
            print(f'  {x}\t{c[x]}\t{c[x] / max(1, n):.3f}')
    a, b = C['new:clear'], C['abstain:clear']; sa, sb = a['D>=2'] / max(1, a['n']), b['D>=2'] / max(1, b['n'])
    verdict = ('ALLELES' if sa >= 0.5 and sa >= 2 * sb else 'READ-SIDE' if a['D<=0'] / max(1, a['n']) >= 0.5 else 'MIXED')
    print(f'decision: share D>=2 new {sa:.3f} v control {sb:.3f} (ratio {sa / max(1e-9, sb):.2f}); D<=0 new {a["D<=0"] / max(1, a["n"]):.3f} -> {verdict}')
    print('new clusters (family, cluster): molecules, share D>=2, mat / pat / equal')
    for (f, asg), c in sorted(CL.items(), key=lambda x: -x[1]['n']):
        print(f'  {f}\t{asg}\t{c["n"]}\t{c["D>=2"] / c["n"]:.2f}\t{c["mat"]}/{c["pat"]}/{c["equal"]}')

if __name__ == '__main__':
    if sys.argv[1] == 'names':
        _, A = pick(*sys.argv[2:5]); print('\n'.join(sorted(A)))
    else:
        score(*sys.argv[2:9])
