#!/usr/bin/env python3
"""PREREG r2047 (docs/PREREG_cluster_private_2026-12-01.md): does clustering (copy_phasing, Strainy port) fix the primary's
wrong copies when the planted sample differs from the reference (plant.py --private / --het)?

  cluster_assign.py inputs PLANT_DIR SC X.bam OUT      -> OUT.copies.tsv, OUT.net.tsv for `copy_phasing run`
  cluster_assign.py score PLANT_DIR SC X.bam RUN       (RUN = copy_phasing --out prefix) -> counts on stdout
  cluster_assign.py --selftest
Judged per read at the UNIT level (units.tsv: reference-identical copies share a unit; no read can tell them apart),
reads of families with >= 2 units only. Primary copy = planted copy whose exons the primary record's aligned blocks
overlap most. Arm 'primary + clusters' = copy_phasing's copy where it assigns one (it assigns tied reads only), else the
primary; ABSTAIN / HOPELESS / new:N keep the primary."""
import sys, re, collections

def gtf_copies(plant):
    """copy -> (family, chrom, strand, sorted merged exons [(s, e)] 1-based closed)"""
    C = {}
    for l in open(plant + '/loci.gtf'):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1); fam = re.search(r'family "([^"]+)"', f[8]).group(1)
        C.setdefault(g, [fam, f[0], f[6], []])[3].append((int(f[3]), int(f[4])))
    for g, v in C.items():
        m = []
        for s, e in sorted(v[3]):
            if m and s <= m[-1][1] + 1: m[-1] = (m[-1][0], max(m[-1][1], e))
            else: m.append((s, e))
        v[3] = m
    return C

def units(plant):
    U = {}
    for l in list(open(plant + '/units.tsv'))[1:]:
        f = l.split('\t'); U[f[1]] = f[3]
    return U

def overlap(blocks, exons):
    return sum(max(0, min(e, b) - max(s, a) + 1) for a, b in blocks for s, e in exons)

def best_copy(chrom, blocks, C, byc):
    best, bo = None, 0
    for g in byc.get(chrom, ()):
        o = overlap(blocks, C[g][3])
        if o > bo: best, bo = g, o
    return best

def inputs(plant, sc, bam, out):
    import pysam
    C = gtf_copies(plant); fam_of = {g: v[0] for g, v in C.items()}
    with open(out + '.copies.tsv', 'w') as w:
        w.write('family_id\tcopy_idx\ttid\tchrom\tstart\tend\tstrand\texons\n')
        idx = collections.Counter()
        for g in sorted(C, key=lambda g: (C[g][0], g)):
            fam, c, st, ex = C[g]; w.write(f'{fam}\t{idx[fam]}\t{g}\t{c}\t{ex[0][0]}\t{ex[-1][1]}\t{st}\t' + ','.join(f'{s}-{e}' for s, e in ex) + '\n'); idx[fam] += 1
    R = collections.defaultdict(set)
    with pysam.AlignmentFile(bam) as b:
        for g, (fam, c, st, ex) in C.items():
            if c not in b.references: continue
            for r in b.fetch(c, max(0, ex[0][0] - 2000), ex[-1][1] + 2000):
                if not r.is_unmapped and not r.is_supplementary: R[fam].add(r.query_name)
    with open(out + '.net.tsv', 'w') as w:
        w.write('family\tread\tused\tvia\n')
        for fam in sorted(R):
            for q in sorted(R[fam]): w.write(f'{fam}\t{q}\t1\tB\n')

def judge(origin_u, primary_u, cp):
    """-> (primary right, combined right, kind of cp call)"""
    pr = primary_u == origin_u
    if cp is None: return pr, pr, 'none'
    if cp == 'new': return pr, pr, 'new'
    if cp == 'abstain': return pr, pr, 'abstain'
    return pr, cp == origin_u, 'placed'

def score(plant, sc, bam, run):
    import pysam
    C = gtf_copies(plant); U = units(plant); byc = collections.defaultdict(list)
    for g, v in C.items(): byc[v[1]].append(g)
    nunits = collections.defaultdict(set)
    for g, u in U.items(): nunits[C[g][0]].add(u)
    truth = {l.split('\t')[0]: l.split('\t')[1] for l in open(f'{plant}/{sc}.truth.tsv')}
    prim = {}
    for r in pysam.AlignmentFile(bam):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        prim[r.query_name] = best_copy(r.reference_name, [(a + 1, b) for a, b in r.get_blocks()], C, byc)
    cp = {}
    for l in list(open(run + '.copies.tsv'))[1:]:
        f = l.rstrip('\n').split('\t'); a = f[2]
        cp[f[1]] = U.get(a) if a in U else 'new' if a.startswith('new:') else 'abstain'
    K = collections.Counter()
    for q, g in truth.items():
        if len(nunits[C[g][0]]) < 2: continue
        o = U[g]; p = U.get(prim.get(q)); c = cp.get(q)
        pr, cr, kind = judge(o, p, c)
        K['reads'] += 1; K['primary wrong'] += not pr; K['tied (copy_phasing saw)'] += c is not None; K[f'cp {kind}'] += 1
        if kind == 'placed': K['cp placed right'] += cr; K['fixes'] += cr and not pr; K['breaks'] += pr and not cr
        K['combined wrong'] += not cr
    for k in ['reads', 'primary wrong', 'combined wrong', 'tied (copy_phasing saw)', 'cp placed', 'cp placed right', 'cp abstain', 'cp new', 'fixes', 'breaks']:
        print(f'{k}\t{K[k]}')

def selftest():
    assert overlap([(10, 20)], [(15, 30), (18, 40)]) == 6 + 3
    assert judge('u1', 'u2', 'u1') == (False, True, 'placed') and judge('u1', 'u1', 'new') == (True, True, 'new')
    assert judge('u1', 'u1', 'u2') == (True, False, 'placed') and judge('u1', None, None) == (False, False, 'none')
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    selftest() if a == ['--selftest'] else inputs(*a[1:5]) if a[0] == 'inputs' else score(*a[1:5])
