#!/usr/bin/env python3
"""PREREG r2051 (docs/PREREG_strainy_vs_port_2026-12-01.md), test D: the Strainy tool itself against our port (copy_phasing)
on HG002 truth families. Strainy's model (as SDA): a family's reads collapsed onto ONE copy, split into strains.

  strainy_vs_port.py prep CC_ALL_DIR GENOME.fa OUTDIR SEL.bam [SEL.bam ...]
      15 families (hash order) with >= 2 copies and 50-2000 truth-decided molecules in the given BAMs; per family
      OUTDIR/F/ref.fa (the copy holding most primaries, +-2 kb, + strand), reads.fq (every net read of the family with a
      sequence here), labels.tsv (read, origin copy or 'other' / 'undecided', primary right 0/1, near-tied 0/1)
  strainy_vs_port.py score CC_ALL_DIR OUTDIR        Strainy clusters (OUTDIR/F/strainy/intermediate/clusters/*.csv) and
      the port's (OUTDIR/port/dump.jsonl, copy_phasing re-run with --dump on the same reads) against the origin copy, on decided reads both cluster
  strainy_vs_port.py --selftest"""
import sys, os, csv, glob, hashlib, collections
from math import comb
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'famwise_eval'))
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
WIDE = os.environ.get('SVP_WIDE') == '1'

def ari(a, b):
    """adjusted Rand index of two labelings (dicts over the same keys)"""
    ks = list(a); n = len(ks)
    if n < 2: return float('nan')
    ct = collections.Counter((a[k], b[k]) for k in ks); A = collections.Counter(a[k] for k in ks); B = collections.Counter(b[k] for k in ks)
    s = sum(comb(v, 2) for v in ct.values()); sa = sum(comb(v, 2) for v in A.values()); sb = sum(comb(v, 2) for v in B.values())
    e = sa * sb / comb(n, 2); m = (sa + sb) / 2
    return 1.0 if m == e else (s - e) / (m - e)

def oracle_fix(cl, origin, wrong):
    """reads in `wrong` whose cluster's majority origin is their own origin"""
    maj = {}
    for c in set(cl.values()):
        maj[c] = collections.Counter(origin[k] for k in cl if cl[k] == c).most_common(1)[0][0]
    return sum(1 for k in wrong if k in cl and maj[cl[k]] == origin[k])

def copies(cc):
    C = collections.defaultdict(list)
    for r in csv.DictReader(open(cc + '/in.copies.tsv'), delimiter='\t'):
        C[r['family_id']].append((r['tid'], r['chrom'], int(r['start']), int(r['end']), r['strand']))
    return C

def prep(cc, genome, out, *bams):
    import pysam, records as R
    T = R.load_truth(cc + '/truth.tsv', cc + '/tie_split.tsv'); C = copies(cc)
    net = collections.defaultdict(set)
    for r in csv.DictReader(open(cc + '/in.net.tsv'), delimiter='\t'): net[r['family']].add(r['read'])
    recs = {}; seq = {}
    for b in bams:
        recs.update(R.load_records(b))
        for r in pysam.AlignmentFile(b, check_sq=False).fetch(until_eof=True):
            if not r.is_secondary and not r.is_supplementary and r.query_sequence:
                s = r.query_sequence; seq[r.query_name] = s.translate(COMP)[::-1] if r.is_reverse else s
    def copy_of(fam, chrom, s, e, strand=None):
        for tid, c, a, z, st in C[fam]:
            if c == chrom and a < e and s < z: return tid
        return None
    fa = pysam.FastaFile(genome); picked = []
    for fam in sorted(C, key=lambda f: hashlib.md5(f.encode()).hexdigest()):
        if len(C[fam]) < 2: continue
        rs = [q for q in net[fam] if q in seq and q in recs]
        dec = [q for q in rs if q in T and T[q].kind == 'one']
        if WIDE:  # r2055: every family whose decided reads come from >= 2 of its copies (>= 5 each), <= 5000 reads
            oc = collections.Counter(copy_of(fam, *T[q].loci[next(iter(T[q].origin))][:3]) for q in dec)
            oc.pop(None, None)
            if len(rs) > 5000 or sum(1 for v in oc.values() if v >= 5) < 2: continue
        elif not 50 <= len(dec) <= 2000: continue
        picked.append(fam); D = f'{out}/{fam}'; os.makedirs(D, exist_ok=True)
        prim = collections.Counter()
        for q in rs:
            p = next((r for r in recs[q] if r.primary), None)
            if p: prim[copy_of(fam, p.chrom, p.start, p.end)] += 1
        prim.pop(None, None)
        rep = max(C[fam], key=lambda x: prim[x[0]]); tid, c, a, z, st = rep
        s = fa.fetch(c, max(0, a - 2000), z + 2000).upper()
        open(f'{D}/ref.fa', 'w').write(f'>{fam}_{tid}\n{s}\n')
        with open(f'{D}/reads.fq', 'w') as w, open(f'{D}/labels.tsv', 'w') as lw:
            lw.write('read\torigin\tprimary_right\tnear_tied\n')
            for q in rs:
                w.write(f'@{q}\n{seq[q]}\n+\n{"I" * len(seq[q])}\n')
                t = T.get(q); o = 'undecided'; pr = ''; nt = int(R.near_tied(recs[q], 'ms'))
                if t is not None and t.kind == 'one':
                    i = next(iter(t.origin)); L = t.loci[i]; o = copy_of(fam, L[0], L[1], L[2]) or 'other'
                    p = next((r for r in recs[q] if r.primary), None)
                    pr = int(p is not None and R.locus_index(p, t) == i)
                lw.write(f'{q}\t{o}\t{pr}\t{nt}\n')
        print(fam, 'copies', len(C[fam]), 'reads', len(rs), 'decided', len(dec), 'representative', tid, f'{c}:{a}-{z}', flush=True)
        if len(picked) == 15 and not WIDE: break

def score(cc, out):
    import json
    port = {}  # the port re-run on the same reads with --dump: a read's label = the merged haplotype holding it (first)
    for l in open(out + '/port/dump.jsonl'):
        d = json.loads(l)
        for i, m in enumerate(d['merged']):
            for q in m['reads']: port.setdefault(q, f"{d['family']}:m{i}")
    rows = []
    for D in sorted(glob.glob(out + '/F*/labels.tsv')):
        fam = D.split('/')[-2]; L = {r['read']: r for r in csv.DictReader(open(D), delimiter='\t')}
        st = {}
        for f in glob.glob(os.path.dirname(D) + '/strainy/intermediate/clusters/clusters_*.csv'):
            if f.endswith('_MERGED.csv'): continue
            u = os.path.basename(f)
            for r in csv.DictReader(open(f)):
                st.setdefault(r['ReadName'], f'{u}:{r["Cluster"]}')
        dec = {q: r['origin'] for q, r in L.items() if r['origin'] not in ('undecided', 'other')}
        both = [q for q in dec if q in st and q in port]
        o = {q: dec[q] for q in both}
        a_s = ari({q: st[q] for q in both}, o); a_p = ari({q: port[q] for q in both}, o)
        wrong = [q for q in both if L[q]['primary_right'] == '0']
        fs = oracle_fix({q: st[q] for q in both}, o, wrong); fp = oracle_fix({q: port[q] for q in both}, o, wrong)
        ncopy = len(set(o.values())); rows.append((fam, len(L), len(dec), len(both), ncopy, len(set(st[q] for q in both)), len(set(port[q] for q in both)), a_s, a_p, len(wrong), fs, fp,
                                                  sum(1 for q in dec if q in st), sum(1 for q in dec if q in port)))
    print('family\treads\tdecided\tin_both\torigin_copies\tstrainy_clusters\tport_clusters\tARI_strainy\tARI_port\tprimary_wrong\toracle_fix_strainy\toracle_fix_port\tdecided_in_strainy\tdecided_in_port')
    for r in rows: print(*[f'{x:.3f}' if isinstance(x, float) else x for x in r], sep='\t')
    import statistics
    ok = [r for r in rows if r[3] >= 20 and r[4] >= 2 and r[7] == r[7] and r[8] == r[8]]
    if ok:
        ms = statistics.median(r[7] for r in ok); mp = statistics.median(r[8] for r in ok)
        print(f'families scored (>= 20 shared decided reads, >= 2 origin copies) {len(ok)}; median ARI Strainy {ms:.3f} port {mp:.3f}')
        print(f'D1 Strainy >= port + 0.10 -> {"HOLDS" if ms >= mp + 0.10 else "FAILS"}')
        print(f'oracle fixes of wrong primaries: Strainy {sum(r[10] for r in ok)} port {sum(r[11] for r in ok)} of {sum(r[9] for r in ok)}')

def selftest():
    assert ari({1: 'a', 2: 'a', 3: 'b', 4: 'b'}, {1: 'x', 2: 'x', 3: 'y', 4: 'y'}) == 1.0
    assert abs(ari({1: 'a', 2: 'b', 3: 'a', 4: 'b'}, {1: 'x', 2: 'x', 3: 'y', 4: 'y'}) + 0.5) < 1e-9
    assert oracle_fix({1: 'c', 2: 'c', 3: 'c'}, {1: 'A', 2: 'A', 3: 'B'}, [1, 3]) == 1
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a[0] == 'prep': prep(*a[1:4], *a[4:])
    else: score(*a[1:3])
