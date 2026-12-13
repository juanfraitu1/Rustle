#!/usr/bin/env python3
"""PREREG r2049 (docs/PREREG_read_length_reach_2026-12-01.md), test C: is the limit of placing HG002's near ties the read length?

  read_length_reach.py observed CLASSES.tsv SEL.bam                 C1: decidable share of judged near ties by read length
  read_length_reach.py reach CLASSES.tsv SEL.bam MAT.mmi PAT.mmi MAT.fa PAT.fa OUT.tsv
        C2: undecidable reads remapped to HG002 mat / pat as row 2044 does; for every pair of tied places in ONE haplotype,
        how many genomic bases beyond the read's ends (either side, read orientation) until the two copies differ
  read_length_reach.py --selftest"""
import sys, os, re, subprocess, collections
os.environ['NT_REPAIR'] = '1'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
CAP = 50000
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
BINS = [(0, 1500), (1500, 2500), (2500, 4000), (4000, 10 ** 9)]
STEPS = [100, 500, 1000, 2000, 5000, 10000, 20000, 50000]

def classes(path):
    import csv
    return {r['read']: r['class'] for r in csv.DictReader(open(path), delimiter='\t')}

def lengths(bam, want):
    import pysam
    L = {}
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if r.query_name in want and not r.is_secondary and not r.is_supplementary: L[r.query_name] = r.infer_read_length()
    return L

def observed(cls_tsv, bam):
    C = classes(cls_tsv); want = {q for q, c in C.items() if c[0] in '23456'}; L = lengths(bam, want)
    K = collections.Counter()
    for q in want:
        if q not in L: continue
        b = next(i for i, (a, z) in enumerate(BINS) if a <= L[q] < z); K[(b, 'n')] += 1; K[(b, 'dec')] += C[q][0] != '2'
    sh = []
    for i, (a, z) in enumerate(BINS):
        n = K[(i, 'n')]; d = K[(i, 'dec')]; sh.append(d / n if n else 0); print(f'read length {a}-{z if z < 10 ** 9 else "inf"}\tjudged near ties {n}\tdecidable {d}\tshare {d / max(1, n):.3f}')
    print(f'C1 longest / shortest bin {sh[-1] / max(1e-9, sh[0]):.2f} -> {"HOLDS" if sh[-1] >= 1.5 * sh[0] else "FAILS"}')

def outward(fa, contig, start, end, strand, side, n):
    """n genomic bases beyond the hit, walking away from the read's 5' ('L') or 3' ('R') end, in read orientation"""
    clen = fa.get_reference_length(contig)
    if (side == 'L') == (strand == '+'):   # genomic left of the span, walking down
        a = max(0, start - n); s = fa.fetch(contig, a, start).upper()[::-1]
    else:
        z = min(clen, end + n); s = fa.fetch(contig, end, z).upper()
    return s.translate(COMP) if strand == '-' else s

def first_diff(x, y):
    """distance to the first differing base; a sequence that ends first (contig end) counts as no difference seen -> CAP"""
    for i, (u, v) in enumerate(zip(x, y)):
        if u != v: return i + 1
    return CAP + 1

def reach(cls_tsv, bam, mat, pat, matfa, patfa, out):
    import pysam
    import neutral_truth as NT
    C = classes(cls_tsv); U = {q for q, c in C.items() if c == '2 undecidable'}
    seqs = {}
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if r.query_name in U and not r.is_secondary and not r.is_supplementary and r.query_sequence: seqs[r.query_name] = r.query_sequence
    tmp = os.environ.get('TMPDIR', '.'); fq = f'{tmp}/c2.fa'
    with open(fq, 'w') as w:
        for q, s in seqs.items(): w.write(f'>{q}\n{s}\n')
    H = collections.defaultdict(list); th = os.environ.get('NT_THREADS', '16')
    for hap, mmi in (('mat', mat), ('pat', pat)):
        p = subprocess.Popen(['minimap2', '-a', '-x', 'splice:hq', '-uf', '--eqx', '-N', '20', '-p', '0.5', '--secondary=yes', '-t', th, mmi, fq],
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        for l in p.stdout:
            if l[0] == '@': continue
            f = l.rstrip('\n').split('\t'); fl = int(f[1])
            if fl & 4 or fl & 0x800: continue
            nm = next(int(t[5:]) for t in f[11:] if t.startswith('NM:i:'))
            ops = re.findall(r'(\d+)([MIDNSHP=X])', f[5]); pos = int(f[3]) - 1; cur = pos; bl = []
            for n, op in ops:
                if op in 'MD=X': pos += int(n)
                elif op == 'N': bl.append((cur, pos)); pos += int(n); cur = pos
            bl.append((cur, pos)); al = sum(int(n) for n, op in ops if op in 'M=X')
            H[f[0]].append((hap, f[2], int(f[3]) - 1, pos, nm, al, '-' if fl & 16 else '+', bl))
        assert p.wait() == 0, hap
    FA = {'mat': pysam.FastaFile(matfa), 'pat': pysam.FastaFile(patfa)}
    K = collections.Counter(); need_all = []
    with open(out, 'w') as w:
        w.write('read\tread_length\tplaces_mat\tplaces_pat\tneed\n')
        for q in sorted(U):
            hs = H.get(q, [])
            if not hs: K['no hit'] += 1; continue
            best = min(hs, key=lambda h: (h[4], -h[5])); org = [h for h in hs if h[4] == best[4] and h[5] >= 0.98 * best[5]]
            P = collections.defaultdict(list)
            for h in org:
                if not any(NT.same_place(h, g) for g in P[h[0]]): P[h[0]].append(h)
            need = None
            for hap, pl in P.items():
                for i in range(len(pl)):
                    for j in range(i + 1, len(pl)):
                        a, b = pl[i], pl[j]
                        d = min(first_diff(outward(FA[hap], a[1], a[2], a[3], a[6], s, CAP), outward(FA[hap], b[1], b[2], b[3], b[6], s, CAP)) for s in 'LR')
                        need = d if need is None else max(need, d)
            w.write(f'{q}\t{len(seqs[q])}\t{len(P["mat"])}\t{len(P["pat"])}\t{"NA" if need is None else need}\n')
            if need is None: K['no two places in one haplotype'] += 1
            else: need_all.append(need)
    n = len(need_all); print(f'undecidable reads {len(U)}; with two tied places in one haplotype {n}; {dict(K)}')
    for s in STEPS:
        k = sum(1 for x in need_all if x <= s); print(f'extension <= {s} bases (one side)\t{k}\t{k / max(1, n):.3f}')
    k = sum(1 for x in need_all if x <= 5000) / max(1, n)
    print(f'C2 separated within 5 kb {k:.3f} -> {"HOLDS" if k >= 0.5 else "FAILS"}')

def selftest():
    assert first_diff('ACGT', 'ACGA') == 4 and first_diff('ACG', 'ACG') == CAP + 1 and first_diff('', 'A') == CAP + 1
    class F:
        s = 'AAAACCCCGGGGTTTT'
        def get_reference_length(self, c): return len(self.s)
        def fetch(self, c, a, z): return self.s[a:z]
    f = F()
    assert outward(f, 'c', 4, 8, '+', 'L', 3) == 'AAA' and outward(f, 'c', 4, 8, '+', 'R', 3) == 'GGG'
    assert outward(f, 'c', 4, 8, '-', 'L', 2) == 'CC' and outward(f, 'c', 4, 8, '-', 'R', 2) == 'TT'
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a[0] == 'observed': observed(*a[1:3])
    else: reach(*a[1:8])
