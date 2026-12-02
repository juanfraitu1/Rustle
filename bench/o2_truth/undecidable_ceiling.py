#!/usr/bin/env python3
"""PREREG row 2044 (docs/PREREG_undecidable_ceiling_2026-12-01.md): do the tied HG002 copies of an undecidable near-tied read
differ inside the read? If not, nothing in the read's sequence (clustering, linking, error correction) can place it.
  undecidable_ceiling.py CLASSES.tsv SEL.bam MAT.mmi PAT.mmi OUT.tsv
CLASSES.tsv = near_tie_classes.py's per-read table (class '2 undecidable'); SEL.bam = all records of those reads on CHM13 (the
primary's SEQ is mapped). Tied hits as tie_split.py; places as neutral_truth.same_place with the r1785 repair. A pair of tied hits
is compared on the copy sequence each implies over the read part both align (read with that hit's substitutions and indels
applied), so an indel placed differently on the two strands still compares equal."""
import sys, os, re, subprocess, collections
os.environ['NT_REPAIR'] = '1'
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import neutral_truth as NT
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan'); rc = lambda s: s.translate(COMP)[::-1]

def events(cigar, cs, rev):
    """(read length, aligned [s, e) in the mapped sequence's orientation, events) from one SAM record; events are
    ('S', pos, copy_base) / ('I', pos, read_bases_not_in_copy) / ('D', pos, copy_bases_missing_from_read), pos in input order."""
    ops = re.findall(r'(\d+)([MIDNSHP=X])', cigar); L = sum(int(n) for n, o in ops if o in 'MIS=XH')
    lead = int(ops[0][0]) if ops[0][1] in 'SH' else 0; q = lead; ev = []
    for t in re.findall(r'(:\d+|\*[a-z][a-z]|[+-][a-z]+|~[a-z]{2}\d+[a-z]{2})', cs):
        if t[0] == ':': q += int(t[1:])
        elif t[0] == '*': ev.append(('S', q, t[1].upper())); q += 1
        elif t[0] == '+': ev.append(('I', q, t[1:].upper())); q += len(t) - 1
        elif t[0] == '-': ev.append(('D', q, t[1:].upper()))
    s, e = lead, q
    if rev:   # back to the orientation of the sequence given to minimap2
        f = []
        for k, p, x in ev:
            if k == 'S': f.append((k, L - 1 - p, rc(x)))
            elif k == 'I': f.append((k, L - p - len(x), rc(x)))
            else: f.append((k, L - p, rc(x)))
        ev, s, e = f, L - e, L - s
    return L, s, e, sorted(ev, key=lambda x: (x[1], x[0] != 'D'))

def copy_seq(R, s, e, ev):
    """the copy's sequence over read positions [s, e) implied by the events"""
    sub = {p: x for k, p, x in ev if k == 'S'}; ins = {p: len(x) for k, p, x in ev if k == 'I'}
    dels = collections.defaultdict(str)
    for k, p, x in ev:
        if k == 'D': dels[p] += x
    out = []; i = s
    while i < e:
        if i in dels: out.append(dels[i])
        if i in ins: i += ins[i]; continue
        out.append(sub.get(i, R[i])); i += 1
    if e in dels: out.append(dels[e])
    return ''.join(out)

# self-check: one copy seen on both strands gives the same copy sequence; a deletion placed on either side of a homopolymer too
R = 'ACGTACGTAA'
a = events('10M', ':4*ga:5', False); b = events('10M', ':5*ct:4', True)
assert copy_seq(R, 0, 10, a[3]) == copy_seq(R, 0, 10, b[3]) == 'ACGTGCGTAA', (copy_seq(R, 0, 10, a[3]), copy_seq(R, 0, 10, b[3]))
R2 = 'AACCCGTT'
d1 = events('3M1D5M', ':3-c:5', False); d2 = events('2M1D6M', ':2-c:6', False)
assert copy_seq(R2, 0, 8, d1[3]) == copy_seq(R2, 0, 8, d2[3]) == 'AACCCCGTT'
i1 = events('2M1I5M', ':2+c:5', False); assert copy_seq(R2, 0, 8, i1[3]) == 'AACCGTT'

def main(classes, bam, mat, pat, out):
    import pysam
    U = {}; [U.__setitem__(r['read'], r['sub']) for r in __import__('csv').DictReader(open(classes), delimiter='\t') if r['class'] == '2 undecidable']
    seqs = {}
    for r in pysam.AlignmentFile(bam, check_sq=False):
        if r.query_name in U and not r.is_secondary and not r.is_supplementary and r.query_sequence: seqs[r.query_name] = r.query_sequence
    tmp = os.environ.get('TMPDIR', '.'); fa = f'{tmp}/undecidable.fa'
    with open(fa, 'w') as w:
        for q, s in seqs.items(): w.write(f'>{q}\n{s}\n')
    H = collections.defaultdict(list); th = os.environ.get('NT_THREADS', '16')
    for hap, mmi in (('mat', mat), ('pat', pat)):
        p = subprocess.Popen(['minimap2', '-a', '-x', 'splice:hq', '-uf', '--eqx', '--cs', '-N', '20', '-p', '0.5', '--secondary=yes', '-t', th, mmi, fa],
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
        for l in p.stdout:
            if l[0] == '@': continue
            f = l.rstrip('\n').split('\t'); fl = int(f[1])
            if fl & 4 or fl & 0x800: continue
            cs = next(t[5:] for t in f[11:] if t.startswith('cs:Z:')); nm = next(int(t[5:]) for t in f[11:] if t.startswith('NM:i:'))
            ops = re.findall(r'(\d+)([MIDNSHP=X])', f[5]); pos = int(f[3]) - 1; cur = pos; bl = []
            for n, op in ops:
                if op in 'MD=X': pos += int(n)
                elif op == 'N': bl.append((cur, pos)); pos += int(n); cur = pos
            bl.append((cur, pos)); al = sum(int(n) for n, op in ops if op in 'M=X')
            L, s, e, ev = events(f[5], cs, bool(fl & 16))
            assert L == len(seqs[f[0]]), (f[0], L, len(seqs[f[0]]))
            H[f[0]].append(((hap, f[2], int(f[3]) - 1, pos, nm, al, '-' if fl & 16 else '+', bl), s, e, ev))
        assert p.wait() == 0, hap
    C = collections.defaultdict(collections.Counter)
    with open(out, 'w') as w:
        w.write('read\tsub\ttied_hits\tplaces\tall_exact\tresult\tdiffering_bases\n')
        for q in sorted(U):
            hs = H.get(q, []); sub = U[q]
            best = min(hs, key=lambda h: (h[0][4], -h[0][5]), default=None)
            if best is None: res, ex, nd, np_ = 'no hit', 0, 0, 0
            else:
                org = [h for h in hs if h[0][4] == best[0][4] and h[0][5] >= 0.98 * best[0][5]]
                ex = int(all(h[0][4] == 0 for h in org)); within = cross = extent = False; nd = 0
                places = []
                for h in org:
                    if not any(NT.same_place(h[0], g[0]) for g in places): places.append(h)
                for i in range(len(org)):
                    for j in range(i + 1, len(org)):
                        a, b = org[i], org[j]
                        if NT.same_place(a[0], b[0]): continue
                        s, e = max(a[1], b[1]), min(a[2], b[2])
                        if abs(a[1] - b[1]) >= 10 or abs(a[2] - b[2]) >= 10: extent = True
                        ca, cb = copy_seq(seqs[q], s, e, a[3]), copy_seq(seqs[q], s, e, b[3])
                        if ca != cb:
                            d = sum(x != y for x, y in zip(ca, cb)) + abs(len(ca) - len(cb)); nd = max(nd, d)
                            if a[0][0] == b[0][0]: within = True
                            else: cross = True
                np_ = len(places)
                res = 'differ within a haplotype' if within else 'differ only between haplotypes' if cross else 'identical, extents differ' if extent else 'identical' if np_ > 1 else 'one place on remapping'
            w.write(f'{q}\t{sub}\t{len(hs)}\t{np_}\t{ex}\t{res}\t{nd}\n')
            for grp in ('all undecidable', sub):
                C[grp]['n'] += 1; C[grp][res] += 1; C[grp]['all tied hits exact'] += ex
    for grp in ['copies differ elsewhere', 'all undecidable'] + sorted(set(C) - {'copies differ elsewhere', 'all undecidable'}):
        c = C[grp]; n = c['n']
        if not n: continue
        lo = c['differ within a haplotype'] / n; up = (c['differ within a haplotype'] + c['differ only between haplotypes']) / n
        print(f'== {grp}: {n} reads; U_lo {lo:.3f}  U_up {up:.3f}')
        for k, v in sorted(c.items()):
            if k != 'n': print(f'  {k}\t{v}\t{v / n:.3f}')

if __name__ == '__main__':
    main(*sys.argv[1:6])
