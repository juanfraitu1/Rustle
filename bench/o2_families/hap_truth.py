#!/usr/bin/env python3
"""Row 2330: the phased products of hap_phase.py (HAP_FASTA) against the parents' assemblies of the same individual.
    hap_truth.py windows PREFIX.hap.callable.bed REF.fa > windows.fa       one window per gene: its callable span + 1 kb; name gene|chrom|start
    hap_truth.py sites MAT.paf PAT.paf PREFIX.hap.vcf PREFIX.hap.callable.bed GROUPS [SKIP]
        PAFs = windows.fa on each parent, minimap2 -c --cs. GROUPS = name:chr1,chr2;name2:chr3. SKIP = chrX:0-100,chrX:500-900 (left out)
    hap_truth.py seqs MAT.paf PAT.paf PREFIX.hap.fa                        PAFs = PREFIX.hap.fa on each parent, minimap2 -c -x splice:hq
    hap_truth.py --selftest
Rules: docs/PREREG_phased_variants_2026-12-10.md."""
import sys, os, re, collections
COMP = str.maketrans('ACGT', 'TGCA'); FLANK = 1000; MAPQ = 20


def differences(cs, strand, qs, qe):
    """PAF cs of a window (query) on a parent (target) -> {window pos: the parent's base on the window's strand; '-' = the parent lacks it}"""
    out = {}; p = 0
    for op, x in re.findall(r'([:*+\-~])([^:*+\-~]+)', cs):
        at = lambda k=0: qs + p + k if strand == '+' else qe - p - k - 1
        if op == ':': p += int(x)
        elif op == '*': out[at()] = x[0].upper() if strand == '+' else x[0].upper().translate(COMP); p += 1
        elif op == '+':
            for k in range(len(x)): out[at(k)] = '-'
            p += len(x)
    return out


def chunks(paf):
    """{window: [(start, end, differences)] primary chains, longest first}"""
    out = collections.defaultdict(list)
    for l in open(paf):
        f = l.rstrip('\n').split('\t'); cs = next((t[5:] for t in f[12:] if t.startswith('cs:Z:')), None)
        if cs is None or 'tp:A:P' not in f[12:] or int(f[11]) < MAPQ: continue
        out[f[0]].append((int(f[2]), int(f[3]), differences(cs, f[4], int(f[2]), int(f[3]))))
    for v in out.values(): v.sort(key=lambda c: c[0] - c[1])
    return out


def base(ch, p):
    """the parent's base at window pos p: '=' as the reference, None not covered"""
    for a, b, d in ch:
        if a <= p < b: return d.get(p, '=')
    return None


def judge(mat, pat, vcf, bed, groups, skip=''):
    P = [chunks(mat), chunks(pat)]; grp = {c: n for x in groups.split(';') for n, cs in [x.split(':')] for c in cs.split(',')}
    sk = collections.defaultdict(list)
    for x in filter(None, skip.split(',')): c, a, b = re.fullmatch(r'(.+):(\d+)-(\d+)', x).groups(); sk[c].append((int(a), int(b)))
    out_ = lambda c, p: any(a <= p < b for a, b in sk[c])
    span = collections.defaultdict(list)
    for l in open(bed):
        c, a, b, g = l.split(); span[g].append((c, int(a), int(b)))
    win = {g: f'{g}|{v[0][0]}|{max(0, min(a for _, a, _ in v) - FLANK)}' for g, v in span.items()}
    calls = {}
    for l in open(vcf):
        if l[0] == '#': continue
        f = l.rstrip('\n').split('\t'); gt = f[9].split(':')[0]
        calls[f[0], int(f[1]) - 1] = (f[3], f[4], f[6] + ('' if f[6] != 'PASS' or 'BS=' not in f[7] or f[7].endswith('HAP') else ' other block'), f[7].split('GENE=')[1].split(';')[0] + '|' + f[9].split(':')[1], None if '/' in gt else gt.index('1') // 2)
    n = collections.Counter(); side = collections.defaultdict(list); false = collections.Counter()
    dump = open(os.environ['HAP_TRUTH_DUMP'], 'w') if os.environ.get('HAP_TRUTH_DUMP') else None          # per site: call rows and truth rows
    for (c, p), (ref, alt, flt, g, h) in calls.items():
        g, ps = g.split('|')
        G = grp.get(c)
        if G is None or out_(c, p): continue
        n[G, flt, 'sites'] += 1; q = p - int(win[g].rsplit('|', 1)[1]); b = [base(x.get(win[g], ()), q) for x in P]
        if None in b:
            n[G, flt, 'not judged'] += 1
            if dump: dump.write(f'call\t{c}\t{p}\t{ref}\t{alt}\t{flt}\t{g}\tnot_judged:{b[0]}{b[1]}\n')
            continue
        k = 'heterozygous' if (b[0] == alt) != (b[1] == alt) else 'both parents carry it' if b[0] == alt else 'in neither parent'
        n[G, flt, k] += 1
        if dump: dump.write(f'call\t{c}\t{p}\t{ref}\t{alt}\t{flt}\t{g}\t{k}\n')
        if k == 'in neither parent': false[G, flt, ref + '>' + alt] += 1; false[G, flt, 'near'] += any(base(x.get(win[g], ()), q + e) != base(y.get(win[g], ()), q + e) for x, y in [P] for e in range(-5, 6))
        if k == 'heterozygous' and flt.startswith('PASS'): side[G, g, ps].append((b[1] == alt) ^ h)          # per phase set: parent of the changed base against its haplotype
    for g, v in span.items():          # the parents' heterozygous substitutions inside the callable regions
        G = grp.get(v[0][0]); w0 = int(win[g].rsplit('|', 1)[1]); ch = [x.get(win[g], ()) for x in P]
        if G is None: continue
        n[G, 'callable bp'] += sum(b - a for c, a, b in v if not out_(c, a))
        for q in {q for x in ch for _, _, d in x for q in d}:
            p = q + w0; b = [base(x, q) for x in ch]
            if None in b or '-' in b or b[0] == b[1] or out_(v[0][0], p) or not any(a <= p < e for _, a, e in v): continue
            n[G, 'truth'] += 1; hit = calls.get((v[0][0], p))
            if hit and hit[1] in b: n[G, 'truth found'] += hit[2] != 'editing'; n[G, 'truth found PASS'] += hit[2].startswith('PASS'); n[G, 'truth found HAP'] += hit[2] == 'PASS'
            if dump: dump.write(f"truth\t{v[0][0]}\t{p}\t{b[0]}\t{b[1]}\t{hit[2] if hit and hit[1] in b else 'missed'}\t{g}\t.\n")
    r = lambda a, b: f'{a} of {b} = {a / max(1, b):.3f}'
    for G in sorted(set(grp.values())):
        print(f"== {G}: callable {n[G, 'callable bp'] / 1e6:.2f} Mb")
        for flt in ('PASS', 'PASS other block', 'dense', 'third', 'editing', 'lone'):
            j = n[G, flt, 'sites'] - n[G, flt, 'not judged']
            print(f"  {flt}: sites {n[G, flt, 'sites']}, judged {j}; heterozygous {r(n[G, flt, 'heterozygous'], j)}; both parents carry it {n[G, flt, 'both parents carry it']}; in neither parent {n[G, flt, 'in neither parent']}"
                  f" (A>G or T>C {false[G, flt, 'A>G'] + false[G, flt, 'T>C']}; the parents differ within 5 bp {false[G, flt, 'near']}); per callable Mb {n[G, flt, 'sites'] / max(1e-9, n[G, 'callable bp'] / 1e6):.2f}")
        print(f"  recall: parents' heterozygous substitutions in callable regions {n[G, 'truth']}; in the VCF, not editing {r(n[G, 'truth found'], n[G, 'truth'])}; as PASS {r(n[G, 'truth found PASS'], n[G, 'truth'])}; as PASS in the gene's own block {r(n[G, 'truth found HAP'], n[G, 'truth'])}")
        gs = [v for (x, _, _), v in side.items() if x == G and len(v) >= 2]; wrong = sum(min(sum(v), len(v) - sum(v)) for v in gs)
        print(f"  phase: blocks with >= 2 heterozygous PASS sites {len(gs)}; sites on the wrong side {r(wrong, sum(map(len, gs)))}; blocks without a wrong site {r(sum(len(set(v)) == 1 for v in gs), len(gs))}")


def seqs(mat, pat, fa):
    seq = {}; d = [{}, {}]
    for l in open(fa):
        if l[0] == '>': k = l[1:].split()[0]
        else: seq[k] = l.strip()
    for i, p in enumerate((mat, pat)):
        for l in open(p):
            f = l.split('\t'); nm = next((int(t[5:]) for t in f[12:] if t.startswith('NM:i:')), None)
            if nm is None or 'tp:A:P' not in l: continue
            x = nm + int(f[1]) - (int(f[3]) - int(f[2])); d[i][f[0]] = min(x, d[i].get(f[0], x))          # differences + unaligned bases
    n = collections.Counter(); gene = collections.defaultdict(set)
    for t in sorted({k[:-3] for k in seq}):
        a, b = t + '.h0', t + '.h1'
        if a not in seq or b not in seq: n['one haplotype only'] += 1; continue
        if seq[a] == seq[b]: n['both haplotypes, same sequence'] += 1; continue
        n['both haplotypes, sequences differ'] += 1
        if any(k not in x for k in (a, b) for x in d) or d[0][a] == d[1][a] or d[0][b] == d[1][b]: n['  not decided by the parents'] += 1; continue
        n['  decided'] += 1; pa, pb = d[1][a] < d[0][a], d[1][b] < d[0][b]; n['  opposite parents'] += pa != pb
        n['  exact on its parent, both'] += min(d[0][a], d[1][a]) == 0 and min(d[0][b], d[1][b]) == 0
    for k, v in n.items(): print(k, v)
    print(f"T1 opposite parents {n['  opposite parents']} of {n['  decided']} = {n['  opposite parents'] / max(1, n['  decided']):.3f}")


def main():
    if sys.argv[1:] == ['--selftest']:
        assert differences(':3*ag:2+tt:1-c:2', '+', 10, 21) == {13: 'A', 16: '-', 17: '-'}
        assert differences(':3*ag:2', '-', 10, 16) == {12: 'T'}          # walked from the window's end, bases complemented
        assert base([(0, 50, {5: 'A'}), (40, 90, {45: 'C'})], 45) == '=' and base([(0, 50, {5: 'A'})], 5) == 'A' and base([(0, 50, {})], 60) is None
        import tempfile, os, io, contextlib
        with tempfile.TemporaryDirectory() as t:          # gene g: window starts at 0 (span 1000-1100); sites 1010 (het, mat), 1020 (het, pat), 1030 (neither), truth-only 1040
            w = lambda n, s: open(f'{t}/{n}', 'w').write(s)
            paf = lambda cs: f'g|c|0\t2100\t0\t2100\t+\tc\t9999\t0\t2100\t2100\t2100\t60\ttp:A:P\tcs:Z:{cs}\n'
            w('m.paf', paf(':1010*ga:29*ta:1060')); w('p.paf', paf(':1020*ca:1079')); w('bed', 'c\t1000\t1100\tg\n')
            w('vcf', '#h\n' + ''.join(f'c\t{p + 1}\t.\tA\t{a}\t.\t{f}\tGENE=g\tGT:PS\t{gt}:1\n' for p, a, f, gt in ((1010, 'G', 'PASS', '1|0'), (1020, 'C', 'PASS', '0|1'), (1030, 'G', 'PASS', '1|0'))))
            b = io.StringIO()
            with contextlib.redirect_stdout(b): judge(f'{t}/m.paf', f'{t}/p.paf', f'{t}/vcf', f'{t}/bed', 'all:c')
            o = b.getvalue(); assert 'heterozygous 2 of 3' in o and 'in neither parent 1 (A>G or T>C 1; the parents differ within 5 bp 0)' in o and 'in the VCF, not editing 2 of 3' in o and 'wrong side 0 of 2' in o, o
            w('fa', '>t.h0\nAAAA\n>t.h1\nAACA\n>u.h0\nGG\n'); q = lambda k, nm: f'{k}\t4\t0\t4\t+\tc\t9\t0\t4\t4\t4\t60\tNM:i:{nm}\ttp:A:P\n'
            w('sm', q('t.h0', 0) + q('t.h1', 1)); w('sp', q('t.h0', 1) + q('t.h1', 0)); b = io.StringIO()
            with contextlib.redirect_stdout(b): seqs(f'{t}/sm', f'{t}/sp', f'{t}/fa')
            assert 'T1 opposite parents 1 of 1' in b.getvalue() and 'one haplotype only 1' in b.getvalue(), b.getvalue()
        print('hap_truth selftest ok'); return
    if sys.argv[1] == 'windows':
        import pysam
        F = pysam.FastaFile(sys.argv[3]); span = {}
        for l in open(sys.argv[2]):
            c, a, b, g = l.split(); s = span.get(g, (c, 10**12, 0)); span[g] = (c, min(s[1], int(a)), max(s[2], int(b)))
        for g, (c, a, b) in span.items(): lo = max(0, a - FLANK); print(f'>{g}|{c}|{lo}\n{F.fetch(c, lo, min(b + FLANK, F.get_reference_length(c)))}')
    elif sys.argv[1] == 'sites': judge(*sys.argv[2:8])
    else: seqs(*sys.argv[2:5])


if __name__ == '__main__': main()
