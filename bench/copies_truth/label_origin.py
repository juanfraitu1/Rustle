#!/usr/bin/env python3
"""Labels of a labelled GTF against the read origin truth of row 1785 (register 2257).

    label_origin.py READS.tsv LABELLED.gtf      (READS.tsv = r1785 truth: read, stratum, lead, status, picks, origin_loci, loci)

A decidable read touches the locus (gene_id) its placement shares the most exon bases with (>= 50, same strand); it
originates there when that placement is one of its origins. Per copies_status: loci, judged (>= 2 touching reads), judged
with >= 1 originating read."""
import sys, re, collections

def load_loci(gtf):
    ex = collections.defaultdict(list); st = {}
    for l in open(gtf):
        f = l.rstrip('\n').split('\t')
        if len(f) < 9: continue
        g = re.search(r'gene_id "([^"]+)"', f[8])
        if not g: continue
        if f[2] == 'exon': ex[(g.group(1), f[0], f[6])].append((int(f[3]) - 1, int(f[4])))
        s = re.search(r'copies_status "([^"]+)"', f[8])
        if s: st[g.group(1)] = s.group(1)
    idx = collections.defaultdict(list)   # (chrom, 100 kb bin) -> loci
    for (g, c, s), e in ex.items():
        e.sort(); m = [list(e[0])]
        for a, b in e[1:]:
            if a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
            else: m.append([a, b])
        for b in range(m[0][0] // 100000, m[-1][1] // 100000 + 1): idx[(c, b)].append((g, s, m))
    return idx, st

def locus_of(idx, c, a, b, s):
    best, bg = 49, None
    for g, gs, m in {id(x): x for k in range(a // 100000, b // 100000 + 1) for x in idx.get((c, k), ())}.values():
        if gs in '+-' and s in '+-' and gs != s: continue
        n = sum(max(0, min(b, y) - max(a, x)) for x, y in m)
        if n > best or (n == best and bg is not None and g > bg): best, bg = n, g
    return bg

def score(reads, idx):
    touch, orig = collections.Counter(), collections.Counter()
    for l in reads:
        f = l.rstrip('\n').split('\t')
        if len(f) < 7 or f[3] != 'decidable': continue
        o = set(f[5].split(',')); seen = set()
        for h in f[6].split(';'):
            i, c, span, s = h.split(':')[:4]; a, b = map(int, span.split('-'))
            g = locus_of(idx, c, a, b, s)
            if g is None: continue
            if g not in seen: touch[g] += 1; seen.add(g)
            if i in o and ('o', g) not in seen: orig[g] += 1; seen.add(('o', g))
    return touch, orig

def selftest():
    import tempfile, os
    d = tempfile.mkdtemp(); g = os.path.join(d, 'g.gtf')
    row = lambda c, a, b, gid, lab: f'{c}\tx\texon\t{a}\t{b}\t.\t+\t.\tgene_id "{gid}"; transcript_id "{gid}.1"; copies_status "{lab}";\n'
    open(g, 'w').write(row('c', 101, 300, 'A', 'expressed') + row('c', 1001, 1200, 'B', 'homology_only'))
    idx, st = load_loci(g)
    rd = lambda o: f'r\tS1\t9\tdecidable\tp\t{o}\t0:c:100-300:+:AS9;1:c:1000-1200:+:AS8;2:c:5000-5100:+:AS1'
    t, o = score([rd('0'), rd('0'), 'x\tS1\t9\ttie\tp\t0,1\t0:c:100-300:+:AS9'], idx)
    assert t == {'A': 2, 'B': 2} and o == {'A': 2} and st == {'A': 'expressed', 'B': 'homology_only'}
    print('label_origin selftest ok')

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest(); sys.exit()
    idx, st = load_loci(sys.argv[2]); touch, orig = score(open(sys.argv[1]), idx)
    for lab in ('expressed', 'shared', 'homology_only'):
        loci = [g for g, s in st.items() if s == lab]; j = [g for g in loci if touch[g] >= 2]; w = sum(orig[g] > 0 for g in j)
        print(f'{lab}\tloci {len(loci)}\ttouched {sum(touch[g] > 0 for g in loci)}\tjudged {len(j)}\twith an originating read {w}\t{w / max(1, len(j)):.3f}')
