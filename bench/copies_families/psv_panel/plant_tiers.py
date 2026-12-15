#!/usr/bin/env python3
"""row 2444 step 1: plant_tiers.py TAG FASTA OUTDIR [PAIRS_PER_TIER]  |  plant_tiers.py --selftest   (rules in PREREG.md, step 1)
Reads from real copy pairs of the family PAF, by identity tier, with two haplotypes per copy (het substitutions + alleles equal to
the partner's base at PSVs), ragged ends and HiFi-like errors. -> OUTDIR/reads.fq, OUTDIR/planted.tsv"""
import collections, csv, os, random, re, sys
sys.path.insert(0, '/home/hpc/v138da/v138da13/Rustle/bench/copies_families')
from family_sites import span_name, COMP
from site_reads import diffs

SEED, HET, CONV, PER_HAP, TRIM, ERR = 2444, 0.001, 0.05, 6, 20, 0.0005
TIERS = [('identical', 1.0, 1.01), ('>=0.999', .999, 1.0), ('0.995-0.999', .995, .999), ('0.99-0.995', .99, .995)]


def tier_of(i):
    return next((n for n, a, b in TIERS if a <= i < b), None)


def mutate(seq, rnd, err=ERR):
    """HiFi-like errors: substitution, insertion, deletion each `err` per base (shortcut: no homopolymer bias, upgrade if
    indel-heavy errors matter)"""
    out = []
    for b in seq:
        x = rnd.random()
        if x < err: continue                                     # deletion
        if x < 2 * err: out.append(rnd.choice('ACGT'))           # insertion before the base
        out.append(rnd.choice([c for c in 'ACGT' if c != b]) if 2 * err <= x < 3 * err else b)
    return ''.join(out)


def transcript(get, chrom, exons, strand, edits):
    """spliced sequence of exons (0-based half-open) with {genome pos: base} edits applied, in transcript orientation"""
    s = ''.join(edits.get(p, get(chrom, p)) for a, b in exons for p in range(a, b))
    return s.translate(COMP)[::-1] if strand == '-' else s


ASM = None      # step 10 (a): PLANT_FROM=assembly -> the run's g.multicopy.gtf transcripts, set in main


def asm_at(d):
    """exon lists of the assembly's transcripts on d's chromosome and strand that share exon bases with d"""
    tx, tb = ASM; out = []
    for t in sorted(set(tb.get((d['chrom'], d['exons'][0][0] // 100_000), ()))):
        c, st, ex = tx[t]
        if st == d['strand'] and any(min(b, f) > max(a, e) for a, b in ex for e, f in d['exons']): out.append(ex)
    return out


def main(tag, fasta, out, per_tier=150):
    import pysam
    F = pysam.FastaFile(fasta); cache = {}
    def get(c, p):
        k = (c, p // 100000)
        if k not in cache: cache[k] = F.fetch(c, k[1] * 100000, (k[1] + 1) * 100000).upper()
        s = cache[k]; i = p - k[1] * 100000
        return s[i] if i < len(s) else 'N'
    A = f'/anvme/workspace/v138da13-rustle/r2429_family_sites/{tag}/g.' if tag in ('kb', 'hg') else f'/anvme/workspace/v138da13-rustle/r2444_similar_copy_psvs/apes/{tag}/g.'   # step 6: the ape runs
    G, by_span = {}, {}
    global ASM
    if os.environ.get('PLANT_FROM') == 'assembly':
        from realign import load_gtf
        ASM = load_gtf(A + 'multicopy.gtf')
    for r in csv.DictReader(open(A + 'fam.copies.tsv'), delimiter='\t'):
        if r['exons'] in ('', '.', 'NA'): continue
        ex = [tuple(map(int, x.split('-'))) for x in r['exons'].split(',')]
        G[r['gene_id']] = dict(chrom=r['chrom'], strand=r['strand'], exons=ex, fam=r['family_id'], ls=int(r['locus_start']), le=int(r['locus_end']))
        for nm in (f"{r['chrom']}:{int(r['locus_start']) + 1}-{r['locus_end']}", f"{r['chrom']}:{r['locus_start']}-{r['locus_end']}"):
            by_span.setdefault(nm, r['gene_id'])
    pairs = {}
    for l in open(A + 'fam.loci.gated.paf'):
        p = l.rstrip('\n').split('\t')
        a, b = by_span.get(p[0]), by_span.get(p[5])
        if not a or not b or a == b or G[a]['fam'] != G[b]['fam'] or int(p[10]) < 500: continue
        cg = next((x[5:] for x in p[12:] if x.startswith('cg:Z:')), None)
        if cg is None: continue
        i = int(p[9]) / int(p[10]); k = frozenset((a, b))
        if i > pairs.get(k, (-1,))[0]:
            rec = (span_name(p[0]), span_name(p[5]), p[4], int(p[2]), int(p[3]), int(p[7]), int(p[8]), [(int(n), o) for n, o in re.findall(r'(\d+)([MID=X])', cg)])
            pairs[k] = (i, a, b, rec)
    rnd = random.Random(SEED); pick = collections.defaultdict(list)
    for k in sorted(pairs, key=lambda k: sorted(k)):
        t = tier_of(pairs[k][0])
        if t: pick[t].append(pairs[k])
    psv = collections.defaultdict(dict); planted = {}
    for t, _, _ in TIERS:
        rnd.shuffle(pick[t]); pick[t] = pick[t][:per_tier]
        for i, a, b, rec in pick[t]:
            planted.setdefault(a, t); planted.setdefault(b, t)
            for g, side in ((a, 'q'), (b, 't')):
                for pos, (own, other) in diffs(rec, side, get).items(): psv[g].setdefault(pos, other)
    n = collections.Counter()
    with open(out + '/reads.fq', 'w') as fq, open(out + '/planted.tsv', 'w') as w, open(out + '/haps.fa', 'w') as hf:   # haps.fa: step 4 truth, consumes no random numbers
        w.write('gene\tchrom\tlocus_start\tlocus_end\ttier\thet_sites\tconversion_alleles\n')
        for g in sorted(planted):
            d = G[g]; exonic = [p for a, b in d['exons'] for p in range(a, b)]
            edits = [{}, {}]
            for p in exonic:
                if rnd.random() < HET: h = rnd.randrange(2); edits[h][p] = rnd.choice([c for c in 'ACGT' if c != get(d['chrom'], p)])
            nh = sum(map(len, edits)); conv = 0
            ex = set(exonic)
            for p, other in sorted(psv[g].items()):
                if p in ex and rnd.random() < CONV: edits[rnd.randrange(2)][p] = other; conv += 1
            w.write(f"{g}\t{d['chrom']}\t{d['ls']}\t{d['le']}\t{planted[g]}\t{nh}\t{conv}\n")
            for h in (0, 1):
                exh = d['exons']
                if ASM:                                  # step 10 (a): one assembled isoform of this copy per haplotype
                    iso = [x for x in asm_at(d) if x != d['exons']]
                    if iso: exh = rnd.choice(iso)
                tx = transcript(get, d['chrom'], exh, d['strand'], edits[h]); hf.write(f'>{g}|{h}\n{tx}\n')
                for k in range(PER_HAP):
                    a, b = rnd.randint(0, TRIM), rnd.randint(0, TRIM)
                    s = mutate(tx[a:len(tx) - b], rnd)
                    if len(s) < 100: continue
                    fq.write(f'@{g}|{h}|{k}\n{s}\n+\n{"I" * len(s)}\n'); n[planted[g]] += 1
    print(f'{tag}: pairs per tier ' + ', '.join(f'{t} {len(pick[t])} (of {sum(tier_of(v[0]) == t for v in pairs.values())})' for t, _, _ in TIERS)
          + f'; genes {len(planted)}; reads ' + ', '.join(f'{t} {n[t]}' for t, _, _ in TIERS))


def selftest():
    rnd = random.Random(1)
    s = 'ACGT' * 2500; m = mutate(s, rnd)
    assert abs(len(m) - len(s)) < 40 and sum(a != b for a, b in zip(s, m[:len(s)])) > 0
    g = {('c', p): b for p, b in enumerate('AACCGGTTAA')}.get
    get = lambda c, p: g((c, p))
    assert transcript(get, 'c', [(0, 2), (4, 6)], '+', {}) == 'AAGG'
    assert transcript(get, 'c', [(0, 2), (4, 6)], '-', {1: 'T'}) == 'CCAT'
    assert tier_of(1.0) == 'identical' and tier_of(0.9995) == '>=0.999' and tier_of(0.996) == '0.995-0.999' and tier_of(0.98) is None
    global ASM
    ASM = ({'t1': ('c', '+', [(0, 50), (80, 120)]), 't2': ('c', '-', [(0, 50)]), 't3': ('c', '+', [(200, 300)])},
           {('c', 0): ['t1', 't2', 't3']})
    assert asm_at(dict(chrom='c', strand='+', exons=[(10, 60)])) == [[(0, 50), (80, 120)]]
    ASM = None
    print('selftest ok')


if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']: selftest()
    else:
        if len(sys.argv) > 5: SEED = int(sys.argv[5])          # row 2444 step 3: fresh seed
        main(sys.argv[1], sys.argv[2], sys.argv[3], *(int(x) for x in sys.argv[4:5]))
