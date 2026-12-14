#!/usr/bin/env python3
"""Haplotype-aware family graphs (row 2304, docs/PREREG_hap_graph_2026-12-10.md): a family's copies cut from the reference
AND from the haplotype assemblies of one individual, as the paths of one variation graph (minimap2 + seqwish, the build of
psv_colors.py). A path is named SAMPLE#HAPLOTYPE#PLACE; a bubble is labelled from the names alone.

  hap_graph.py panel  LABELS.tsv CARRY.tsv SKIP,FAMILIES SPEC...   -> the candidate families in hash order (family, copies, carrying reads)
  hap_graph.py build  OUT FAMILY SPEC...        -> OUT/FAMILY/{loci.fa,paths.tsv,listing.tsv,graph.gfa} + a soundness line
  hap_graph.py sites  OUT FAMILY                -> OUT/FAMILY/sites.tsv (one line per bubble and reference place) + counts
  hap_graph.py truth  OUT CHAIN.gz CALLS.vcf.gz REGIONS.bed FAMILY...   heterozygous sites against published calls of the individual
  hap_graph.py phase  OUT READS.bam FAMILY...                           do reads carry one haplotype's alleles along the read
  hap_graph.py labels copies.gtf TIES.tsv.gz READS.bam OUT.tsv THREADS [MASK.tsv]   the per-copy test of psv_labels.py (rule 3);
                      a mismatch at a MASK position (contig, 0-based position) is not read. PSV_DUMP=FILE: locus, carrying read
  hap_graph.py mask   OUT FAMILY...             -> stdout: contig, position of every base where a place varies among its paths
  hap_graph.py carry  LABELS.tsv OUT TRUTH.tsv[,TRUTH.tsv] BASE.carry.tsv MASKED.carry.tsv FAMILY...
  hap_graph.py tied   LABELS.tsv copies.gtf TIES.tsv.gz READS.bam OUT TRUTH.tsv[,TRUTH.tsv] OUT.tsv THREADS FAMILY...   row 2305, part 1
  hap_graph.py causes LABELS.tsv copies.gtf TIES.tsv.gz READS.bam OUT TRUTH.tsv[,..] CARRY.tsv HITS.tsv OUT.tsv THREADS SPEC... -- FAMILY...   row 2305, part 2
  hap_graph.py hits   READS.fa LABEL=INDEX.mmi ...   -> stdout: read, label, contig, start, end of its best haplotype hits (neutral_truth.hap_hits)
  hap_graph.py --selftest

Row 2305 (docs/PREREG_hap_prize_2026-12-10.md). A TIED read = a read the tie table lists at >= 2 loci within 10 ms; it is ON the
panel when every one of its loci overlaps exactly one reference copy and all of them are places of one family graph. Per
pair of its places and bubble that the read's record covers at both: the bubble SEPARATES THE REFERENCE when the two
reference alleles differ, and SEPARATES THE HAPLOTYPES when they are equal but the allele sets of the two places' paths
differ. Class: today (some bubble separates the reference) / haplotypes (none does, some separates the haplotypes) /
undecidable (the rest; 'unknown' when a tied place has no placed haplotype). A haplotypes read POINTS to a place when, at
its single-base haplotype bubbles, its base is on that place's paths everywhere and off every other tied place's paths
somewhere.

SPEC = SAMPLE#HAPLOTYPE=GENOME.fa,COPIES.tsv[,PLACES.cp.tsv] (tables of own_genome_sim.py); the first SPEC is the reference,
its copies are the PLACES. A haplotype copy takes the name of a place when its row is RIGHT at copy level and no other copy
of that haplotype claims the place; every other haplotype copy keeps its own name and is LISTED (in the graph, with no
place); a place with no copy on a haplotype is listed as missing. Nothing is forced.
A bubble = a site of psv_colors.site_colors (substitutions of equal length, vg ultrabubbles, no folded repeat). Per bubble,
over the places (paths without a place are not read):
  PSV      every place carries one allele on all its paths, and two places differ
  allelic  some place carries two alleles (its paths differ), and the places that carry one allele all carry the same
  mixed    some place carries two alleles, and the one-allele places differ among themselves
shortcut: reads are read at the reference path's coordinates from a linear BAM (RNA reads are spliced, GraphAligner is not);
align to the graph itself when unspliced reads or sites off the reference path are wanted.
shortcut: `truth` trusts that the chain file covers each source base once (UCSC *.over.chain)."""
import sys, os, re, gzip, bisect, hashlib, collections
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'copies_truth'))
RC = str.maketrans('ACGTNacgtn', 'TGCANtgcan'); FLIP = {'+': '-', '-': '+'}
MAXSPAN, MINCOPIES, MAXCOPIES = 200_000, 2, 30

def table(p):
    rows = [l.rstrip('\n').split('\t') for l in open(p)]
    return [dict(zip(rows[0], r)) for r in rows[1:]]

def specs(args):                                                # -> [(label, fasta, copies.tsv, cp.tsv or None)]
    out = []
    for s in args:
        lab, r = s.split('=', 1); r = r.split(','); out.append((lab, r[0], r[1], r[2] if len(r) > 2 else None))
    return out

def members(fam, S):
    """-> paths [(name, label, contig, start, end)], listing [(label, copy, status, place)]"""
    ref = S[0]; refc = [r for r in table(ref[2]) if r['family_id'] == fam]; places = {r['gene_id'] for r in refc}
    paths = [(f"{ref[0]}#{r['gene_id']}", ref[0], r['chrom'], int(r['start']), int(r['end'])) for r in refc]; lst = []
    for lab, _, cop, cp in S[1:]:
        st = {r['copy']: r for r in table(cp)}; mine = [r for r in table(cop) if r['family_id'] == fam]
        right = lambda r: (lambda s: s['right_copy'] if s and s['status'] == 'RIGHT' and s['level'] == 'copy' and s['right_copy'] in places else None)(st.get(r['gene_id']))
        claims = collections.Counter(right(r) for r in mine); got = set()
        for r in mine:
            p = right(r); ok = p is not None and claims[p] == 1
            why = 'placed' if ok else 'listed: place claimed by several copies' if p else 'listed: ' + (st[r['gene_id']]['status'] if r['gene_id'] in st else 'no row')
            paths.append((f"{lab}#{p if ok else r['gene_id']}", lab, r['chrom'], int(r['start']), int(r['end']))); lst.append((lab, r['gene_id'], why, p if ok else '.'))
            if ok: got.add(p)
        lst += [(lab, '.', 'missing', p) for p in sorted(places - got)]
    return paths, lst

def spelled(seq, walk): return ''.join(seq[n] if o == '+' else seq[n].translate(RC)[::-1] for n, o in walk)

def build(out, fam, *sp):
    import pysam, psv_colors as PC
    S = specs(sp); d = f'{out}/{fam}'; os.makedirs(d, exist_ok=True); paths, lst = members(fam, S); fa = {s[0]: pysam.FastaFile(s[1]) for s in S}
    assert len({p[0] for p in paths}) == len(paths), 'path names not unique'
    inp = {n: fa[lab].fetch(c, a, b).upper() for n, lab, c, a, b in paths}
    with open(d + '/loci.fa', 'w') as w: w.write(''.join(f'>{n}\n{s}\n' for n, s in inp.items()))
    with open(d + '/paths.tsv', 'w') as w: w.write(''.join('\t'.join(map(str, p)) + '\n' for p in paths))
    with open(d + '/listing.tsv', 'w') as w: w.write(''.join('\t'.join(x) + '\n' for x in lst))
    seq, P = PC.gfa(PC.build(d + '/loci.fa', d, os.environ.get('HG_THREADS', '8')))
    exact = sum(spelled(seq, P[n]) == s for n, s in inp.items() if n in P); n = collections.Counter(x[2].split(':')[0] for x in lst)
    print(f'{fam}\tpaths {len(inp)}\tspelled exactly {exact}\treference copies {sum(p[1] == S[0][0] for p in paths)}\t' + '\t'.join(f'{k} {v}' for k, v in sorted(n.items())), flush=True)

def walk_sites(seq, paths, keep):
    """-> {site: {path: (allele (node, orientation) in the site's orientation, offset of the allele in the path, path runs against the site)}}"""
    out = collections.defaultdict(dict)
    for n, w in paths.items():
        off = 0; offs = []
        for x, _ in w: offs.append(off); off += len(seq[x])
        for i in range(1, len(w) - 1):
            a, x, b = w[i - 1], w[i], w[i + 1]; r = ((b[0], FLIP[b[1]]), (x[0], FLIP[x[1]]), (a[0], FLIP[a[1]]))
            fl = not (a, b) <= (r[0], r[2]); k = (r[0], r[2]) if fl else (a, b)      # the orientation rule of psv_colors.triples
            if k in keep: out[k][n] = (r[1] if fl else x, offs[i], fl)
    return out

def classify(al):
    """al {place: set of alleles on its paths} -> 'PSV' | 'allelic' | 'mixed' | None (one allele in all)"""
    if len(set().union(*al.values())) < 2: return None
    const = {next(iter(v)) for v in al.values() if len(v) == 1}
    return 'PSV' if all(len(v) == 1 for v in al.values()) else 'allelic' if len(const) <= 1 else 'mixed'

def sites(out, fam):
    import psv_colors as PC
    d = f'{out}/{fam}'; g = d + '/graph.gfa'; seq, P = PC.gfa(g); info = {f[0]: f for f in (l.rstrip('\n').split('\t') for l in open(d + '/paths.tsv'))}
    ref = next(iter(info.values()))[1]; places = {n.rsplit('#', 1)[1] for n, f in info.items() if f[1] == ref}; haps = sorted({f[1] for f in info.values()} - {ref})
    W = walk_sites(seq, P, set(PC.site_colors(seq, P, None, snarls=PC.ultrabubbles(g))))
    n = collections.Counter(); near = collections.defaultdict(lambda: collections.defaultdict(lambda: [0, 0]))   # haplotype path -> reference path -> [shared sites, differing]
    with open(d + '/sites.tsv', 'w') as w:
        w.write('family\tsite\tclass\tplace\tcontig\tposition\tlength\treference\t' + '\t'.join(haps) + '\tplace_varies\tturned\n')
        for k, by in sorted(W.items()):
            for h in by:
                if info[h][1] != ref:
                    for r in by:
                        if info[r][1] == ref: near[h][r][0] += 1; near[h][r][1] += by[h][0] != by[r][0]
            al = collections.defaultdict(dict)
            for p, v in by.items():
                if p.rsplit('#', 1)[1] in places: al[p.rsplit('#', 1)[1]][info[p][1]] = v
            c = classify({pl: {v[0] for v in x.values()} for pl, x in al.items()})
            if c is None: continue
            n[c] += 1
            for pl, x in sorted(al.items()):
                if ref not in x: continue
                _, off, fl = x[ref]; f = info[f'{ref}#{pl}']
                say = lambda v: (lambda s: s.translate(RC)[::-1] if (v[0][1] == '-') != fl else s)(seq[v[0][0]])   # in the reference path's direction = the genome's + strand
                w.write(f"{fam}\t{k[0][0]}{k[0][1]}>{k[1][0]}{k[1][1]}\t{c}\t{pl}\t{f[2]}\t{int(f[3]) + off}\t{len(seq[x[ref][0][0]])}\t{say(x[ref])}\t" + '\t'.join(say(x[h]) if h in x else '.' for h in haps) + f"\t{int(len({v[0] for v in x.values()}) > 1)}\t{int(fl)}\n")
    ok = tot = 0; nt = open(d + '/near.tsv', 'w')                 # placed haplotype path, 1 = nearest (or tied) to its own reference copy
    for h, by in near.items():
        pl = h.rsplit('#', 1)[1]; own = f'{ref}#{pl}'
        if pl not in places or by.get(own, [0])[0] < 10: continue
        y = by[own][1] <= min(v[1] for v in by.values() if v[0] >= 10); tot += 1; ok += y; nt.write(f'{h}\t{int(y)}\n')
    nt.close()
    print(f"{fam}\tbubbles {sum(n.values())}\tPSV {n['PSV']}\tallelic {n['allelic']}\tmixed {n['mixed']}\tplaced haplotype paths judged {tot}\tnearest to their own reference copy {ok}", flush=True)

def rows(out, fams):
    for fam in fams:
        t = table(f'{out}/{fam}/sites.tsv')
        for r in t: r['position'] = int(r['position']); r['length'] = int(r['length']); r['haps'] = [r[k] for k in list(r)[8:-2]]
        yield from t

def het_snvs(out, fams):                                        # -> {place: (contig, [(position, allele of haplotype 1, allele of haplotype 2)])}
    H = {}
    for r in rows(out, fams):
        h = r['haps']
        if r['length'] == 1 and len(h) == 2 and '.' not in h and h[0] != h[1]: H.setdefault(r['place'], (r['contig'], []))[1].append((r['position'], h[0], h[1]))
    return H

def chains(path, contigs):
    """UCSC chain file -> {source contig: sorted [(source start, source end, target contig, target start, target strand, target size)]}"""
    B = collections.defaultdict(list); cur = None
    for l in gzip.open(path, 'rt') if path.endswith('.gz') else open(path):
        f = l.split()
        if not f: continue
        if f[0] == 'chain':
            cur = None
            if f[2] in contigs: t, q, cur = int(f[5]), int(f[10]), (f[2], f[7], f[9], int(f[8]))
        elif cur:
            n = int(f[0]); B[cur[0]].append((t, t + n, cur[1], q, cur[2], cur[3]))
            if len(f) == 3: t += n + int(f[1]); q += n + int(f[2])
    for v in B.values(): v.sort()
    return B

def lift(B, c, a, b):
    """source interval -> [(target contig, start, end, strand)] on the target's forward strand"""
    out = []; v = B.get(c, []); i = max(0, bisect.bisect_right(v, (a, float('inf'))) - 1)
    for s, e, qc, qs, st, qn in v[i:]:
        if s >= b: break
        x, y = max(a, s), min(b, e)
        if x < y: out.append((qc, qs + x - s, qs + y - s, '+') if st == '+' else (qc, qn - (qs + y - s), qn - (qs + x - s), '-'))
    return out

def inside(iv, c, p):                                           # iv {contig: sorted [(start, end)]}, intervals not overlapping
    v = iv.get(c, ()); i = bisect.bisect_right(v, (p, float('inf'))) - 1
    return i >= 0 and v[i][0] <= p < v[i][1]

def truth(out, chain, vcf, bed, *fams):
    """criterion 2: heterozygous single-base sites of the graph (the two haplotype paths of a place differ) against the
    individual's published heterozygous calls, in the calls' coordinates, inside the published confident regions"""
    info = [l.rstrip('\n').split('\t') for fam in fams for l in open(f'{out}/{fam}/paths.tsv')]; ref = info[0][1]
    nh = len({f[1] for f in info}) - 1; cnt = collections.Counter(f[0].rsplit('#', 1)[1] for f in info); B = chains(chain, {f[2] for f in info if f[1] == ref})
    het = {}
    for pl, (c, v) in het_snvs(out, fams).items():
        for p, a, b in v:
            L = lift(B, c, p, p + 1)
            if len(L) == 1: het[(L[0][0], L[0][1])] = frozenset(x.translate(RC) if L[0][3] == '-' else x for x in (a, b))
    span = collections.defaultdict(list); bases = 0
    for n, lab, c, a, b in info:
        if lab == ref and cnt[n.rsplit('#', 1)[1]] == nh + 1:
            bases += int(b) - int(a)
            for qc, qa, qb, _ in lift(B, c, int(a), int(b)): span[qc].append((qa, qb))
    for c in span: span[c].sort()
    conf = collections.defaultdict(list)
    for l in open(bed):
        f = l.split('\t')
        if f[0] in span: conf[f[0]].append((int(f[1]), int(f[2])))
    for c in conf: conf[c].sort()
    covered = sum(max(0, min(b, y) - max(a, x)) for c in span for a, b in span[c] for x, y in conf[c][max(0, bisect.bisect_left(conf[c], (a,)) - 1):bisect.bisect_left(conf[c], (b,))])
    pub = {}
    for l in gzip.open(vcf, 'rt'):
        if l[0] == '#': continue
        f = l.split('\t', 10); p = int(f[1]) - 1
        if not inside(span, f[0], p) or not inside(conf, f[0], p): continue
        al = [f[3]] + f[4].split(','); gt = [int(x) for x in re.split('[/|]', f[9].split(':')[0]) if x.isdigit()]
        if len(gt) == 2 and gt[0] != gt[1] and all(len(al[i]) == 1 for i in gt): pub[(f[0], p)] = frozenset(al[i] for i in gt)
    judged = [k for k in het if inside(conf, *k)]; tp = sum(pub.get(k) == het[k] for k in judged); found = sum(het.get(k) == a for k, a in pub.items())
    print(f'places with every haplotype placed: {bases} reference bases, {sum(b - a for v in span.values() for a, b in v)} carried to the calls\' reference, {covered} inside the confident regions')
    print(f'heterozygous single-base sites of the graph: {sum(len(v[1]) for v in het_snvs(out, fams).values())}, carried over {len(het)}, inside the confident regions {len(judged)}')
    print(f'PRECISION (graph site is a published heterozygous call with the same two bases): {tp} of {len(judged)} = {tp / max(1, len(judged)):.3f}')
    print(f'RECALL (published heterozygous single-base call in these places is a graph site with the same two bases): {found} of {len(pub)} = {found / max(1, len(pub)):.3f}')

def phase(out, bam, *fams):
    """criterion 3: per primary read and place, the heterozygous sites it covers with one of the two haplotype bases; a read
    FOLLOWS when all of them are one haplotype's. Shuffled alleles (each site's two bases swapped at random): 2^(1-k) per read"""
    import pysam
    B = pysam.AlignmentFile(bam); info = {f[0]: f for fam in fams for f in (l.rstrip('\n').split('\t') for l in open(f'{out}/{fam}/paths.tsv'))}; ref = next(iter(info.values()))[1]
    T = collections.Counter(); null = collections.Counter()
    for pl, (c, v) in sorted(het_snvs(out, fams).items()):
        if len(v) < 2: continue
        want = {p: (a, b) for p, a, b in v}; f = info[f'{ref}#{pl}']
        for r in B.fetch(c, int(f[3]), int(f[4])):
            if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
            s = r.query_sequence; k = [0, 0, 0]
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                if rp in want: k[0 if s[qp] == want[rp][0] else 1 if s[qp] == want[rp][1] else 2] += 1
            for tag in ('all',) + (('mapq20',) if r.mapping_quality >= 20 else ()):
                T[tag, 'bases'] += sum(k); T[tag, 'neither'] += k[2]
                if k[0] + k[1] >= 2: T[tag, 'reads'] += 1; T[tag, 'follow'] += min(k[0], k[1]) == 0; null[tag] += 2.0 ** (1 - k[0] - k[1])
    for tag, name in (('all', 'every primary'), ('mapq20', 'primaries with mapping quality >= 20')):
        n = max(1, T[tag, 'reads'])
        print(f"{name}: reads with >= 2 heterozygous sites of one place {T[tag, 'reads']}, follow one haplotype {T[tag, 'follow']} = {T[tag, 'follow'] / n:.3f}, shuffled alleles {null[tag] / n:.3f}; read bases at these sites that are neither allele {T[tag, 'neither']} of {T[tag, 'bases']}")

def mask(out, *fams):
    for r in rows(out, fams):
        if r['place_varies'] == '1':
            for i in range(r['length']): print(r['contig'], r['position'] + i, sep='\t')

def masked_fetch(job):                                          # module level: the pool pickles it by name; the workers are forked and see MASKED
    g, recs = PLAIN(job); c = job[2]
    return g, {q: (runs, {k: p for k, p in xs.items() if (c, p) not in MASKED}, rv) for q, (runs, xs, rv) in recs.items()}

def labels(gtf, ties, bam, outp, threads, maskp=None):
    import os, sys; sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))  # the module lives in tools/
    import psv_labels as PL
    global MASKED, PLAIN
    MASKED = {(f[0], int(f[1])) for f in (l.split('\t') for l in open(maskp))} if maskp else set(); PLAIN = PL.fetch
    if MASKED: PL.fetch = masked_fetch
    PL.RULE = 3; PL.label(gtf, ties, bam, outp, int(threads), None)

def carry(lab, out, truths, base, masked, *fams):
    """criterion 4: carrying reads of the per-copy test on loci at the panel's places, before and after the mask, against the
    read-origin truth (decidable reads: right = an origin placement overlaps the carried locus)"""
    L = {r['locus']: (r['chrom'], int(r['start']), int(r['end'])) for r in table(lab)}
    pan = collections.defaultdict(list)
    for fam in fams:
        fs = [l.rstrip('\n').split('\t') for l in open(f'{out}/{fam}/paths.tsv')]
        for f in fs:
            if f[1] == fs[0][1]: pan[f[2]].append((int(f[3]), int(f[4])))
    on = {g for g, (c, s, e) in L.items() if any(a < e and s < b for a, b in pan.get(c, ()))}
    T = {}
    for p in truths.split(','):
        for l in list(open(p))[1:]:
            f = l.rstrip('\n').split('\t')
            if f[0] in T or f[3] != 'decidable' or not f[6]: continue
            loc = {x.split(':')[0]: x.split(':')[1:3] for x in f[6].split(';')}
            T[f[0]] = [(loc[i][0], *map(int, loc[i][1].split('-'))) for i in f[5].split(',') if i in loc]
    def judge(g, q):
        if q not in T: return None
        c, s, e = L[g]; return any(oc == c and a < e and s < b for oc, a, b in T[q])
    sets = [{tuple(l.rstrip('\n').split('\t')[:2]) for l in open(p)} for p in (base, masked)]
    sets = [{x for x in s if x[0] in on} for s in sets]; res = []
    for name, s in zip(('reference bases only', 'haplotype-aware'), sets):
        j = [judge(*x) for x in s]; r, w = j.count(True), j.count(False); res.append((r, w))
        print(f'{name}: carrying reads {len(s)}, judged {r + w}, right {r}, wrong {w}, share right {r / max(1, r + w):.3f}')
    for name, s in (('lost under the mask', sets[0] - sets[1]), ('new under the mask', sets[1] - sets[0])):
        j = [judge(*x) for x in s]; print(f'{name}: {len(s)}; right {j.count(True)}, wrong {j.count(False)}, not judged {j.count(None)}')
    (r0, w0), (r1, w1) = res
    a = w1 <= 0.8 * w0 and r1 >= 0.95 * r0; b = r1 >= 1.05 * r0 and r1 / max(1, r1 + w1) >= r0 / max(1, r0 + w0)
    print(f'4a (wrong carrying reads fall by >= 20 %, right ones by <= 5 %): {"HOLDS" if a else "FAILS"}; 4b (right carrying reads rise by >= 5 % at no lower share right): {"HOLDS" if b else "FAILS"}' + ('' if r0 + w0 >= 200 else '; NOT JUDGED: fewer than 200 judged carrying reads'))

def panel(lab, carryp, skip, *sp):
    S = specs(sp); L = {r['locus']: (r['chrom'], int(r['start']), int(r['end'])) for r in table(lab)}
    n = collections.Counter(l.split('\t')[0] for l in open(carryp)); by = collections.defaultdict(list)
    for g, k in n.items():
        if g in L: by[L[g][0]].append((*L[g][1:], k))
    T = [table(s[2]) for s in S]; fams = collections.defaultdict(list)
    for r in T[0]: fams[r['family_id']].append(r)
    span = collections.defaultdict(int)
    for t in T:
        for r in t: span[r['family_id']] = max(span[r['family_id']], int(r['end']) - int(r['start']))
    for fam in sorted(fams, key=lambda f: hashlib.sha256(f.encode()).hexdigest()):
        if fam in skip.split(',') or not MINCOPIES <= len(fams[fam]) <= MAXCOPIES or span[fam] > MAXSPAN: continue
        paths, _ = members(fam, S); c = collections.Counter(p[0].rsplit('#', 1)[1] for p in paths)
        if max(c[r['gene_id']] for r in fams[fam]) < len(S): continue           # no place with every haplotype placed
        k = sum(x for r in fams[fam] for a, b, x in by.get(r['chrom'], ()) if a < int(r['end']) and int(r['start']) < b)
        print(fam, len(fams[fam]), k, sep='\t')

def truth_origins(truths):                                     # -> {decidable read: [(contig, start, end) of its origin placements]}
    T = {}
    for p in truths.split(','):
        for l in list(open(p))[1:]:
            f = l.rstrip('\n').split('\t')
            if f[0] in T or f[3] != 'decidable' or not f[6]: continue
            loc = {x.split(':')[0]: x.split(':')[1:3] for x in f[6].split(';')}
            T[f[0]] = [(loc[i][0], *map(int, loc[i][1].split('-'))) for i in f[5].split(',') if i in loc]
    return T

def locus_places(L, out, fams):
    """-> {locus: (place, family)} for loci that overlap exactly one reference copy of the built families"""
    by = collections.defaultdict(list)
    for fam in fams:
        fs = [l.rstrip('\n').split('\t') for l in open(f'{out}/{fam}/paths.tsv')]
        for f in fs:
            if f[1] == fs[0][1]: by[f[2]].append((int(f[3]), int(f[4]), f[0].rsplit('#', 1)[1], fam))
    got = {}
    for g, (c, s, e) in L.items():
        h = [x for x in by.get(c, ()) if x[0] < e and s < x[1]]
        if len(h) == 1: got[g] = h[0][2:]
    return got

def bases_job(job):
    """one locus -> {read: (bases {reference position: base or 'X' when the record has no sequence}, reverse, read as stored or None)},
    from the record the tie table gives the locus (the rule of psv_labels.fetch), at the positions POS only"""
    import pysam, psv_labels as PL
    bam, g, c, s, e, want, pos = job; B = PL._B.get(bam) or PL._B.setdefault(bam, pysam.AlignmentFile(bam)); best = {}
    for r in B.fetch(c, s, e):
        if r.query_name not in want or r.is_unmapped or r.is_supplementary or not r.has_tag('AS'): continue
        if r.reference_end <= s or r.reference_start >= e: continue
        if PL.RC.GEX is not None and PL.RC.locus_of(r, c) != g: continue
        a = (not r.is_secondary, r.get_tag('ms') if r.has_tag('ms') else r.get_tag('AS')); q = r.query_name
        if q in best and best[q][0] >= a: continue
        ct = r.cigartuples; lead = ct[0][1] if ct[0][0] == 5 else 0; sq = r.query_sequence
        best[q] = (a, {rp: qp + lead for qp, rp in r.get_aligned_pairs(matches_only=True) if rp in pos}, r.is_reverse, sq if sq and ct[0][0] != 5 and ct[-1][0] != 5 else None)
    return g, {q: v[1:] for q, v in best.items()}

def read_bases(gtf, ties, bam, loci, pos, threads):
    """-> {read: {locus: {reference position: base on the genome's + strand}}} for reads tied at >= 2 loci (all their loci
    kept, LOCI fetched); pos {locus: set of positions}. A record without sequence borrows the read from another record"""
    from multiprocessing import Pool
    import psv_labels as PL
    _, PL.RC.GEX = PL.RC.E.load_loci(gtf); PL.RC.IDX = {k: ([x for x, _, _ in v], max(b - x for x, b, _ in v)) for k, v in PL.RC.GEX.items()}
    L = PL.loci_of(gtf); at = collections.defaultdict(set)
    with gzip.open(ties, 'rt') as f:
        for l in f:
            if l[0] == '#' or l.startswith('read\t'): continue
            q, g, gap = l.rstrip('\n').split('\t')[:3]
            if g in L and int(gap) <= PL.BAND: at[q].add(g)
    at = {q: gs for q, gs in at.items() if len(gs) >= 2}; reads_at = collections.defaultdict(set)
    for q, gs in at.items():
        for g in gs: reads_at[g].add(q)
    jobs = [(bam, g, *L[g][:3], reads_at[g], pos.get(g, set())) for g in loci if g in reads_at]; raw = collections.defaultdict(dict)
    with Pool(int(threads)) as P:
        for g, recs in P.imap_unordered(bases_job, jobs):
            for q, x in recs.items(): raw[q][g] = x
    R = {}
    for q, by in raw.items():
        fwd = next((sq.translate(RC)[::-1] if rev else sq for _, rev, sq in by.values() if sq), None)   # the read as sequenced
        R[q] = {g: {rp: (fwd.translate(RC)[::-1] if rev else fwd)[qp] if fwd else 'X' for rp, qp in m.items()} for g, (m, rev, _) in by.items()}
    return at, R, L

def site_index(out, fams):
    """-> {place: {site: (position, length, turned, reference allele, set of haplotype alleles)}} alleles in the site's own direction"""
    S = collections.defaultdict(dict); t = lambda a, tu: a.translate(RC)[::-1] if tu else a
    for r in rows(out, fams):
        tu = r['turned'] == '1'; S[r['place']][(r['family'], r['site'])] = (r['position'], r['length'], tu, t(r['reference'], tu), {t(h, tu) for h in r['haps'] if h != '.'}, r['class'])
    return S

def read_class(places, bases, S):
    """places {locus: place}, bases {locus: {position: base}} of one read -> (class, pointed locus or None)"""
    kind = set(); ok = dict.fromkeys(places, True); off = dict.fromkeys(places, False); known = all(any(v[4] for v in S[p].values()) for p in places.values())
    for a, b in ((a, b) for a in places for b in places if a < b):
        A, Bq = S[places[a]], S[places[b]]
        for k in A.keys() & Bq.keys():
            x, y = A[k], Bq[k]
            if x[0] not in bases.get(a, ()) or y[0] not in bases.get(b, ()): continue
            if x[3] != y[3]: kind.add('today'); continue
            pa, pb = x[4] | {x[3]}, y[4] | {y[3]}
            if pa == pb: continue
            kind.add('haplotypes')
            if x[1] != 1: continue
            for g, v, mine, other in ((a, x, pa, pb), (b, y, pb, pa)):
                base = bases[g][v[0]]; base = base.translate(RC) if v[2] and base != 'X' else base
                if base == 'X' or base not in mine: ok[g] = False
                elif base not in other: off[b if g == a else a] = True
    if 'today' in kind: return 'today', None
    if 'haplotypes' not in kind: return ('undecidable' if known else 'unknown'), None
    win = [g for g in places if ok[g] and all(off[h] for h in places if h != g)]
    return 'haplotypes', win[0] if len(win) == 1 else None

def tied(lab, gtf, ties, bam, out, truths, outp, threads, *fams):
    L0 = {r['locus']: (r['chrom'], int(r['start']), int(r['end'])) for r in table(lab)}; LP = locus_places(L0, out, fams); S = site_index(out, fams)
    pos = {g: {v[0] for v in S[p].values()} for g, (p, _) in LP.items()}
    at, R, L = read_bases(gtf, ties, bam, set(LP), pos, threads); T = truth_origins(truths)
    n = collections.Counter(); per = collections.defaultdict(collections.Counter); pt = collections.Counter()
    with open(outp, 'w') as w:
        w.write('read\tfamily\tloci\tclass\tpointed_locus\tjudged\n')
        for q, gs in sorted(at.items()):
            if not all(g in LP for g in gs): n['a locus outside the graphs' if any(g in LP for g in gs) else 'elsewhere'] += 1; continue
            if len({LP[g][1] for g in gs}) > 1: n['two families'] += 1; continue
            fam = LP[next(iter(gs))][1]; c, win = read_class({g: LP[g][0] for g in gs}, R.get(q, {}), S); n['on the panel'] += 1; per[fam][c] += 1; j = '.'
            if c == 'haplotypes':
                pt['reads'] += 1; pt['pointing'] += win is not None
                if win is not None and q in T:
                    cc, s, e = L0[win] if win in L0 else L[win][:3]; j = 'right' if any(oc == cc and a < e and s < b for oc, a, b in T[q]) else 'wrong'; pt[j] += 1
            w.write(f"{q}\t{fam}\t{','.join(sorted(gs))}\t{c}\t{win or '.'}\t{j}\n")
    K = ('today', 'haplotypes', 'undecidable', 'unknown'); tot = collections.Counter()
    print(f"tied reads {len(at)}: on the panel {n['on the panel']}, a locus outside the graphs {n['a locus outside the graphs']}, two families {n['two families']}, elsewhere {n['elsewhere']}")
    print('family\treads\t' + '\t'.join(K))
    for fam in sorted(per, key=lambda f: -sum(per[f].values())):
        print(fam, sum(per[fam].values()), *(per[fam][k] for k in K), sep='\t'); tot.update(per[fam])
    N = max(1, sum(tot.values())); print('pooled', sum(tot.values()), *(f'{tot[k]} ({tot[k] / N:.3f})' for k in K), sep='\t')
    print(f"classes sum to the reads on the panel: {sum(tot.values()) == n['on the panel']}")
    print(f"haplotypes class: {pt['reads']} reads, pointing to one place {pt['pointing']} ({pt['pointing'] / N:.3f} of the tied reads), judged {pt['right'] + pt['wrong']}, right {pt['right']} = {pt['right'] / max(1, pt['right'] + pt['wrong']):.3f}")

def hits(fa, *idx):
    """best haplotype hits of each read: the longest alignment's length within 10 %, then the fewest differences (ties all kept)"""
    import neutral_truth as N
    H = collections.defaultdict(list)
    for x in idx:
        lab, mmi = x.split('=', 1)
        for q, v in N.hap_hits(fa, mmi, lab).items(): H[q] += v
    for q, v in H.items():
        m = max(h[5] for h in v); v = [h for h in v if h[5] >= 0.9 * m]; lo = min(h[4] for h in v)
        for h in v:
            if h[4] == lo: print(q, h[0], h[1], h[2], h[3], sep='\t')

def causes(lab, gtf, ties, bam, out, truths, carryp, hitp, outp, threads, *rest):
    sp = rest[:rest.index('--')]; fams = rest[rest.index('--') + 1:]; Sx = specs(sp)
    L0 = {r['locus']: (r['chrom'], int(r['start']), int(r['end'])) for r in table(lab)}; LP = locus_places(L0, out, fams); S = site_index(out, fams); T = truth_origins(truths)
    mixed = {g: {v[0] for v in S[p].values() if v[5] == 'mixed'} for g, (p, _) in LP.items()}
    far = {l.split('\t')[0].rsplit('#', 1)[1] for fam in fams for l in open(f'{out}/{fam}/near.tsv') if l.rstrip('\n').endswith('\t0')}
    status = {}                                                  # haplotype copy -> 'placed' | 'listed: ...'
    for fam in fams:
        for l in open(f'{out}/{fam}/listing.tsv'):
            f = l.rstrip('\n').split('\t')
            if f[1] != '.': status[(f[0], f[1])] = f[2]
    cop = collections.defaultdict(list)                          # (label, contig) -> [(start, end, copy)] of EVERY family
    for lab_, _, c, _ in Sx[1:]:
        for r in table(c): cop[(lab_, r['chrom'])].append((int(r['start']), int(r['end']), r['gene_id']))
    H = collections.defaultdict(set)
    for l in open(hitp):
        q, hl, c, a, b = l.rstrip('\n').split('\t'); a, b = int(a), int(b)
        hit = [status.get((hl, g), 'copy of another family') for x, y, g in cop.get((hl, c), ()) if x < b and a < y]
        H[q] |= set(hit) if hit else {'no copy'}
    car = [tuple(l.rstrip('\n').split('\t')[:2]) for l in open(carryp)]; car = [(g, q) for g, q in car if g in LP and q in T]
    _, R, _ = read_bases(gtf, ties, bam, {g for g, _ in car}, mixed, threads)
    C = collections.defaultdict(collections.Counter)
    with open(outp, 'w') as w:
        w.write('locus\tread\tverdict\tbest_haplotype_hits\tcrosses_mixed\tplace_nearer_to_another_copy\n')
        for g, q in car:
            c, s, e = L0[g]; v = 'right' if any(oc == c and a < e and s < b for oc, a, b in T[q]) else 'wrong'
            h = H.get(q, {'not mapped'}); f1 = 'placed' not in h and any(x.startswith('listed') for x in h); f2 = bool(R.get(q, {}).get(g)); f3 = LP[g][0] in far
            C[v]['n'] += 1; C[v]['copy without a reference place'] += f1; C[v]['crosses a mixed bubble'] += f2; C[v]['place nearer to another copy'] += f3; C[v]['none of the three'] += not (f1 or f2 or f3)
            C[v]['hits only outside the family copies'] += h <= {'no copy', 'copy of another family', 'not mapped'}
            w.write(f"{g}\t{q}\t{v}\t{';'.join(sorted(h))}\t{int(f2)}\t{int(f3)}\n")
    W, Rr = C['wrong'], C['right']; print(f"judged carrying reads at the places of the graphs: wrong {W['n']}, right {Rr['n']}")
    for k in ('copy without a reference place', 'crosses a mixed bubble', 'place nearer to another copy', 'none of the three', 'hits only outside the family copies'):
        a, b = W[k] / max(1, W['n']), Rr[k] / max(1, Rr['n'])
        print(f"{k}: wrong {W[k]} ({a:.3f}), right {Rr[k]} ({b:.3f})" + ('' if k.startswith(('none', 'hits')) else f"; share of the wrong >= 0.30 and >= 2 x the right: {'YES' if a >= 0.30 and a >= 2 * b else 'no'}"))

def selftest():
    seq = {'1': 'ACGT', '2': 'A', '3': 'G', '4': 'TTT'}; A, G = ('2', '+'), ('3', '+')
    P = {'R#0#a': [('1', '+'), A, ('4', '+')], 'S#1#a': [('1', '+'), G, ('4', '+')], 'S#2#a': [('4', '-'), ('2', '-'), ('1', '-')], 'R#0#b': [('1', '+'), G, ('4', '+')]}
    k = (('1', '+'), ('4', '+')); W = walk_sites(seq, P, {k})
    assert W[k]['R#0#a'] == (A, 4, False) and W[k]['S#1#a'] == (G, 4, False) and W[k]['S#2#a'] == (A, 3, True), W   # the reverse path carries A too, 3 bases into its own sequence
    assert spelled(seq, P['S#2#a']) == 'AAATACGT'
    assert classify({'a': {A}, 'b': {G}}) == 'PSV' and classify({'a': {A, G}, 'b': {G}}) == 'allelic' and classify({'a': {A, G}, 'b': {G}, 'c': {A}}) == 'mixed'
    assert classify({'a': {A}, 'b': {A}}) is None and classify({'a': {A, G}}) == 'allelic' and classify({'a': {A, G}, 'b': {A, G}}) == 'allelic'
    import tempfile
    with tempfile.NamedTemporaryFile('w', suffix='.chain', delete=False) as t: t.write('chain 1 s 100 + 10 40 q 1000 + 500 530 1\n10 5 5\n15\n\nchain 1 s 100 + 50 60 q 1000 - 100 110 2\n10\n')
    B = chains(t.name, {'s'}); os.unlink(t.name)
    assert lift(B, 's', 12, 13) == [('q', 502, 503, '+')] and lift(B, 's', 22, 23) == [] and lift(B, 's', 25, 26) == [('q', 515, 516, '+')]
    assert lift(B, 's', 50, 51) == [('q', 899, 900, '-')] and lift(B, 's', 59, 60) == [('q', 890, 891, '-')] and len(lift(B, 's', 0, 100)) == 3
    assert inside({'c': [(5, 10), (20, 30)]}, 'c', 9) and not inside({'c': [(5, 10), (20, 30)]}, 'c', 10) and not inside({}, 'c', 1)
    # row 2305: places a, b; site 1 separates the reference; site 2 the haplotypes only (a carries T on one path); site 3 nothing
    S = {'a': {1: (10, 1, False, 'A', {'A'}, 'PSV'), 2: (20, 1, False, 'G', {'G', 'T'}, 'allelic'), 3: (30, 1, False, 'C', {'C'}, 'PSV')},
         'b': {1: (110, 1, False, 'C', {'C'}, 'PSV'), 2: (120, 1, True, 'G', {'G'}, 'allelic'), 3: (130, 1, False, 'C', {'C'}, 'PSV')}}
    pl = {'la': 'a', 'lb': 'b'}
    assert read_class(pl, {'la': {10: 'A', 20: 'G'}, 'lb': {110: 'A', 120: 'C'}}, S) == ('today', None)
    assert read_class(pl, {'la': {20: 'T'}, 'lb': {120: 'A'}}, S) == ('haplotypes', 'la')        # b is turned: the read's A there is T in the site's direction; T is on a's paths only
    assert read_class(pl, {'la': {20: 'G'}, 'lb': {120: 'C'}}, S) == ('haplotypes', None)        # the shared base tells nothing
    assert read_class(pl, {'la': {30: 'C'}, 'lb': {130: 'C'}}, S) == ('undecidable', None) and read_class(pl, {'la': {10: 'A'}, 'lb': {}}, S) == ('undecidable', None)
    print('selftest ok')

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['--selftest']: selftest()
    elif a and a[0] in ('panel', 'build', 'sites', 'truth', 'phase', 'mask', 'labels', 'carry', 'tied', 'hits', 'causes'): globals()[a[0]](*a[1:])
    else: sys.exit(__doc__)
