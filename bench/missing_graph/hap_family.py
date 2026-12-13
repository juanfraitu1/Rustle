#!/usr/bin/env python3
"""A family's copies in the reference AND in haplotype assemblies as the paths of one graph; do reads pick a non-reference path?
(register 2031, step 0 for missing)

    hap_family.py seeds   RELATED.gtf REF.fa OUT_DIR NAME=REGEX...            -> OUT_DIR/seeds.fa (one spliced transcript per named gene)
    minimap2 -x splice:hq -c -N 200 -p 0.7 --secondary=yes GENOME seeds.fa > OUT_DIR/LABEL.paf      (LABEL = ref, mat, pat, ...)
    hap_family.py copies  OUT_DIR LABEL=GENOME.fa ...                         -> OUT_DIR/copies.fa, copies.tsv (first LABEL = the reference)
    minimap2 -c -x map-hifi --eqx -N 300 -p 0.5 OUT_DIR/copies.fa READS.fa > OUT_DIR/SAMPLE.reads.paf
    hap_family.py score   OUT_DIR SAMPLE...                                   -> the tables, OUT_DIR/SAMPLE.reads.tsv, summary.json

A COPY = one place a seed transcript aligns spliced (>= 0.7 of the seed, places merged when they overlap on the genome); its
path = its aligned exon blocks joined, in the seed's direction. A haplotype copy is IDENTICAL / ALLELE-LIKE (< 0.005 different)
/ DIVERGED (>= 0.005, or no reference copy covers 0.9 of it) against its nearest reference copy. A read PREFERS a haplotype copy
when, among the copies it aligns to over its longest aligned stretch (within 2%), a non-identical haplotype copy has at least
MARGIN fewer differences than every reference copy."""
import sys, os, re, json, collections, subprocess
MARGIN = 2

def seeds(rgtf, ref, out, *fams):
    import pysam
    os.makedirs(out, exist_ok=True); pats = [(f.split('=', 1)[0], re.compile(f.split('=', 1)[1])) for f in fams]; name = {}; tx = collections.defaultdict(list); gene = {}; strand = {}
    for l in open(rgtf):
        f = l.split('\t')
        if len(f) < 9: continue
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'gene': name[g] = re.search(r'gene_name "([^"]*)"', f[8]).group(1)
        elif f[2] == 'exon': t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1); tx[t].append((f[0], int(f[3]) - 1, int(f[4]))); gene[t] = g; strand[t] = f[6]
    fa = pysam.FastaFile(ref); rc = str.maketrans('ACGTN', 'TGCAN'); best = {}
    for t, e in tx.items():
        g = gene[t]; fam = next((n for n, rx in pats if rx.match(name.get(g, ''))), None)
        if fam and len(e) >= 2 and sum(b - a for _, a, b in e) > best.get(g, (0,))[0]: best[g] = (sum(b - a for _, a, b in e), t, fam)
    with open(out + '/seeds.fa', 'w') as w:
        for g, (_, t, fam) in sorted(best.items()):
            s = ''.join(fa.fetch(c, a, b).upper() for c, a, b in sorted(tx[t]))
            w.write(f'>{fam}|{name[g]}\n{s.translate(rc)[::-1] if strand[t] == "-" else s}\n')
    print(f'seeds: {len(best)} genes', collections.Counter(v[2] for v in best.values()))

def blocks(ts, cg):
    """Target exon blocks of a spliced alignment (cigar with N)."""
    out = []; p = ts; a = ts
    for n, o in re.findall(r'(\d+)([MIDN=X])', cg):
        n = int(n)
        if o == 'N': out.append((a, p)); p += n; a = p
        elif o in 'MD=X': p += n
    out.append((a, p)); return [b for b in out if b[1] > b[0]]

def copies(out, *genomes):
    import pysam
    rc = str.maketrans('ACGTN', 'TGCAN'); rows = []
    with open(out + '/copies.fa', 'w') as w:
        for lg in genomes:
            lab, path = lg.split('=', 1); fa = pysam.FastaFile(path); H = collections.defaultdict(list)
            for l in open(f'{out}/{lab}.paf'):
                f = l.rstrip('\n').split('\t'); fam = f[0].split('|')[0]
                if (int(f[3]) - int(f[2])) / int(f[1]) < 0.7: continue
                cg = re.search(r'cg:Z:(\S+)', l).group(1); H[(fam, f[5])].append((int(f[7]), int(f[8]), int(f[9]), f[4], cg, f[0]))
            k = 0
            for (fam, c), v in sorted(H.items()):
                v.sort(); grp = [[v[0]]]
                for x in v[1:]:
                    if x[0] < max(y[1] for y in grp[-1]): grp[-1].append(x)
                    else: grp.append([x])
                for g in grp:
                    ts, te, m, st, cg, seed = max(g, key=lambda x: x[2]); b = blocks(ts, cg); s = ''.join(fa.fetch(c, a, e).upper() for a, e in b)
                    if st == '-': s = s.translate(rc)[::-1]
                    k += 1; cid = f'{lab}|{fam}|{k}'; w.write(f'>{cid}\n{s}\n'); rows.append((cid, lab, fam, c, ts, te, len(b), len(s), seed))
    ref = genomes[0].split('=', 1)[0]
    subprocess.run(f'minimap2 -c -x asm20 --eqx -N 500 -p 0.3 -t 16 {out}/copies.fa {out}/copies.fa > {out}/copies.self.paf 2> {out}/copies.self.log', shell=True, check=True)
    L = {r[0]: r[7] for r in rows}; near = {}
    for l in open(out + '/copies.self.paf'):
        f = l.split('\t', 12)
        if f[0].split('|')[0] == ref or f[5].split('|')[0] != ref or f[0].split('|')[1] != f[5].split('|')[1]: continue
        if (int(f[3]) - int(f[2])) < 0.9 * int(f[1]): continue
        d = int(re.search(r'NM:i:(\d+)', l).group(1)) / int(f[10])
        if d < near.get(f[0], (9,))[0]: near[f[0]] = (d, f[5])
    with open(out + '/copies.tsv', 'w') as w:
        w.write('copy\tgenome\tfamily\tcontig\tstart\tend\texons\tbases\tseed\tclass\tnearest_reference_copy\tdifference\n')
        for r in rows:
            d, q = near.get(r[0], (None, '.')); c = 'reference' if r[1] == ref else 'diverged' if d is None or d >= 0.005 else 'identical' if d == 0 else 'allele-like'
            w.write('\t'.join(map(str, r)) + f'\t{c}\t{q}\t{"." if d is None else f"{d:.5f}"}\n')
    C = collections.Counter((l.split('\t')[2], l.split('\t')[1], l.split('\t')[9]) for l in list(open(out + '/copies.tsv'))[1:])
    for k in sorted(C): print(*k, C[k], sep='\t')

def prefers(hits, cls):
    """hits: copy -> (aligned query bases, differences). -> ('hap', copy) / ('ref', copy) / ('tie', None) / ('none', None)."""
    if not hits: return 'none', None
    q = max(v[0] for v in hits.values()); ok = {c: v[1] for c, v in hits.items() if v[0] >= 0.98 * q}
    r = [v for c, v in ok.items() if cls[c] == 'reference']; h = [(v, c) for c, v in ok.items() if cls[c] in ('allele-like', 'diverged')]
    rb = min(r) if r else 10 ** 9; hb = min(h) if h else (10 ** 9, None)
    if hb[0] + MARGIN <= rb: return 'hap', hb[1]
    if rb + MARGIN <= hb[0] and r: return 'ref', min((v, c) for c, v in ok.items() if cls[c] == 'reference')[1]
    return 'tie', None

def score(out, *samples):
    cls = {}; fam = {}
    for l in list(open(out + '/copies.tsv'))[1:]: f = l.rstrip('\n').split('\t'); cls[f[0]] = f[9]; fam[f[0]] = f[2]
    S = {}; sup = {}
    for s in samples:
        H = collections.defaultdict(dict)
        for l in open(f'{out}/{s}.reads.paf'):
            f = l.split('\t', 12); nm = int(re.search(r'NM:i:(\d+)', l).group(1)); q = int(f[3]) - int(f[2])
            if q >= 0.5 * int(f[1]) and (f[5] not in H[f[0]] or (q, -nm) > (H[f[0]][f[5]][0], -H[f[0]][f[5]][1])): H[f[0]][f[5]] = (q, nm)
        C = collections.defaultdict(collections.Counter); sup[s] = collections.Counter()
        with open(f'{out}/{s}.reads.tsv', 'w') as w:
            w.write('read\tfamily\tverdict\tcopy\n')
            for r, hits in H.items():
                v, c = prefers(hits, cls); fm = fam[max(hits, key=lambda c: hits[c][0])]; C[fm][v] += 1; C['all'][v] += 1; w.write(f'{r}\t{fm}\t{v}\t{c or "."}\n')
                if v == 'hap': sup[s][c] += 1
        S[s] = {k: dict(v) for k, v in C.items()}
        for k in sorted(C): n = sum(C[k].values()); print(f'{s}\t{k}\treads {n}\tprefer a haplotype copy {C[k]["hap"]} ({C[k]["hap"] / max(1, n):.3f})\tprefer a reference copy {C[k]["ref"]}\ttie {C[k]["tie"]}')
    print('copy\tclass\tfamily\t' + '\t'.join(f'{s} reads' for s in samples))
    for c in sorted(cls, key=lambda c: -sup[samples[0]][c]):
        if cls[c] in ('allele-like', 'diverged') and any(sup[s][c] for s in samples): print(c, cls[c], fam[c], *[sup[s][c] for s in samples], sep='\t')
    json.dump({'reads': S, 'support': {s: dict(v) for s, v in sup.items()}, 'classes': dict(collections.Counter(cls.values()))}, open(out + '/summary.json', 'w'))

def cigar_parts(cg):
    """(matches, substitutions, small indel events, large indel bases) of an --eqx cigar; small = under 10 bases."""
    m = x = si = lb = 0
    for n, o in re.findall(r'(\d+)([=XIDMN])', cg):
        n = int(n)
        if o == '=': m += n
        elif o == 'X': x += n
        elif o in 'ID':
            if n < 10: si += 1
            else: lb += n
    return m, x, si, lb

def flanks(out, flank, *genomes):
    """Register 2032: every haplotype copy with FLANK bases each side -> OUT/flanks.fa (id copy|offset of the copy|length)."""
    import pysam
    fas = {lg.split('=', 1)[0]: pysam.FastaFile(lg.split('=', 1)[1]) for lg in genomes}; flank = int(flank); ref = genomes[0].split('=', 1)[0]
    with open(out + '/flanks.fa', 'w') as w:
        for l in list(open(out + '/copies.tsv'))[1:]:
            f = l.split('\t')
            if f[1] == ref: continue
            fa = fas[f[1]]; a = max(0, int(f[4]) - flank); b = min(fa.get_reference_length(f[3]), int(f[5]) + flank)
            w.write(f'>{f[0]}|{int(f[4]) - a}|{int(f[5]) - int(f[4])}\n{fa.fetch(f[3], a, b).upper()}\n')

def check(out, ref='ref'):
    """Register 2032: per haplotype copy, (a) its difference from the nearest reference copy split into substitutions + small
    indels against large indels (exon structure of the path), (b) the reference place its genomic neighbourhood aligns to
    (OUT/flanks.paf: minimap2 -x asm5 REF flanks.fa) and the reference copy there. -> OUT/check.tsv"""
    rows = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in list(open(out + '/copies.tsv'))[1:]}
    best = {}
    for l in open(out + '/copies.self.paf'):
        f = l.rstrip('\n').split('\t')
        if f[0].split('|')[0] == ref or f[5].split('|')[0] != ref or f[0].split('|')[1] != f[5].split('|')[1]: continue
        if int(f[9]) > best.get(f[0], (0,))[0]: best[f[0]] = (int(f[9]), f[5], (int(f[3]) - int(f[2])) / int(f[1]), cigar_parts(re.search(r'cg:Z:(\S+)', l).group(1)))
    refc = collections.defaultdict(list)
    for c, r in rows.items():
        if r[1] == ref: refc[r[3]].append((int(r[4]), int(r[5]), c))
    place = {}
    for l in open(out + '/flanks.paf'):
        f = l.split('\t', 12); c, off, ln = f[0].rsplit('|', 2); off = int(off); ln = int(ln); qs, qe = int(f[2]), int(f[3]); ov = min(qe, off + ln) - max(qs, off)
        if ov <= 0: continue
        if ov > place.get(c, (0,))[0]:
            ts, te = int(f[7]), int(f[8]); mid = off + ln / 2; frac = (mid - qs) / max(1, qe - qs); frac = min(1, max(0, frac)); pos = ts + (frac if f[4] == '+' else 1 - frac) * (te - ts)
            place[c] = (ov, f[5], int(pos), int(f[11]), ov / ln, int(f[9]) / max(1, int(f[10])))
    at = {}
    for c, (ov, chrom, pos, mq, cov, idt) in place.items():
        hit = [x for x in refc.get(chrom, []) if x[0] - 2000 <= pos <= x[1] + 2000 and x[2].split('|')[1] == c.split('|')[1]]
        at[c] = min(hit, key=lambda x: abs((x[0] + x[1]) / 2 - pos))[2] if hit else None
    share = collections.Counter((c.split('|')[0], v) for c, v in at.items() if v)
    with open(out + '/check.tsv', 'w') as w:
        w.write('copy\tclass\tcontig\tstart\tnearest_ref_by_sequence\tcovered\tmatches\tsubstitutions\tsmall_indels\tlarge_indel_bases\tsmall_difference\tdifference_is\tref_place\tmapq\tneighbourhood_identity\tref_copy_at_place\tplace_verdict\n')
        for c, r in rows.items():
            if r[1] == ref: continue
            m, q, cov, (mt, x, si, lb) = best.get(c, (0, '.', 0, (0, 0, 0, 0))); sd = (x + si) / max(1, mt + x)
            kind = 'identical' if x + si + lb == 0 and cov >= 0.99 else 'sequence' if sd >= 0.005 else 'structure only' if lb >= 10 or cov < 0.9 else 'allele-like'
            p = place.get(c); a = at.get(c)
            pv = 'unplaced' if not p else 'no reference copy at its place' if a is None else 'shares its reference copy with another copy of the haplotype' if share[(c.split('|')[0], a)] > 1 else 'at a reference copy'
            w.write('\t'.join([c, r[9], r[3], r[4], q, f'{cov:.2f}', str(mt), str(x), str(si), str(lb), f'{sd:.4f}', kind, f'{p[1]}:{p[2]}' if p else '.', str(p[3]) if p else '.', f'{p[5]:.4f}' if p else '.', a or '.', pv]) + '\n')
    C = collections.Counter((l.split('\t')[1], l.split('\t')[11], l.rstrip('\n').split('\t')[16]) for l in list(open(out + '/check.tsv'))[1:])
    for k in sorted(C): print(*k, C[k], sep='\t')

def score_panel(out, own, known, *samples):
    """Register 2033: the graph holds the reference and a PANEL of other people's haplotypes; OWN (labels, comma-separated)
    are the individual's own assemblies, used only as truth for the first sample. KNOWN = file of own copy ids to look for.
    call = a non-identical panel copy has >= MARGIN fewer differences than every reference copy; own-true = the same for a
    non-identical own copy; beyond-own = the panel copy also has >= MARGIN fewer differences than every own copy."""
    own = set(own.split(',')); cls = {}; fam = {}; lab = {}
    for l in list(open(out + '/copies.tsv'))[1:]: f = l.rstrip('\n').split('\t'); cls[f[0]] = f[9]; fam[f[0]] = f[2]; lab[f[0]] = f[1]
    grp = lambda c: 'ref' if cls[c] == 'reference' else 'own' if lab[c] in own else 'panel'
    known = [l.split()[0] for l in open(known) if l.strip()]; S = {}; calls_at = {}
    for k, s in enumerate(samples):
        H = collections.defaultdict(dict)
        for l in open(f'{out}/{s}.reads.paf'):
            f = l.split('\t', 12); nm = int(re.search(r'NM:i:(\d+)', l).group(1)); q = int(f[3]) - int(f[2])
            if q >= 0.5 * int(f[1]) and (f[5] not in H[f[0]] or (q, -nm) > (H[f[0]][f[5]][0], -H[f[0]][f[5]][1])): H[f[0]][f[5]] = (q, nm)
        C = collections.Counter(); at = collections.Counter(); beyond = collections.Counter(); ownbest = collections.defaultdict(lambda: [0, 0])
        for r, hits in H.items():
            q = max(v[0] for v in hits.values()); ok = {c: v[1] for c, v in hits.items() if v[0] >= 0.98 * q}; B = 10 ** 9
            rb = min([v for c, v in ok.items() if grp(c) == 'ref'] or [B]); pn = min([(v, c) for c, v in ok.items() if grp(c) == 'panel' and cls[c] != 'identical'] or [(B, None)])
            on = min([(v, c) for c, v in ok.items() if grp(c) == 'own' and cls[c] != 'identical'] or [(B, None)]); oa = min([v for c, v in ok.items() if grp(c) == 'own'] or [B])
            call = pn[0] + MARGIN <= rb; true = on[0] + MARGIN <= rb; C['reads'] += 1; C['call'] += call; C['own_true'] += true; C['call_true'] += call and true
            if call: at[pn[1]] += 1
            if call and pn[0] + MARGIN <= oa: C['beyond_own'] += 1; beyond[pn[1]] += 1
            if true: ownbest[on[1]][0] += 1; ownbest[on[1]][1] += call
        calls_at[s] = at; S[s] = {'counts': dict(C), 'fam_reads': dict(collections.Counter(fam[max(h, key=lambda c: h[c][0])] for h in H.values()))}
        print(f"{s}\treads {C['reads']}\tcalls {C['call']} ({C['call'] / max(1, C['reads']):.3f})" + (f"\town-true {C['own_true']}\tprecision {C['call_true'] / max(1, C['call']):.3f}\trecall {C['call_true'] / max(1, C['own_true']):.3f}\tcalls beyond the own assemblies {C['beyond_own']}" if k == 0 else ''))
        if k == 0:
            print('known own copy\treads preferring it\tof them calls\tfound'); nf = 0
            for c in known: a, b = ownbest[c]; f_ = a > 0 and b >= 0.5 * a; nf += f_; print(c, a, b, 'yes' if f_ else 'no', sep='\t')
            fc = sorted(((n, c) for c, n in beyond.items() if n >= 5), reverse=True); print(f'known copies found {nf} of {len(known)}; panel copies with >= 5 reads beyond the own assemblies: {len(fc)}', fc[:10])
            S[s]['known_found'] = nf; S[s]['false_copies'] = fc; S[s]['known'] = {c: ownbest[c] for c in known}
    s0 = samples[0]; tot = {s: S[s]['fam_reads'] for s in samples}; spec = []
    for c, n in calls_at[s0].items():
        if n >= 5 and all(calls_at[s][c] / max(1, tot[s].get(fam[c], 0)) <= n / tot[s0][fam[c]] / 3 for s in samples[1:]): spec.append((n, c, cls[c]))
    print(f'panel copies with >= 5 {s0} calls and a control rate <= a third: {len(spec)}', sorted(spec, reverse=True)[:12]); S['specific_panel_copies'] = sorted(spec, reverse=True)
    json.dump(S, open(out + '/panel.json', 'w'))

def seeds_ggo(ref, out):
    """Register 2034: seeds for the gorilla mainstay families (famtruth.GGO_MAINSTAYS: symbol or RefSeq description); one seed
    per gene = its exon union joined (famtruth.load_ggo has no transcripts). Needs DENOVO_GGO_GFF and the CAT env."""
    import pysam
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'denovo_eval')); import famtruth as F
    os.makedirs(out, exist_ok=True); G = F.load_ggo(F.load_cat()); fa = pysam.FastaFile(ref); rc = str.maketrans('ACGTN', 'TGCAN'); n = collections.Counter()
    with open(out + '/seeds.fa', 'w') as w:
        for fam, pat in F.GGO_MAINSTAYS.items():
            rx = re.compile(pat)
            for g, d in sorted(G.items()):
                if not (rx.search(d['name']) or rx.search(d.get('desc', ''))) or d['chrom'] not in fa.references: continue
                e = F._union(d['exons'])
                if len(e) < 2: continue
                q = ''.join(fa.fetch(d['chrom'], a, b).upper() for a, b in e); n[fam] += 1
                w.write(f">{fam}|{d['name']}_{g.replace('|', '_')}\n{q.translate(rc)[::-1] if d['strand'] == '-' else q}\n")
    print('seeds:', dict(n))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert blocks(10, '5M100N7M2D3M') == [(10, 15), (115, 127)]
        assert cigar_parts('100=2X3I50=12D40=') == (190, 2, 1, 12)
        cl = {'r1': 'reference', 'h1': 'diverged', 'h2': 'identical'}
        assert prefers({'r1': (1000, 5), 'h1': (1000, 2)}, cl)[0] == 'hap' and prefers({'r1': (1000, 3), 'h1': (1000, 2)}, cl)[0] == 'tie' and prefers({'r1': (1000, 0), 'h1': (1000, 4)}, cl)[0] == 'ref' and prefers({'r1': (1000, 5), 'h2': (1000, 0)}, cl)[0] == 'ref' and prefers({'r1': (1000, 9), 'h1': (500, 0)}, cl)[0] == 'ref'
        print('hap_family selftest ok')
    elif sys.argv[1] == 'seeds': seeds(*sys.argv[2:])
    elif sys.argv[1] == 'copies': copies(*sys.argv[2:])
    elif sys.argv[1] == 'seeds-ggo': seeds_ggo(*sys.argv[2:])
    elif sys.argv[1] == 'score-panel': score_panel(*sys.argv[2:])
    elif sys.argv[1] == 'flanks': flanks(*sys.argv[2:])
    elif sys.argv[1] == 'check': check(*sys.argv[2:])
    else: score(*sys.argv[2:])
