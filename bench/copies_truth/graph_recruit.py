#!/usr/bin/env python3
"""Does a family's variation graph separate the family's annotated genes from every other assembled locus? (register 2023)

    graph_recruit.py prep  FAMILIES.gtf COPIES.tsv GENOME.fa RELATED.gtf OUT_DIR REPEATS.bed NAME=REGEX...
        -> OUT_DIR/all.fa (every locus's whole span, repeats as N), loci.tsv (locus, gene name), members.fa, members.tsv
    graph_recruit.py prep-exons ...   the same with EXONS ONLY (register 2024): an unspliced locus = its longest exon, a spliced
        locus = the exons of its most-reads spliced transcript joined (retro_edges.read_loci), instead of the whole span
    minimap2 -cx asm20 -N 50 OUT_DIR/members.fa OUT_DIR/all.fa > OUT_DIR/all.paf
    graph_recruit.py rescore SRC_DIR OUT_DIR FRAC NAME=REGEX...   (register 2026: nodes walked by >= FRAC of the seed loci)
    graph_recruit.py prep-isoforms ... (as prep) ; iso-score OUT_DIR FRAC NAME=REGEX...   (register 2028: every isoform; arms OUT_DIR/B, OUT_DIR/C)
    graph_recruit.py labels SRC_DIR OUT_DIR RELATIONS.tsv RELATED.gtf FRAC NAME=REGEX...   (register 2029: member / fusion / dropped labels)
    graph_recruit.py exon-labels SRC_DIR FAMILIES.gtf OUT_DIR RELATIONS.tsv RELATED.gtf FRAC NAME=REGEX...   (register 2030: labels on exon classes)
    graph_recruit.py genes OUT_DIR RELATIONS.tsv RELATED.gtf NAME=REGEX...   (register 2025: per gene, relatives counted as members)
    graph_recruit.py score OUT_DIR NAME=REGEX...        (pixi env `graph`: minimap2, seqwish)   -> OUT_DIR/NAME.{gfa,scores.tsv}, summary.json

Seed of a family's graph = the loci of the `families` stage family that holds most loci named by REGEX (no annotation decides
the members). Candidates = every locus with >= 200 bases aligned to a seed locus; seed + candidates go into one seqwish graph
(as family_graph.py: minimap2 -cx asm20 -X, seqwish -k 19). SCORE of a locus = share of its non-N bases on nodes that a seed
locus OTHER than itself walks; a locus that is no candidate scores 0. Judge = the annotation: positive = locus on a gene named
by REGEX, negative = locus on any other annotated gene; unannotated loci are listed, not judged.
shortcut: a locus reaching the seed only through another non-seed locus is not a candidate (no direct alignment); upgrade by
iterating the candidate step if such loci matter."""
import sys, os, re, json, subprocess, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))   # shared with the pipeline's own scripts
import retro_edges as RE
from graph_similarity import walk
from pair_similarity import union_len
LINE = 0.30

def gene_names(loci, rgtf):
    gene, _ = RE.gene_of({g: (v[0], v[1], v[2], v[4][0], v[4][1], [], v[3]) for g, v in loci.items()}, rgtf); name = {}
    for l in open(rgtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'gene': name[re.search(r'gene_id "([^"]+)"', f[8]).group(1)] = re.search(r'gene_name "([^"]*)"', f[8]).group(1)
    return {g: name[x] for g, x in gene.items()}

def prep(gtf, copies, fasta, rgtf, out, repeats, *fams, exons=False):
    import pysam, csv
    from lookalike import mask
    from place_classes import merged
    os.makedirs(out, exist_ok=True); rp = collections.defaultdict(list)
    for l in open(repeats): f = l.split('\t'); rp[f[0]].append((int(f[1]), int(f[2])))
    rp = {c: merged(v) for c, v in rp.items()}; rs = {c: [a for a, _ in v] for c, v in rp.items()}
    loci = RE.read_loci(gtf); nm = gene_names(loci, rgtf); fa = pysam.FastaFile(fasta)
    famof = {}
    for r in csv.DictReader(open(copies), delimiter='\t'): famof.setdefault(re.sub(r'\.p\d+$', '', r['gene_id']), r['family_id'])
    with open(out + '/all.fa', 'w') as w, open(out + '/loci.tsv', 'w') as t:
        for g, (k, c, st, e, span) in loci.items():
            seq = ''.join(mask(fa.fetch(c, a, b).upper(), a, rs.get(c, []), rp.get(c, [])) for a, b in (e if exons else [span]))
            w.write(f'>{g}\n{seq}\n'); t.write(f'{g}\t{k}\t{c}:{span[0] + 1}-{span[1]}\t{nm.get(g, ".")}\t{famof.get(g, ".")}\t{len(seq) - seq.count("N")}\n')
    seqs = pysam.FastaFile(out + '/all.fa')
    with open(out + '/members.fa', 'w') as w, open(out + '/members.tsv', 'w') as t:
        for f in fams:
            n, rx = f.split('=', 1); rx = re.compile(rx); c = collections.Counter(famof[g] for g in loci if g in famof and g in nm and rx.match(nm[g]))
            if not c: print(f'{n}\tno named locus in a family'); continue
            fid = c.most_common(1)[0][0]
            for g in loci:
                if famof.get(g) == fid: w.write(f'>{n}|{g}\n{seqs.fetch(g)}\n'); t.write(f'{n}\t{fid}\t{g}\n')

def auc(pos, neg):
    """P(score of a positive > score of a negative), ties half."""
    v = sorted([(s, 1) for s in pos] + [(s, 0) for s in neg]); r = 0.0; i = 0
    while i < len(v):
        j = i
        while j < len(v) and v[j][0] == v[i][0]: j += 1
        r += sum(x[1] for x in v[i:j]) * ((i + j + 1) / 2); i = j
    return (r - len(pos) * (len(pos) + 1) / 2) / max(1, len(pos) * len(neg))

def score(out, *fams):
    import pysam
    seqs = pysam.FastaFile(out + '/all.fa'); info = {}
    for l in open(out + '/loci.tsv'): f = l.rstrip('\n').split('\t'); info[f[0]] = f
    seed = collections.defaultdict(set)
    for l in open(out + '/members.tsv'): n, fid, g = l.split(); seed[n].add(g)
    hit = collections.defaultdict(lambda: collections.defaultdict(list))
    for l in open(out + '/all.paf'):
        f = l.split('\t', 10); n, m = f[5].split('|')
        if f[0] != m: hit[n][f[0]].append((int(f[2]), int(f[3])))
    S = {}; sh = lambda c: subprocess.run(c, shell=True, check=True)
    print('family\tseed loci\tcandidates\tpositives\tnegatives\tAUC\tpositives >= 0.30\tnegatives >= 0.30\tprecision at 0.30\tlowest positive\thighest negative\tunannotated >= 0.30')
    for f in fams:
        n, rx = f.split('=', 1); rx = re.compile(rx)
        if n not in seed: continue
        cand = seed[n] | {g for g, v in hit[n].items() if union_len(v) >= 200}; pre = f'{out}/{n}'
        with open(pre + '.fa', 'w') as w:
            for g in sorted(cand): w.write(f'>{g}\n{seqs.fetch(g)}\n')
        sh(f"minimap2 -cx asm20 -X -t 16 {pre}.fa {pre}.fa > {pre}.paf 2> {pre}.mm.log"); sh(f"seqwish -s {pre}.fa -p {pre}.paf -g {pre}.gfa -t 16 -k 19 > {pre}.seqwish.log 2>&1")
        ln, isn, paths = walk(pre + '.gfa'); on = collections.defaultdict(set)
        for p in seed[n]:
            for x in paths.get(p, ()): on[x].add(p)
        sc = {}
        for p, st in paths.items():
            L = sum(ln[x] for x in st if not isn[x]); sc[p] = sum(ln[x] for x in st if not isn[x] and on[x] - {p}) / max(1, L)
        pos = {}; neg = {}; una = {}
        for g, i in info.items():
            s = sc.get(g, 0.0)
            (una if i[3] == '.' else pos if rx.match(i[3]) else neg)[g] = s
        with open(pre + '.scores.tsv', 'w') as w:
            w.write('locus\tregion\tgene\tclass\tin_seed\tscore\n')
            for g in sorted(sc, key=lambda g: -sc[g]): i = info[g]; w.write(f'{g}\t{i[2]}\t{i[3]}\t{"unannotated" if g in una else "positive" if g in pos else "negative"}\t{int(g in seed[n])}\t{sc[g]:.3f}\n')
        if len(pos) < 3: print(f'{n}\t{len(seed[n])}\t{len(cand) - len(seed[n])}\t{len(pos)}\tfewer than 3 positives: not judged'); continue
        a = auc(list(pos.values()), list(neg.values())); p3 = sum(v >= LINE for v in pos.values()); n3 = sum(v >= LINE for v in neg.values())
        top = sorted(((v, info[g][3]) for g, v in neg.items() if v >= LINE), reverse=True)
        S[n] = {'seed': len(seed[n]), 'candidates': len(cand) - len(seed[n]), 'pos': sorted(round(v, 3) for v in pos.values()), 'neg_over': [(round(v, 3), g) for v, g in top], 'negatives': len(neg),
                'neg_scored': sorted((round(v, 3) for v in neg.values() if v > 0), reverse=True), 'auc': a, 'unannotated_over': sum(v >= LINE for v in una.values())}
        print(n, len(seed[n]), len(cand) - len(seed[n]), len(pos), len(neg), f'{a:.4f}', f'{p3}/{len(pos)}', n3, f'{p3 / max(1, p3 + n3):.3f}', f'{min(pos.values()):.3f}', f'{max(neg.values()):.3f}', S[n]['unannotated_over'], sep='\t')
    json.dump(S, open(out + '/summary.json', 'w'))

def rescore(src, out, frac, *fams):
    """Register 2026: the graphs of `score` in SRC re-read with a stricter family: a node counts when at least FRAC of the seed
    loci other than the scored locus walk it (at least one). Writes OUT/NAME.scores.tsv (+ links to loci.tsv, members.tsv)."""
    import math
    frac = float(frac); os.makedirs(out, exist_ok=True); info = {}
    for f in ('loci.tsv', 'members.tsv'):
        if not os.path.exists(f'{out}/{f}'): os.symlink(os.path.abspath(f'{src}/{f}'), f'{out}/{f}')
    for l in open(src + '/loci.tsv'): f = l.rstrip('\n').split('\t'); info[f[0]] = f
    seed = collections.defaultdict(set)
    for l in open(src + '/members.tsv'): n, fid, g = l.split(); seed[n].add(g)
    for f in fams:
        n, rx = f.split('=', 1); rx = re.compile(rx)
        if not os.path.exists(f'{src}/{n}.gfa'): continue
        ln, isn, paths = walk(f'{src}/{n}.gfa'); on = collections.defaultdict(set)
        for p in seed[n]:
            for x in paths.get(p, ()): on[x].add(p)
        with open(f'{out}/{n}.scores.tsv', 'w') as w:
            w.write('locus\tregion\tgene\tclass\tin_seed\tscore\n')
            for p, st in paths.items():
                need = max(1, math.ceil(frac * (len(seed[n]) - (p in seed[n])))); L = sum(ln[x] for x in st if not isn[x])
                v = sum(ln[x] for x in st if not isn[x] and len(on[x] - {p}) >= need) / max(1, L); i = info[p]
                w.write(f'{p}\t{i[2]}\t{i[3]}\t{"unannotated" if i[3] == "." else "positive" if rx.match(i[3]) else "negative"}\t{int(p in seed[n])}\t{v:.3f}\n')

def prep_iso(gtf, copies, fasta, rgtf, out, repeats, *fams):
    """Register 2028: as prep-exons with EVERY transcript of every locus (id LOCUS::TRANSCRIPT), not one per locus."""
    import pysam, csv
    from lookalike import mask
    from place_classes import merged
    os.makedirs(out, exist_ok=True); rp = collections.defaultdict(list)
    for l in open(repeats): f = l.split('\t'); rp[f[0]].append((int(f[1]), int(f[2])))
    rp = {c: merged(v) for c, v in rp.items()}; rs = {c: [a for a, _ in v] for c, v in rp.items()}
    nm = gene_names(RE.read_loci(gtf), rgtf); fa = pysam.FastaFile(fasta); tx = collections.defaultdict(list); meta = {}
    for l in open(gtf):
        f = l.split('\t')
        if len(f) < 9: continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        if f[2] == 'transcript': meta[t] = (re.search(r'gene_id "([^"]+)"', f[8]).group(1), f[0])
        elif f[2] == 'exon': tx[t].append((int(f[3]) - 1, int(f[4])))
    famof = {}
    for r in csv.DictReader(open(copies), delimiter='\t'): famof.setdefault(re.sub(r'\.p\d+$', '', r['gene_id']), r['family_id'])
    pick = {}
    for f in fams:
        n, rx = f.split('=', 1); rx = re.compile(rx); c = collections.Counter(famof[g] for g in set(g for g, _ in meta.values()) if g in famof and g in nm and rx.match(nm[g]))
        if c: pick[c.most_common(1)[0][0]] = n
        else: print(f'{n}\tno named locus in a family')
    with open(out + '/all.fa', 'w') as w, open(out + '/loci.tsv', 'w') as t, open(out + '/members.fa', 'w') as mf, open(out + '/members.tsv', 'w') as mt:
        for tid, e in tx.items():
            g, c = meta[tid]; e.sort(); seq = ''.join(mask(fa.fetch(c, a, b).upper(), a, rs.get(c, []), rp.get(c, [])) for a, b in e); i = f'{g}::{tid}'
            w.write(f'>{i}\n{seq}\n'); t.write(f'{i}\t{"U" if len(e) == 1 else "S"}\t{c}:{e[0][0] + 1}-{e[-1][1]}\t{nm.get(g, ".")}\t{famof.get(g, ".")}\t{len(seq) - seq.count("N")}\n')
            if famof.get(g) in pick: n = pick[famof[g]]; mf.write(f'>{n}|{i}\n{seq}\n'); mt.write(f'{n}\t{famof[g]}\t{i}\n')

def iso_score(out, frac, *fams):
    """Register 2028: graph of all isoforms. A node counts for a transcript when >= FRAC of the seed LOCI other than its own walk
    it (by any isoform). Arm B (OUT/B): score = share of the transcript on such nodes. Arm C (OUT/C): the larger of that and the
    share of those nodes' bases the transcript walks (the family core it carries)."""
    import pysam, math
    frac = float(frac); seqs = pysam.FastaFile(out + '/all.fa'); info = {}
    for l in open(out + '/loci.tsv'): f = l.rstrip('\n').split('\t'); info[f[0]] = f
    seed = collections.defaultdict(set)
    for l in open(out + '/members.tsv'): n, fid, g = l.split(); seed[n].add(g)
    hit = collections.defaultdict(lambda: collections.defaultdict(list))
    for l in open(out + '/all.paf'):
        f = l.split('\t', 10); n, m = f[5].split('|')
        if f[0] != m: hit[n][f[0]].append((int(f[2]), int(f[3])))
    sh = lambda c: subprocess.run(c, shell=True, check=True); loc = lambda t: t.split('::')[0]
    for arm in 'BC':
        os.makedirs(f'{out}/{arm}', exist_ok=True)
        for f in ('loci.tsv', 'members.tsv'):
            if not os.path.exists(f'{out}/{arm}/{f}'): os.symlink(os.path.abspath(f'{out}/{f}'), f'{out}/{arm}/{f}')
    for f in fams:
        n, rx = f.split('=', 1); rx = re.compile(rx)
        if n not in seed: continue
        cand = seed[n] | {g for g, v in hit[n].items() if union_len(v) >= 200}; pre = f'{out}/{n}'
        with open(pre + '.fa', 'w') as w:
            for g in sorted(cand): w.write(f'>{g}\n{seqs.fetch(g)}\n')
        sh(f"minimap2 -cx asm20 -X -t 16 {pre}.fa {pre}.fa > {pre}.paf 2> {pre}.mm.log"); sh(f"seqwish -s {pre}.fa -p {pre}.paf -g {pre}.gfa -t 16 -k 19 > {pre}.seqwish.log 2>&1")
        ln, isn, paths = walk(pre + '.gfa'); on = collections.defaultdict(set); sl = {loc(t) for t in seed[n]}
        for p in seed[n]:
            for x in paths.get(p, ()):
                if not isn[x]: on[x].add(loc(p))
        W = {a: open(f'{out}/{a}/{n}.scores.tsv', 'w') for a in 'BC'}
        for w in W.values(): w.write('locus\tregion\tgene\tclass\tin_seed\tscore\n')
        core_cache = {}
        for p, st in paths.items():
            lp = loc(p); key = lp if lp in sl else ''
            if key not in core_cache:
                need = max(1, math.ceil(frac * (len(sl) - (lp in sl)))); core = {x for x, v in on.items() if len(v - {lp}) >= need}; core_cache[key] = (core, sum(ln[x] for x in core))
            core, cl = core_cache[key]; L = sum(ln[x] for x in st if not isn[x])
            b = sum(ln[x] for x in st if x in core) / max(1, L); c = sum(ln[x] for x in set(st) & core) / max(1, cl); i = info[p]
            for a, v in (('B', b), ('C', max(b, c))): W[a].write(f'{p}\t{i[2]}\t{i[3]}\t{"unannotated" if i[3] == "." else "positive" if rx.match(i[3]) else "negative"}\t{int(p in seed[n])}\t{v:.3f}\n')
        for w in W.values(): w.close()

def labels(src, out, rels, rgtf, frac, *fams):
    """Register 2029: locus labels from the all-isoform graphs of `iso-score` in SRC. core = nodes >= FRAC of the other seed loci
    walk. MEMBER = an isoform with >= 0.30 of its bases on the core; FUSION = no such isoform but one carrying >= 200 core bases;
    else OFF (a seed locus that is OFF is DROPPED). A member is PARTIAL when the most core bases one of its isoforms carries is
    under half the median of the member seed loci, UNSPLICED when every isoform is single-exon. Genes: named (REGEX), relative
    (RELATIONS but readthrough, or related_group), readthrough partner of a named gene or relative, else outsider."""
    import math, statistics
    frac = float(frac); os.makedirs(out, exist_ok=True); info = {}
    for l in open(src + '/loci.tsv'): f = l.rstrip('\n').split('\t'); info[f[0]] = f
    seed = collections.defaultdict(set)
    for l in open(src + '/members.tsv'): n, fid, g = l.split(); seed[n].add(g)
    rel = collections.defaultdict(set); rt = collections.defaultdict(set); grp = {}; bio = {}
    for l in list(open(rels))[1:]:
        a, na, b, nb, r, _ = l.rstrip('\n').split('\t'); (rt if r == 'readthrough' else rel)[na].add(nb); (rt if r == 'readthrough' else rel)[nb].add(na)
    for l in open(rgtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'gene':
            nm = re.search(r'gene_name "([^"]*)"', f[8]).group(1); m = re.search(r'related_group "([^"]+)"', f[8]); bio[nm] = re.search(r'gene_biotype "([^"]*)"', f[8]).group(1)
            if m and m.group(1) != '.': grp[nm] = m.group(1)
    allg = {i[3] for i in info.values() if i[3] != '.'}; loc = lambda t: t.split('::')[0]; S = {}
    print('family\tseed loci\tdropped\tdropped named or relative\tnamed genes\tmember\tfusion only\toff\tmember genes: named\trelative\treadthrough partner\toutsider\tallowed share\tfusion genes\tof them allowed\tpartial members\tpartial that are pseudogenes\tfull that are pseudogenes')
    for f in fams:
        n, rx = f.split('=', 1); rx = re.compile(rx)
        if not os.path.exists(f'{src}/{n}.gfa'): continue
        ln, isn, paths = walk(f'{src}/{n}.gfa'); on = collections.defaultdict(set); sl = {loc(t) for t in seed[n]}
        for p in seed[n]:
            for x in paths.get(p, ()):
                if not isn[x]: on[x].add(loc(p))
        best = collections.defaultdict(lambda: [0.0, 0, True]); cache = {}
        for p, st in paths.items():
            lp = loc(p); key = lp if lp in sl else ''
            if key not in cache: need = max(1, math.ceil(frac * (len(sl) - (lp in sl)))); cache[key] = {x for x, v in on.items() if len(v - {lp}) >= need}
            core = cache[key]; L = sum(ln[x] for x in st if not isn[x]); b = sum(ln[x] for x in st if x in core) / max(1, L); cb = sum(ln[x] for x in set(st) & core)
            v = best[lp]; v[2] = v[2] and info[p][1] == 'U'
            if b >= 0.30: v[0] = max(v[0], b); v[1] = max(v[1], cb) if v[0] >= 0.30 else cb
            elif v[0] < 0.30: v[1] = max(v[1], cb)
        lab = {l: 'member' if v[0] >= 0.30 else 'fusion' if v[1] >= 200 else 'off' for l, v in best.items()}
        med = statistics.median([best[l][1] for l in sl if lab.get(l) == 'member'] or [0])
        sub = {l: ('unspliced' if best[l][2] else 'partial' if best[l][1] < 0.5 * med else 'full') for l in lab if lab[l] == 'member'}
        gname = {}
        for t, i in info.items(): gname.setdefault(loc(t), i[3])
        ann = {g for g in bio if rx.match(g)}   # every annotated gene of the pattern, assembled or not: a readthrough gene's partner need not be assembled
        named = {g for g in allg if g in ann}; relv = (set().union(*(rel[g] for g in ann)) | {g for g in bio if g in grp and grp[g] in {grp.get(x) for x in ann} - {None}}) - ann; rtp = set().union(*(rt[g] for g in ann | relv)) - ann - relv
        cls = lambda g: 'named' if g in named else 'relative' if g in relv else 'readthrough' if g in rtp else 'outsider'
        order = {'member': 2, 'fusion': 1, 'off': 0}; gl = {}
        for l, v in lab.items():
            g = gname.get(l, '.')
            if g != '.' and order[v] > order.get(gl.get(g, 'off'), 0) or g not in gl and g != '.': gl[g] = v
        with open(f'{out}/{n}.labels.tsv', 'w') as w:
            w.write('locus\tgene\tgene_class\tin_seed\tlabel\tsubtype\tbest_share\tcore_bases\n')
            for l in sorted(lab, key=lambda l: (-order[lab[l]], gname.get(l, '.'))):
                g = gname.get(l, '.'); w.write(f"{l}\t{g}\t{cls(g) if g != '.' else 'unannotated'}\t{int(l in sl)}\t{'dropped' if lab[l] == 'off' and l in sl else lab[l]}\t{sub.get(l, '.')}\t{best[l][0]:.3f}\t{best[l][1]}\n")
        drop = [l for l in sl if lab.get(l, 'off') == 'off']; dn = [gname.get(l, '.') for l in drop if cls(gname.get(l, '.')) in ('named', 'relative')]
        mg = collections.Counter(cls(g) for g, v in gl.items() if v == 'member'); fg = [g for g, v in gl.items() if v == 'fusion']; fa = [g for g in fg if cls(g) != 'outsider']
        ng = {g: gl.get(g, 'off') for g in named}; allowed = (mg['named'] + mg['relative'] + mg['readthrough']) / max(1, sum(mg.values()))
        pm = [l for l in sub if sub[l] == 'partial' and gname.get(l, '.') != '.']; fm = [l for l in sub if sub[l] == 'full' and gname.get(l, '.') != '.']; ps = lambda L: sum('pseudogene' in bio.get(gname[l], '') for l in L)
        S[n] = {'seed': len(sl), 'dropped': sorted(gname.get(l, '.') for l in drop), 'dropped_named': dn, 'named': collections.Counter(ng.values()), 'member_genes': mg, 'allowed': allowed, 'fusion_genes': sorted(fg), 'fusion_allowed': sorted(fa),
                'outsider_members': sorted(g for g, v in gl.items() if v == 'member' and cls(g) == 'outsider'), 'partial': [len(pm), ps(pm)], 'full': [len(fm), ps(fm)]}
        c = S[n]['named']; print(n, len(sl), len(drop), len(dn), len(named), c['member'], c['fusion'], c['off'], mg['named'], mg['relative'], mg['readthrough'], mg['outsider'], f'{allowed:.2f}', len(fg), len(fa), len(pm), ps(pm), f'{ps(fm)}/{len(fm)}', sep='\t')
    json.dump(S, open(out + '/labels.json', 'w'))

def gene_classes(rels, rgtf, rx):
    """Gene name -> named / relative / readthrough / outsider (the judge of rows 2029 / 2030), and name -> biotype."""
    rel = collections.defaultdict(set); rt = collections.defaultdict(set); grp = {}; bio = {}
    for l in list(open(rels))[1:]:
        a, na, b, nb, r, _ = l.rstrip('\n').split('\t'); (rt if r == 'readthrough' else rel)[na].add(nb); (rt if r == 'readthrough' else rel)[nb].add(na)
    for l in open(rgtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'gene':
            nm = re.search(r'gene_name "([^"]*)"', f[8]).group(1); m = re.search(r'related_group "([^"]+)"', f[8]); bio[nm] = re.search(r'gene_biotype "([^"]*)"', f[8]).group(1)
            if m and m.group(1) != '.': grp[nm] = m.group(1)
    ann = {g for g in bio if rx.match(g)}; relv = (set().union(*(rel[g] for g in ann)) | {g for g in bio if g in grp and grp[g] in {grp.get(x) for x in ann} - {None}}) - ann; rtp = set().union(*(rt[g] for g in ann | relv)) - ann - relv
    return (lambda g: 'named' if g in ann else 'relative' if g in relv else 'readthrough' if g in rtp else 'outsider'), bio

def exon_labels(src, gtf, out, rels, rgtf, frac, *fams):
    """Register 2030: labels on EXONS, from the all-isoform graphs of `iso-score` in SRC. Each exon = the stretch of its
    isoform's path between its boundaries; two exons are one class when the graph bases they share are >= half of the shorter
    (single linkage). FAMILY EXON = a class with exons of >= FRAC of the seed loci (at least 2). Per locus, over its isoforms:
    MEMBER = a spliced isoform with >= 2 family exons that are >= half of its exons; FUSION = not a member, but an isoform
    with >= 2 family exons among other exons; UNSPLICED = single-exon locus whose exon is a family exon; else OFF
    (a seed locus that is OFF is DROPPED)."""
    import math
    frac = float(frac); os.makedirs(out, exist_ok=True); info = {}
    for l in open(src + '/loci.tsv'): f = l.rstrip('\n').split('\t'); info[f[0]] = f
    seed = collections.defaultdict(set)
    for l in open(src + '/members.tsv'): n, fid, g = l.split(); seed[n].add(g)
    tx = collections.defaultdict(list)
    for l in open(gtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'exon': tx[re.search(r'transcript_id "([^"]+)"', f[8]).group(1)].append((int(f[3]) - 1, int(f[4])))
    loc = lambda t: t.split('::')[0]; S = {}
    print('family\tseed loci\tfamily exons\tdropped\tdropped named or relative\tnamed genes\tmember\tfusion only\tunspliced only\toff\tmember genes: named\trelative\treadthrough partner\toutsider\tallowed share\tfusion genes\tof them allowed\tmember loci with a chain another locus has')
    for f in fams:
        n, rx = f.split('=', 1); rx = re.compile(rx)
        if not os.path.exists(f'{src}/{n}.gfa'): continue
        ln, isn, paths = walk(f'{src}/{n}.gfa'); cls, bio = gene_classes(rels, rgtf, rx); sl = {loc(t) for t in seed[n]}
        sign = {}   # walk() drops the orientation of a step; an exon is an interval INSIDE each node, so it is needed here
        for l in open(f'{src}/{n}.gfa'):
            if l[0] == 'P': f = l.split('\t'); sign[f[1]] = [x[-1] for x in f[2].split(',')]
        uniq = {}; ex_of = {}   # exon signature -> id ; transcript -> [exon ids]
        for p, st in paths.items():
            e = sorted(tx[p.split('::')[1]]); cuts = []; x = 0
            for a, b in e: cuts.append((x, x + b - a)); x += b - a
            off = 0; k = 0; cur = collections.Counter(); ids = []
            cur = {}
            for nd, sg in zip(st, sign[p]):
                a, b = off, off + ln[nd]
                while k < len(cuts) and a < b:
                    lo, hi = max(a, cuts[k][0]) - off, min(b, cuts[k][1]) - off
                    if hi > lo and not isn[nd]: cur[nd] = (lo, hi) if sg == '+' else (ln[nd] - hi, ln[nd] - lo)   # bases of the node this exon covers, in the node's own direction
                    if b >= cuts[k][1]:
                        sig = (frozenset((m, v[0], v[1]) for m, v in cur.items()), cuts[k][1] - cuts[k][0]); ids.append(uniq.setdefault(sig, len(uniq))); cur = {}; a = cuts[k][1]; k += 1
                    else: break
                off += ln[nd]
            ex_of[p] = ids
        U = [None] * len(uniq)
        for sig, i in uniq.items(): U[i] = ({m: (lo, hi) for m, lo, hi in sig[0]}, sig[1])
        par = list(range(len(U)))
        def find(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        idx = collections.defaultdict(list)
        for i, (d, L) in enumerate(U):
            for nd in d: idx[nd].append(i)
        seen = set()
        for nd, Lst in idx.items():
            for a in Lst:
                for b in Lst:
                    if a < b and (a, b) not in seen:
                        seen.add((a, b))
                        if sum(max(0, min(v[1], U[b][0][m][1]) - max(v[0], U[b][0][m][0])) for m, v in U[a][0].items() if m in U[b][0]) >= 0.5 * min(U[a][1], U[b][1]): par[find(a)] = find(b)
        cl_loci = collections.defaultdict(set)
        for p, ids in ex_of.items():
            if loc(p) in sl:
                for i in ids: cl_loci[find(i)].add(loc(p))
        DUMP = open(f'{out}/{n}.isoforms.tsv', 'w') if os.environ.get('EXON_LABELS_DUMP') else None   # per isoform: label, exons as class:length:other seed loci with the class
        lab = {}; chains = collections.defaultdict(set); mchain = collections.defaultdict(set); order = {'member': 3, 'fusion': 2, 'unspliced': 1, 'off': 0}
        for p, ids in ex_of.items():
            lp = loc(p); need = max(2, math.ceil(frac * (len(sl) - (lp in sl)))); c = [find(i) for i in ids]; fam_ex = [x for x in c if len(cl_loci[x] - {lp}) >= need]; nf = len(set(fam_ex)); nt = len(set(c))
            v = 'member' if nt >= 2 and nf >= 2 and nf >= 0.5 * nt else 'fusion' if nf >= 2 else 'unspliced' if nt == 1 and nf == 1 else 'off'
            if order[v] > order.get(lab.get(lp, 'off'), -1) or lp not in lab: lab[lp] = v
            if v == 'member': ch = tuple(sorted(set(c))); chains[ch].add(lp); mchain[lp].add(ch)
            if DUMP is not None: DUMP.write(f"{p}\t{info[p][3]}\t{int(lp in sl)}\t{v}\t{nt}\t{nf}\t{','.join(f'{x}:{U[i][1]}:{len(cl_loci[x] - {lp})}' for i, x in zip(ids, c))}\n")
        gname = {}
        for t, i in info.items(): gname.setdefault(loc(t), i[3])
        gl = {}
        for l, v in lab.items():
            g = gname.get(l, '.')
            if g != '.' and order[v] > order.get(gl.get(g), -1): gl[g] = v
        with open(f'{out}/{n}.labels.tsv', 'w') as w:
            w.write('locus\tgene\tgene_class\tin_seed\tlabel\tshares_a_chain\n')
            for l in sorted(lab, key=lambda l: (-order[lab[l]], gname.get(l, '.'))):
                g = gname.get(l, '.'); w.write(f"{l}\t{g}\t{cls(g) if g != '.' else 'unannotated'}\t{int(l in sl)}\t{'dropped' if lab[l] == 'off' and l in sl else lab[l]}\t{int(any(len(chains[c]) >= 2 for c in mchain[l]))}\n")
        allg = {i[3] for i in info.values() if i[3] != '.'}; named = {g for g in allg if cls(g) == 'named'}
        drop = [l for l in sl if lab.get(l, 'off') == 'off']; dn = sorted(gname.get(l, '.') for l in drop if gname.get(l, '.') != '.' and cls(gname[l]) in ('named', 'relative'))
        mg = collections.Counter(cls(g) for g, v in gl.items() if v == 'member'); fg = sorted(g for g, v in gl.items() if v == 'fusion'); fa = [g for g in fg if cls(g) != 'outsider']
        ng = collections.Counter(gl.get(g, 'off') for g in named); allowed = (mg['named'] + mg['relative'] + mg['readthrough']) / max(1, sum(mg.values()))
        ml = [l for l, v in lab.items() if v == 'member']; shared = sum(1 for l in ml if any(len(chains[c]) >= 2 for c in mchain[l]))
        S[n] = {'seed': len(sl), 'family_exons': sum(1 for x, v in cl_loci.items() if len(v) >= max(2, math.ceil(frac * len(sl)))), 'dropped': sorted(gname.get(l, '.') for l in drop), 'dropped_named': dn, 'named': ng, 'member_genes': mg, 'allowed': allowed,
                'fusion_genes': fg, 'fusion_allowed': fa, 'outsider_members': sorted(g for g, v in gl.items() if v == 'member' and cls(g) == 'outsider'), 'member_loci': len(ml), 'member_loci_shared_chain': shared, 'named_total': len(named)}
        print(n, len(sl), S[n]['family_exons'], len(drop), len(dn), len(named), ng['member'], ng['fusion'], ng['unspliced'], ng['off'], mg['named'], mg['relative'], mg['readthrough'], mg['outsider'], f'{allowed:.2f}', len(fg), len(fa), f'{shared}/{len(ml)}', sep='\t')
    json.dump(S, open(out + '/labels.json', 'w'))

def genes(out, rels, rgtf, *fams):
    """Register 2025: the scores of `score` counted per annotated GENE (its best locus). named = gene named by REGEX; relative =
    a gene RELATIONS.tsv lists with a named gene (any relation but readthrough) or of a named gene's related_group; else outsider."""
    best = collections.defaultdict(dict); allg = set()
    for l in open(out + '/loci.tsv'):
        f = l.rstrip('\n').split('\t')
        if f[3] != '.': allg.add(f[3])
    loc = {l.split('\t')[0]: l.split('\t')[3] for l in open(out + '/loci.tsv')}
    rel = collections.defaultdict(set); grp = {}
    for l in list(open(rels))[1:]:
        a, na, b, nb, r, _ = l.rstrip('\n').split('\t')
        if r != 'readthrough': rel[na].add(nb); rel[nb].add(na)
    for l in open(rgtf):
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'gene':
            m = re.search(r'related_group "([^"]+)"', f[8])
            if m and m.group(1) != '.': grp[re.search(r'gene_name "([^"]*)"', f[8]).group(1)] = m.group(1)
    S = {}; print('family\tnamed genes\ton the graph\tshare\trelatives on the graph\toutsiders on the graph\tprecision\tK1\tK2\toutsider genes')
    for f in fams:
        n, rx = f.split('=', 1); rx = re.compile(rx); p = f'{out}/{n}.scores.tsv'
        if not os.path.exists(p): continue
        sc = collections.defaultdict(float)
        for l in list(open(p))[1:]:
            x = l.rstrip('\n').split('\t')
            if loc.get(x[0], '.') != '.': sc[loc[x[0]]] = max(sc[loc[x[0]]], float(x[5]))
        named = {g for g in allg if rx.match(g)}
        if len(named) < 3: print(f'{n}\t{len(named)}\tfewer than 3 named genes: not judged'); continue
        ok = set().union(*(rel[g] for g in named)) | {g for g in allg if g in grp and grp[g] in {grp.get(x) for x in named}}
        over = {g for g, v in sc.items() if v >= LINE}; a = len(over & named); r = sorted(over & ok - named); o = sorted(over - ok - named)
        k1 = a / len(named); k2 = (a + len(r)) / max(1, len(over)); S[n] = {'named': len(named), 'on': a, 'relatives': r, 'outsiders': o, 'k1': k1, 'k2': k2}
        print(n, len(named), a, f'{k1:.2f}', len(r), len(o), f'{k2:.2f}', 'holds' if k1 >= 0.8 else 'FAILS', 'holds' if k2 >= 0.8 else 'FAILS', ','.join(o[:12]), sep='\t')
    json.dump(S, open(out + '/genes.json', 'w'))

if __name__ == '__main__':
    if sys.argv[1:] == ['--selftest']:
        assert auc([1, 1], [0, 0]) == 1 and auc([0, 1], [0, 1]) == 0.5 and auc([0.2], [0.5, 0.1]) == 0.5
        print('graph_recruit selftest ok')
    elif sys.argv[1] in ('prep', 'prep-exons'): prep(*sys.argv[2:], exons=sys.argv[1] == 'prep-exons')
    elif sys.argv[1] == 'genes': genes(*sys.argv[2:])
    elif sys.argv[1] == 'exon-labels': exon_labels(*sys.argv[2:])
    elif sys.argv[1] == 'labels': labels(*sys.argv[2:])
    elif sys.argv[1] == 'prep-isoforms': prep_iso(*sys.argv[2:])
    elif sys.argv[1] == 'iso-score': iso_score(*sys.argv[2:])
    elif sys.argv[1] == 'rescore': rescore(*sys.argv[2:])
    else: score(*sys.argv[2:])
