#!/usr/bin/env python3
"""Row 2337 (docs/PREREG_graph_usage_2026-12-10.md): differential usage on the graph of a locus. On one genome the
graph of a locus with its transcripts as paths (gene_graph.build) is the locus cut at every exon boundary, with a
junction edge per intron and a continuation edge to the next base. A branch point = one side of an exon boundary where
an intron begins (L, the last exon base) or ends (R, the first exon base); its edges = the introns there + `cont`.

    graph_usage.py count GTF BAM OUT.edges.tsv [--threads N]     reads on the edges, one library
    graph_usage.py table GTF OUT.tsv junction|graph NAME=EDGES.tsv ...   count table for usage_test.py prep / test
                   unit = edge at a branch point, "gene" = GENE|chrom|side|position; junction = without `cont`
    graph_usage.py presence GTF OUT.tsv A1.edges.tsv,A2... B1.edges.tsv,...   graph against graph: an edge with >= 5
                   reads in one condition and none in the other (written as a result table: FDR 0 / 1, difference 1 / 0)
    graph_usage.py sim POOL.truth.tsv OUT_DIR SEED [std|absent|hap|copies]   six libraries with planted switches
    graph_usage.py famcalls GTF GENOME.fa COPIES.tsv POOL.bam OUT_DIR     reads to copies on each family's graph (row 2340)
    graph_usage.py copytable calls CALLS.tsv OUT.tsv LIB=NAMES ... | counts COUNTS.tsv COPIES.tsv OUT.tsv
    graph_usage.py sharecmp IDEAL.tsv NAME=TABLE.tsv ...
    graph_usage.py haptable OUT.tsv [--gtf GTF] NAME=PREFIX ...          per-haplotype units from each library's haplotype report (row 2343)
    graph_usage.py crossg SPECIES.tsv ORTH_DIR OUT_DIR TAG=PREFIX ... ; crossagree OUT_DIR TAG ...   (row 2344)
                   count --hap PREFIX.hap.reads.tsv.gz also writes OUT.edges.tsv.h0 / .h1 (reads of each haplotype)
    graph_usage.py score TRUTH.genes.tsv GTF NAME=RESULT.tsv[:FDR_COLUMN] ...   gene-level recall and false share
    graph_usage.py check GTF GENOME.fa OUT_DIR GENE,GENE,...    the sites against a real seqwish + `vg rna` graph
    graph_usage.py --selftest

count: primary alignments, introns of the GTF only; a read continues at a boundary when one aligned block covers
OV = 10 bases on both sides.
shortcut: read strand is not used, so a read of an antisense gene counts as `cont`; filter by strand before quoting
continuation calls at loci with genes on both strands."""
import sys, os, re, collections, bisect, hashlib
OV, FDR, MIN_DIFF, PRES = 10, 0.05, 0.1, 5


def gtf_tx(path):
    """-> {transcript: (chrom, gene, sorted exons 1-based closed)}"""
    tx = {}
    for l in open(path):
        f = l.split("\t")
        if len(f) > 8 and f[2] == "exon":
            t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
            tx.setdefault(t, (f[0], re.search(r'gene_id "([^"]+)"', f[8]).group(1), []))[2].append((int(f[3]), int(f[4])))
    for v in tx.values(): v[2].sort()
    return tx


def introns_of(ex):
    return [(a[1], b[0]) for a, b in zip(ex, ex[1:])]            # (last exon base, first base of the next exon)


def sites(tx):
    """-> {(chrom, a, b): gene}, {chrom: sorted L positions}, {chrom: sorted R positions}"""
    I, L, R = {}, collections.defaultdict(set), collections.defaultdict(set)
    for c, g, ex in tx.values():
        for a, b in introns_of(ex):
            I.setdefault((c, a, b), g); L[c].add(a); R[c].add(b)
    return I, {c: sorted(v) for c, v in L.items()}, {c: sorted(v) for c, v in R.items()}


def read_edges(start0, cigar, I, chrom, L, R):
    """one alignment -> edges it supports: ('J', a, b), ('L', p), ('R', q)"""
    out, pos, s = [], start0, start0 + 1
    blocks = []
    for op, n in cigar:
        if op in (0, 2, 7, 8): pos += n
        elif op == 3:
            blocks.append((s, pos))
            if (chrom, pos, pos + n + 1) in I: out.append(("J", pos, pos + n + 1))
            pos += n; s = pos + 1
    blocks.append((s, pos))
    for s, e in blocks:
        for p in L[bisect.bisect_left(L, s + OV - 1):bisect.bisect_right(L, e - OV)]: out.append(("L", p))
        for q in R[bisect.bisect_left(R, s + OV):bisect.bisect_right(R, e - OV + 1)]: out.append(("R", q))
    return out


HAP = {}                                                         # read -> "0" | "1" (count --hap), inherited by the workers


def count_chrom(job):
    import pysam
    bam, chrom, I, L, R = job
    c = {"": collections.Counter(), "0": collections.Counter(), "1": collections.Counter()}
    with pysam.AlignmentFile(bam) as b:
        if chrom not in b.references: return chrom, c
        for r in b.fetch(chrom):
            if not (r.is_secondary or r.is_supplementary or r.is_unmapped):
                e = read_edges(r.reference_start, r.cigartuples, I, chrom, L, R); c[""].update(e)
                if r.query_name in HAP: c[HAP[r.query_name]].update(e)
    return chrom, c


def count(a):
    import multiprocessing
    th = int(a[a.index("--threads") + 1]) if "--threads" in a else 4
    I, L, R = sites(gtf_tx(a[0]))
    if "--hap" in a:                                             # PREFIX.hap.reads.tsv.gz of hap_phase.py report: gene, read, 0 | 1
        import gzip
        for l in gzip.open(a[a.index("--hap") + 1], "rt"):
            f = l.split()
            if len(f) > 2 and f[2] in ("0", "1"): HAP[f[1]] = f[2]
    jobs = [(a[1], c, {k for k in I if k[0] == c}, L[c], R.get(c, [])) for c in sorted(L)]
    outs = {"": a[2]} | ({"0": a[2] + ".h0", "1": a[2] + ".h1"} if HAP else {})
    with multiprocessing.Pool(th) as pool:
        F = {h: open(o + ".tmp", "w") for h, o in outs.items()}; n = 0
        for chrom, C in pool.imap(count_chrom, jobs):
            for h, f in F.items():
                for e, v in sorted(C[h].items()):
                    f.write(f"{chrom}\t" + "\t".join(map(str, e + ("",) * (3 - len(e)))) + f"\t{v}\n"); n += v * (h == "")
    for h, o in outs.items(): F[h].close(); os.replace(o + ".tmp", o)
    print(f"count: {n} edge observations on {len(I)} introns, {sum(map(len, L.values()))} + {sum(map(len, R.values()))} branch points")


def load_edges(path):
    return {tuple(l.split("\t")[:4]): int(l.split("\t")[4]) for l in open(path).read().splitlines()}


def units(I, edges, graph):
    """-> {(unit, group): [counts per library]}; edges = list of load_edges tables"""
    gene_L, gene_R = {}, {}
    for (c, a, b), g in I.items(): gene_L.setdefault((c, a), g); gene_R.setdefault((c, b), g)
    U = collections.defaultdict(lambda: [0] * len(edges))
    for i, E in enumerate(edges):
        for (c, k, x, y), v in E.items():
            if k == "J":
                U[f"{c}:L:{x}:{y}", f"{gene_L[c, int(x)]}|{c}|L|{x}"][i] = v
                U[f"{c}:R:{y}:{x}", f"{gene_R[c, int(y)]}|{c}|R|{y}"][i] = v
            elif graph:
                U[f"{c}:{k}:{x}:cont", f"{(gene_L if k == 'L' else gene_R)[c, int(x)]}|{c}|{k}|{x}"][i] = v
    return U


def table(a):
    I = sites(gtf_tx(a[0]))[0]; names = [x.split("=")[0] for x in a[3:]]
    U = units(I, [load_edges(x.split("=")[1]) for x in a[3:]], {"junction": False, "graph": True}[a[2]])
    with open(a[1], "w") as f:
        f.write("transcript_id\tgene_id\t" + "\t".join(names) + "\n")
        for (u, g), v in sorted(U.items(), key=lambda kv: (kv[0][1], kv[0][0])): f.write(f"{u}\t{g}\t" + "\t".join(map(str, v)) + "\n")
    print(f"table ({a[2]}): {len(U)} units at {len({g for _, g in U})} branch points")


def presence(a):
    I = sites(gtf_tx(a[0]))[0]; A, B = ([load_edges(p) for p in x.split(",")] for x in a[2:4])
    U = units(I, A + B, True); n = 0
    with open(a[1], "w") as f:
        f.write("transcript_id\tgene_id\tregular_FDR\tusage_diff\n")
        for (u, g), v in sorted(U.items()):
            x, y = sum(v[:len(A)]), sum(v[len(A):]); d = (x >= PRES and y == 0) or (y >= PRES and x == 0); n += d
            f.write(f"{u}\t{g}\t{0 if d else 1}\t{1 if d else 0}\n")
    print(f"presence: {n} of {len(U)} edges in one condition's graph only")


def sim(a):
    """POOL.truth.tsv OUT_DIR SEED [std | absent | hap | hap2 | copies] [SWITCHED_GROUPS]: six libraries as read-name lists, truth.genes.tsv, ideal.table.tsv.
    std: 150 strong (isoform 1 at 2/3 -> 1/3), 150 weak (-> 1/2). absent: 150 absent (isoform 2 gets nothing in B), 150 strong.
    hap: 300 genes, in B haplotype 1 (reads without .h2) uses isoform 1 only and haplotype 2 at 1/3; total unchanged.
    copies (needs plan.tsv beside the truth): group = family, unit = copy; a third of the families switch a pair of copies."""
    import numpy as np
    design = a[3] if len(a) > 3 else "std"
    rng = np.random.default_rng(int(a[2])); os.makedirs(a[1], exist_ok=True)
    md5 = lambda x: hashlib.md5((a[2] + str(x)).encode()).hexdigest()
    fam = {}
    if design == "copies":
        for l in open(os.path.join(os.path.dirname(a[0]), "plan.tsv")).read().splitlines()[1:]: fam[l.split("\t")[1]] = l.split("\t")[0]
    pool = collections.defaultdict(lambda: collections.defaultdict(list))
    for l in open(a[0]).read().splitlines()[1:]:
        r, g, t = l.split("\t")
        if design == "copies": pool[fam[g]][g].append(r)
        elif design.startswith("hap"): pool[g][t, r.endswith(".h2")].append(r)
        else: pool[g][t].append(r)
    hap2 = design == "hap2"; design = "hap" if hap2 else design      # hap2 (row 2343): in B haplotype 1 goes to 1/3, haplotype 2 stays: the gene total moves
    groups = sorted((g for g in pool if len(pool[g]) >= 2), key=md5); nsw = int(a[4]) if len(a) > 4 else len(groups) // 3 if design == "copies" else 300
    first = {"std": "strong", "absent": "absent", "hap": "hap", "copies": "strong"}[design]
    second = {"std": "weak", "absent": "strong"}.get(design, first)
    libs = ["A1", "A2", "A3", "B1", "B2", "B3"]; out = {s: [] for s in libs}; short = 0
    name = lambda u: f"{u[0]}@h{int(u[1])}" if design == "hap" else u
    with open(a[1] + "/truth.genes.tsv", "w") as f, open(a[1] + "/ideal.table.tsv", "w") as ideal:
        f.write("gene\tclass\tiso1\tiso2\t" + "\t".join(libs) + "\n"); ideal.write("transcript_id\tgene_id\t" + "\t".join(libs) + "\n")
        for i, g in enumerate(groups):
            P = collections.defaultdict(list, {u: list(rng.permutation(r)) for u, r in pool[g].items()})
            cls = first if i < nsw // 2 else second if i < nsw else "null"; rest = []
            if design == "hap":
                size = collections.Counter()
                for (t, h), r in P.items(): size[t] += len(r)
                (t1, _), (t2, _) = size.most_common(2); pairs = [((t1, False), (t2, False)), ((t1, True), (t2, True))]
            elif design == "copies":
                us = sorted(P, key=md5); pairs = [(us[0], us[1])]; rest = us[2:]
            else: pairs = [tuple(u for u, _ in sorted(P.items(), key=lambda kv: -len(kv[1]))[:2])]
            cnt = collections.defaultdict(lambda: [0] * 6)
            def take(u, k, j):
                nonlocal short
                k_ = min(k, len(P[u])); short += k_ < k; out[libs[j]].extend(P[u].pop() for _ in range(k_)); cnt[u][j] = k_
            for j, s in enumerate(libs):
                B = s[0] == "B" and cls != "null"; f_ = 2 ** rng.uniform(-1, 1)
                if design == "hap":
                    n = rng.poisson(60 * f_); n0 = rng.binomial(n, 0.5); alloc = [(pairs[0], n0, (1 / 3 if hap2 else 1.0) if B else 2 / 3), (pairs[1], n - n0, 1 / 3 if B and not hap2 else 2 / 3)]
                elif design == "copies":
                    k = len(pairs[0]) + len(rest); n = rng.poisson(40 * k * f_); npair = rng.binomial(n, 2 / k); alloc = [(pairs[0], npair, 1 / 3 if B else 2 / 3)]
                    for u, c in zip(rest, rng.multinomial(n - npair, [1 / len(rest)] * len(rest)) if rest else []): take(u, int(c), j)
                else:
                    m = 2 / 3 if not B else {"strong": 1 / 3, "weak": 1 / 2, "absent": 1.0}[cls]; alloc = [(pairs[0], rng.poisson(60 * f_), m)]
                for (u1, u2), n, m in alloc:
                    k1 = rng.binomial(n, 1.0 if m == 1 else rng.beta(m * 30, (1 - m) * 30)); take(u1, int(k1), j); take(u2, int(n - k1), j)
            u1, u2 = pairs[0]
            f.write(f"{g}\t{cls}\t{u1[0] if design == 'hap' else u1}\t{u2[0] if design == 'hap' else u2}\t" + "\t".join(f"{x}:{y}" for x, y in zip(cnt[u1], cnt[u2])) + "\n")
            for u in sorted(cnt, key=str): ideal.write(f"{name(u)}\t{g}\t" + "\t".join(map(str, cnt[u])) + "\n")
    for s in libs: open(f"{a[1]}/{s}.names", "w").write("\n".join(out[s]) + "\n")
    print(f"sim ({design}): {len(groups)} groups, {nsw} switched, reads per library {[len(out[s]) for s in libs]}, cells cut short by the pool {short}")


def _fam(job):
    import pysam
    sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', x) for x in ("pan_graph", "copies_truth")]
    import psv_colors as P, fixed_sites as FS
    f, genes, loci, genome, bam, d = job
    os.makedirs(d, exist_ok=True)
    ex = P.write_loci(pysam.FastaFile(genome), loci, genes, d + "/loci.fa")
    if len(ex) < 2: return f, [], 0
    seen = set()
    with pysam.AlignmentFile(bam) as b, open(d + "/reads.fa", "w") as w:
        for g in ex:
            c, _, m = loci[g]
            for r in b.fetch(c, m[0][0], m[-1][1]):
                if not (r.is_secondary or r.is_supplementary) and r.query_name not in seen and r.query_sequence:
                    seen.add(r.query_name); w.write(f">{r.query_name}\n{r.query_sequence}\n")
    try:
        g = P.build(d + "/loci.fa", d, "2"); gaf = P.align(g, d + "/reads.fa", d + "/reads.gaf", "2")
        seq, paths = P.gfa(g); fixed = FS.fixed_of(P.site_colors(seq, paths, None, snarls=P.ultrabubbles(g)), 1)[0]
    except Exception as e:            # a family whose graph does not build gets no calls; it is counted
        return f, [], -1
    calls = [(q, FS.call(cols, fixed)[0]) for q, cols in P.read_alleles(gaf, fixed).items()]
    return f, [(q, p) for q, p in calls if p is not None], len(seen)


def famcalls(a):
    """GTF GENOME.fa COPIES.tsv POOL.bam OUT_DIR [--threads N] -> OUT_DIR/calls.tsv (read, copy, family): reads of a family's
    loci on the family's graph, called by the fixed bubbles (psv_colors, row 2133's rule)"""
    import multiprocessing
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', "pan_graph")); import psv_colors as P
    th = int(a[a.index("--threads") + 1]) if "--threads" in a else 4
    loci = P.flat_loci(a[0]); fam = collections.defaultdict(list)
    lines = open(a[2]).read().splitlines(); h = lines[0].split("\t")
    for l in lines[1:]:
        g = l.split("\t")[h.index("gene_id")]
        if g not in fam[l.split("\t")[h.index("family_id")]]: fam[l.split("\t")[h.index("family_id")]].append(g)
    jobs = [(f, gs, {g: loci[g] for g in gs if g in loci}, a[1], a[3], f"{a[4]}/{f}") for f, gs in fam.items() if len(gs) >= 2]
    n = reads = bad = 0
    with multiprocessing.Pool(max(1, th // 2)) as pool, open(a[4] + "/calls.tsv.tmp", "w") as w:
        for f, calls, k in pool.imap_unordered(_fam, jobs):
            bad += k < 0; reads += max(k, 0); n += len(calls)
            for q, p in calls: w.write(f"{q}\t{p}\t{f}\n")
    os.replace(a[4] + "/calls.tsv.tmp", a[4] + "/calls.tsv")
    print(f"famcalls: {len(jobs)} families ({bad} without a graph), {reads} reads, {n} called")


def copytable(a):
    """calls CALLS.tsv OUT.tsv LIB=NAMES ...   |   counts COUNTS.tsv COPIES.tsv OUT.tsv      unit = copy, group = family"""
    if a[0] == "calls":
        lib = {r: x.split("=")[0] for x in a[3:] for r in open(x.split("=")[1]).read().split()}; names = [x.split("=")[0] for x in a[3:]]
        U = collections.defaultdict(lambda: [0] * len(names)); right = tot = 0
        for l in open(a[1]):
            q, p, f = l.rstrip("\n").split("\t")
            if q in lib: U[p, f][names.index(lib[q])] += 1; tot += 1; right += q.split("|")[1] == p     # the truth, from the planted read's name
        print(f"copytable: {tot} of {len(lib)} library reads called ({tot / len(lib):.3f}), right by the read's name {right / max(tot, 1):.4f}")
    else:
        lines = open(a[2]).read().splitlines(); h = lines[0].split("\t")
        fam = {l.split("\t")[h.index("gene_id")]: l.split("\t")[h.index("family_id")] for l in lines[1:]}
        lines = open(a[1]).read().splitlines(); names = lines[0].split("\t")[2:]; U = collections.defaultdict(lambda: [0.0] * len(names))
        for l in lines[1:]:
            f = l.split("\t")
            if f[1] in fam:
                for i, v in enumerate(f[2:]): U[f[1], fam[f[1]]][i] += float(v)
    with open(a[-1] if a[0] == "counts" else a[2], "w") as w:
        w.write("transcript_id\tgene_id\t" + "\t".join(names) + "\n")
        for (u, g), v in sorted(U.items(), key=lambda kv: (kv[0][1], kv[0][0])): w.write(f"{u}\t{g}\t" + "\t".join(f"{x:g}" for x in v) + "\n")


ONE_INDIVIDUAL = 0.80


def haptable(a):
    """OUT.tsv [--gtf GTF] NAME=PREFIX ...   (row 2343) PREFIX.hap.{sites,usage,genes,junctions}.tsv of `hap_phase.py report --extra`,
    one per library. A gene's haplotypes are matched to the first library's by the alleles at shared phased sites
    (hap_compare.match); a gene without two haplotypes or without a match in every library is left out. Per intron and
    haplotype two units: reads using it, spanning reads that do not. Group = GENE|chrom|start|end|hH (GENE = the GTF's gene
    of the intron with --gtf). Writes OUT.tsv.flips.tsv (gene, library, swapped).
    Haplotypes of different individuals are different sequences: use it for libraries of ONE individual."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', "copies_families")); import hap_compare as H
    I = sites(gtf_tx(a[a.index("--gtf") + 1]))[0] if "--gtf" in a else {}
    libs = [x.split("=") for x in a[1:] if "=" in x]; names = [n for n, _ in libs]; L = {n: H.load(p) for n, p in libs}
    two = set.intersection(*(L[n][1] for n in names)); flips = {}; low = []
    for n in names[1:]:                                          # row 2350: do the libraries look like one individual?
        st = [H.match(L[names[0]][0][g], L[n][0][g]) for g in L[names[0]][1] & L[n][1]]
        m = [x for x in st if x[0] in ("same", "swapped")]; sh = len(m) / max(len(st), 1)
        print(f"haptable: {n} against {names[0]}: {len(m)} of {len(st)} genes phased in both share a phased site = {sh:.3f} (on one site only {sum(x[1] == 1 for x in m)})")
        if st and sh < ONE_INDIVIDUAL: low.append(f"{n} ({sh:.2f})")
    if os.path.exists(a[0] + ".warning"): os.remove(a[0] + ".warning")
    if low:
        msg = (f"WARNING: {', '.join(low)} share(s) a phased site with {names[0]} in fewer than {ONE_INDIVIDUAL} of the genes both phase. Libraries of one individual "
               "reach 0.92 or more (register rows 2343, 2350). Haplotypes of different people cannot be matched: do not read this table per haplotype.")
        print(msg); open(a[0] + ".warning", "w").write(msg + "\n")
    for g in sorted(two):
        fl = {names[0]: False}
        for n in names[1:]:
            st = H.match(L[names[0]][0][g], L[n][0][g])[0]
            if st not in ("same", "swapped"): break
            fl[n] = st == "swapped"
        else: flips[g] = fl
    keys = sorted({k for n in names for k in L[n][2] if k[0] in flips}); nu = 0
    with open(a[0], "w") as w, open(a[0] + ".flips.tsv", "w") as fw:
        w.write("transcript_id\tgene_id\t" + "\t".join(names) + "\n")
        for g, fl in flips.items():
            for n in names: fw.write(f"{g}\t{n}\t{int(fl[n])}\n")
        for k in keys:
            g, c, s, e = k; gene = I.get((c, s - 1, e + 1), g)
            for h in (0, 1):
                v = [L[n][2].get(k, (0,) * 6) for n in names]; hh = [h ^ flips[g][n] for n in names]
                used = [x[2 + 2 * i] for x, i in zip(v, hh)]; rest = [x[3 + 2 * i] - x[2 + 2 * i] for x, i in zip(v, hh)]
                for tag, row in (("used", used), ("rest", rest)): w.write(f"{c}:{s}-{e}:h{h}:{tag}\t{gene}|{c}|{s}|{e}|h{h}\t" + "\t".join(map(str, row)) + "\n"); nu += 1
    print(f"haptable: genes with two haplotypes in every library {len(two)}, matched in every library {len(flips)}, units {nu}")


def crossg(a):
    """SPECIES.tsv ORTH_DIR OUT_DIR TAG=PREFIX ...   (row 2344) route G for every ordered pair of species: a junction of A's
    usage table (>= 10 spanning reads) inside a graph locus, carried to B on the graph (exactly one intron), scored when that
    intron (within 3 bases, as hap_compare.lifted) is in B's usage table. Writes OUT_DIR/G.A.B.tsv in the columns of
    hap_compare.py crossuse and OUT_DIR/sub.A.usage.tsv (A's junctions inside graph loci, the input of the windows)."""
    import glob
    sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', x) for x in ("pan_graph", "copies_families")]
    import splice_depth as S, hap_compare as H
    pre = dict(x.split("=") for x in a[3:]); U = {t: H.load(p)[2] for t, p in pre.items()}; os.makedirs(a[2], exist_ok=True)
    byc = {t: {(k[1], k[2], k[3]): k for k in U[t]} for t in U}
    def near(t, c, s, e):
        return next((byc[t][c, s + i, e + j] for i in (0, -1, 1, -2, 2, -3, 3) for j in (0, -1, 1, -2, 2, -3, 3) if (c, s + i, e + j) in byc[t]), None)
    R = {x[0]: S.reads_of(x[3]) for x in S.species(a[0])}
    par = lambda w: (w.split(":")[0], int(w.split(":")[1].split("-")[0]), int(w.split(":")[1].split("-")[1]))
    G = collections.defaultdict(list); sub = collections.defaultdict(dict); n = collections.Counter()
    for d in sorted(glob.glob(a[1] + "/*/spliced.gfa")):
        D = S.Depth(os.path.dirname(d), R)
        for A in pre:
            if A not in D.G.copies or A not in D.frame: continue
            for k, i in D.at[A].items():
                ka = byc[A].get(par(D.where(A, i))); n[A, "junctions of the graph's transcripts"] += 1
                if ka is None or U[A][ka][1] < 10: continue
                sub[A][ka] = U[A][ka]; n[A, "in the usage table with >= 10 spanning reads"] += 1
                for B in pre:
                    if B == A or B not in D.G.copies or B not in D.frame: continue
                    c = D.carried(k, B)
                    if not c: n[A, B, "not carried"] += 1; continue
                    kb = near(B, *par(D.where(B, c[0])))
                    if kb is None: n[A, B, "carried, not in B's usage table"] += 1; continue
                    G[A, B].append((*ka, *kb[1:], *U[A][ka][:2], *U[B][kb][:2])); n[A, B, "scored"] += 1
    for A in pre:
        with open(f"{a[2]}/sub.{A}.usage.tsv", "w") as w:
            w.write("gene\tchrom\tintron_start\tintron_end\tused\tspanning\tused0\tspanning0\tused1\tspanning1\n")
            for k, v in sorted(sub[A].items()): w.write("\t".join(map(str, (*k, *v))) + "\n")
    for (A, B), rows in G.items():
        with open(f"{a[2]}/G.{A}.{B}.tsv", "w") as w:
            w.write("gene\tchrom\tintron_start\tintron_end\tother_chrom\tother_intron_start\tother_intron_end\tused\tspanning\tother_used\tother_spanning\n")
            for r in sorted(set(rows)): w.write("\t".join(map(str, r)) + "\n")
    for k, v in sorted(n.items(), key=str): print(*k, v)


def crossagree(a):
    """OUT_DIR TAG ...: route G (G.A.B.tsv) against route L (L.A.B.tsv of hap_compare.py crossuse) over every ordered pair"""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', "copies_families")); import hap_compare as H
    def load(p):
        if not os.path.exists(p): return {}
        return {tuple(f[:4]): (tuple(f[4:7]), tuple(map(int, f[7:11]))) for f in (l.rstrip("\n").split("\t") for l in open(p).read().splitlines()[1:])}
    tot = collections.Counter(); print("pair\tG_only\tL_only\tboth\tsame_intron\tcalls_G\tcalls_L\tcalls_both")
    for A in a[1:]:
        for B in a[1:]:
            if A == B: continue
            g, l = load(f"{a[0]}/G.{A}.{B}.tsv"), load(f"{a[0]}/L.{A}.{B}.tsv"); both = sorted(set(g) & set(l))
            same = sum(g[k][0] == l[k][0] for k in both)
            cg = {k for k, *_ in H.differential([(k, *g[k][1]) for k in both])[0]}; cl = {k for k, *_ in H.differential([(k, *l[k][1]) for k in both])[0]}
            row = (len(set(g) - set(l)), len(set(l) - set(g)), len(both), same, len(cg), len(cl), len(cg & cl)); print(f"{A}>{B}", *row, sep="\t")
            tot.update(dict(zip("G_only L_only both same cg cl cb".split(), row))); tot["union"] += len(cg | cl)
    sc = tot["G_only"] + tot["L_only"] + tot["both"]
    print(f"all pairs: scored by G only {tot['G_only']} ({tot['G_only'] / max(sc, 1):.3f}), by L only {tot['L_only']} ({tot['L_only'] / max(sc, 1):.3f}), by both {tot['both']}")
    print(f"X1 same intron of B: {tot['same']} of {tot['both']} = {tot['same'] / max(tot['both'], 1):.4f}")
    print(f"X2 differential by both routes / by either: {tot['cb']} of {tot['union']} = {tot['cb'] / max(tot['union'], 1):.4f} (G {tot['cg']}, L {tot['cl']})")


def sharecmp(a):
    """IDEAL.tsv NAME=TABLE.tsv ...: mean |share of the group - true share| over the true units, reads counted / true reads"""
    def load(p):
        lines = open(p).read().splitlines(); return {tuple(l.split("\t")[:2]): [float(x) for x in l.split("\t")[2:]] for l in lines[1:]}
    I = load(a[0]); gt = collections.defaultdict(lambda: [0.0] * 6)
    for (u, g), v in I.items(): gt[g] = [x + y for x, y in zip(gt[g], v)]
    for m in a[1:]:
        T = load(m.split("=")[1]); ge = collections.defaultdict(lambda: [0.0] * 6)
        for (u, g), v in T.items(): ge[g] = [x + y for x, y in zip(ge[g], v)]
        err = [abs(T.get(k, [0] * 6)[j] / ge[k[1]][j] - v[j] / gt[k[1]][j]) for k, v in I.items() for j in range(6) if gt[k[1]][j] and ge[k[1]][j]]
        print(f"    {m.split('=')[0]}: share error {sum(err) / len(err):.4f}, reads counted {sum(map(sum, T.values())) / sum(map(sum, I.values())):.3f}")


def score(a):
    rows = [l.split("\t") for l in open(a[0]).read().splitlines()[1:]]
    tx = gtf_tx(a[1]); cls = {r[0]: r[1] for r in rows}; side = {}
    for g, _, t1, t2, *_ in rows:
        i1, i2 = (set(introns_of(tx[t][2])) if t in tx else {t} for t in (t1, t2))
        side[g] = "two-sided" if i1 - i2 and i2 - i1 else "one-sided"
    sw = [g for g in cls if cls[g] != "null"]
    print(f"truth: {len(sw)} switched genes ({sum(side[g] == 'one-sided' for g in sw)} one-sided), {len(cls) - len(sw)} null")
    for m in a[2:]:
        name, path = m.split("="); col = None
        if ":" in path: path, col = path.rsplit(":", 1)
        lines = open(path).read().splitlines(); h = lines[0].split("\t"); called, tested = set(), set()
        if col in ("fallback", "auto"):                          # rows 2342 / 2349: rule F, rule A of usage_test
            sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', 'dtu')); import usage_test
            cur, warn, f_, _ = usage_test.decide(h, [l.split("\t") for l in lines[1:]])
            if col == "auto": f_, warn = usage_test.decide_auto(h, [l.split("\t") for l in lines[1:]])
            called = {r[1].split("|")[0] for r in f_}; name += (" [plain]" if col == "auto" else " [warning]") if warn else ""; col = "regular_FDR"; lines = lines[:1] + [l for l in lines[1:] if 0]
            tested = {l.split("\t")[1].split("|")[0] for l in open(path).read().splitlines()[1:]}
        for l in lines[1:]:
            f = l.split("\t"); g = f[1].split("|")[0]; tested.add(g)
            q = f[h.index(col)] if col else f[h.index("empirical_FDR")] if "empirical_FDR" in h and f[h.index("empirical_FDR")] != "nan" else f[h.index("regular_FDR")]
            if q not in ("nan", "NA") and float(q) <= FDR and abs(float(f[h.index("usage_diff")])) >= MIN_DIFF: called.add(g)
        rec = lambda S: f"{len([g for g in S if g in called])}/{len(S)}"
        false = [g for g in called if cls.get(g, "null") == "null"]
        print(f"    {name}: recall {len([g for g in sw if g in called]) / len(sw):.3f}, false share {len(false) / max(len(called), 1):.3f} ({len(false)} of {len(called)}), "
              + "".join(f"{c} {rec([g for g in sw if cls[g] == c])}, " for c in sorted(set(cls.values()) - {"null"})) +
              f"two-sided {rec([g for g in sw if side[g] == 'two-sided'])}, one-sided {rec([g for g in sw if side[g] == 'one-sided'])}, "
              f"switched genes with a tested unit {len([g for g in sw if g in tested])}")


def check(a):
    """C0: the boundaries and junction edges of the real graph of single loci = the script's sites and introns"""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'bench', "pan_graph"))
    import gene_graph, pysam
    tx = gtf_tx(a[0]); fa = pysam.FastaFile(a[1]); ok = 0
    for g in a[3].split(","):
        T = {t: v for t, v in tx.items() if v[1] == g}; c = next(iter(T.values()))[0]
        s0 = min(v[2][0][0] for v in T.values()) - 101; e0 = max(v[2][-1][1] for v in T.values()) + 100
        loc = {t: [(s - 1 - s0, e - s0) for s, e in v[2]] for t, v in T.items()}
        d = f"{a[2]}/{g}"; gene_graph.build(d, {"locus": (fa.fetch(c, s0, e0).upper(), loc)})
        P, ln = {}, {}
        for l in open(d + "/spliced.gfa"):
            f = l.rstrip("\n").split("\t")
            if f[0] == "S": ln[f[1]] = len(f[2])
            if f[0] == "P": P[f[1]] = f[2].split(",")
        ends, p = set(), 0
        for n in P["locus"]: p += ln[n[:-1]]; ends.add(p)
        ref = set(zip(P["locus"], P["locus"][1:]))
        jx = {e for n, st in P.items() if n != "locus" for e in zip(st, st[1:])} - ref
        want = {x for ex in loc.values() for (s1, e1), (s2, e2) in zip(ex, ex[1:]) for x in (e1, s2)}
        ni = len({i for ex in loc.values() for i in introns_of(ex)})
        good = want <= ends and len(jx) == ni; ok += good
        print(f"check {g}: {len(T)} transcripts, boundaries {len(want)} (in the graph {len(want & ends)}), introns {ni}, junction edges of the graph {len(jx)}: {'same' if good else 'DIFFERENT'}")
    print(f"check: {ok} of {len(a[3].split(','))} loci the same")


def selftest():
    I = {("c", 100, 201): "g", ("c", 100, 301): "g"}; L, R = [100], [201, 301]
    # a read with the first intron: blocks 50-100, 201-260
    assert read_edges(49, [(0, 51), (3, 100), (0, 60)], I, "c", L, R) == [("J", 100, 201)]
    # a read that runs through all three boundaries in one block 50-314 (a deletion does not break the block)
    assert set(read_edges(49, [(0, 60), (2, 5), (0, 200)], I, "c", L, R)) == {("L", 100), ("R", 201), ("R", 301)}
    # the same read ending at 305: fewer than 10 bases past 301, so no continuation there
    assert set(read_edges(49, [(0, 60), (2, 5), (0, 191)], I, "c", L, R)) == {("L", 100), ("R", 201)}
    U = units(I, [{("c", "J", "100", "201"): 7, ("c", "L", "100", ""): 3}], True)
    assert U["c:L:100:201", "g|c|L|100"] == [7] and U["c:L:100:cont", "g|c|L|100"] == [3] and U["c:R:201:100", "g|c|R|201"] == [7]
    assert len(units(I, [{("c", "J", "100", "201"): 7, ("c", "L", "100", ""): 3}], False)) == 2
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1] == "--selftest": selftest()
    else: {"count": count, "table": table, "presence": presence, "sim": sim, "score": score, "check": check, "famcalls": famcalls, "copytable": copytable, "sharecmp": sharecmp, "haptable": haptable, "crossg": crossg, "crossagree": crossagree}[sys.argv[1]](sys.argv[2:])
