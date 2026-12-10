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
    graph_usage.py sim POOL.truth.tsv OUT_DIR SEED     six libraries with planted switches (the PREREG's numbers)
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


def count_chrom(job):
    import pysam
    bam, chrom, I, L, R = job
    c = collections.Counter()
    with pysam.AlignmentFile(bam) as b:
        if chrom not in b.references: return chrom, c
        for r in b.fetch(chrom):
            if not (r.is_secondary or r.is_supplementary or r.is_unmapped):
                c.update(read_edges(r.reference_start, r.cigartuples, I, chrom, L, R))
    return chrom, c


def count(a):
    import multiprocessing
    th = int(a[a.index("--threads") + 1]) if "--threads" in a else 4
    I, L, R = sites(gtf_tx(a[0]))
    jobs = [(a[1], c, {k for k in I if k[0] == c}, L[c], R.get(c, [])) for c in sorted(L)]
    with multiprocessing.Pool(th) as pool, open(a[2] + ".tmp", "w") as f:
        n = 0
        for chrom, c in pool.imap(count_chrom, jobs):
            for e, v in sorted(c.items()):
                f.write(f"{chrom}\t" + "\t".join(map(str, e + ("",) * (3 - len(e)))) + f"\t{v}\n"); n += v
    os.replace(a[2] + ".tmp", a[2])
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
    import numpy as np
    seed = int(a[2]); rng = np.random.default_rng(seed); os.makedirs(a[1], exist_ok=True)
    pool = collections.defaultdict(lambda: collections.defaultdict(list))
    for l in open(a[0]).read().splitlines()[1:]:
        r, g, t = l.split("\t"); pool[g][t].append(r)
    genes = sorted(pool, key=lambda g: hashlib.md5((a[2] + g).encode()).hexdigest())
    libs = ["A1", "A2", "A3", "B1", "B2", "B3"]; out = {s: [] for s in libs}; short = 0
    with open(a[1] + "/truth.genes.tsv", "w") as f:
        f.write("gene\tclass\tiso1\tiso2\t" + "\t".join(libs) + "\n")
        for i, g in enumerate(genes):
            (t1, r1), (t2, r2) = sorted(pool[g].items(), key=lambda kv: -len(kv[1]))[:2]
            r1, r2 = list(rng.permutation(r1)), list(rng.permutation(r2))
            cls = "strong" if i < 150 else "weak" if i < 300 else "null"; cell = []
            for s in libs:
                m = 2 / 3 if s[0] == "A" or cls == "null" else 1 / 3 if cls == "strong" else 1 / 2
                n = rng.poisson(60 * 2 ** rng.uniform(-1, 1)); k = rng.binomial(n, rng.beta(m * 30, (1 - m) * 30))
                k1, k2 = min(k, len(r1)), min(n - k, len(r2)); short += (k1 < k) + (k2 < n - k)
                out[s] += [r1.pop() for _ in range(k1)] + [r2.pop() for _ in range(k2)]; cell.append(f"{k1}:{k2}")
            f.write(f"{g}\t{cls}\t{t1}\t{t2}\t" + "\t".join(cell) + "\n")
    for s in libs: open(f"{a[1]}/{s}.names", "w").write("\n".join(out[s]) + "\n")
    print(f"sim: {len(genes)} genes, reads per library {[len(out[s]) for s in libs]}, cells cut short by the pool {short}")


def score(a):
    rows = [l.split("\t") for l in open(a[0]).read().splitlines()[1:]]
    tx = gtf_tx(a[1]); cls = {r[0]: r[1] for r in rows}; side = {}
    for g, _, t1, t2, *_ in rows:
        i1, i2 = set(introns_of(tx[t1][2])), set(introns_of(tx[t2][2]))
        side[g] = "two-sided" if i1 - i2 and i2 - i1 else "one-sided"
    sw = [g for g in cls if cls[g] != "null"]
    print(f"truth: {len(sw)} switched genes ({sum(side[g] == 'one-sided' for g in sw)} one-sided), {len(cls) - len(sw)} null")
    for m in a[2:]:
        name, path = m.split("="); col = None
        if ":" in path: path, col = path.rsplit(":", 1)
        lines = open(path).read().splitlines(); h = lines[0].split("\t"); called, tested = set(), set()
        for l in lines[1:]:
            f = l.split("\t"); g = f[1].split("|")[0]; tested.add(g)
            q = f[h.index(col)] if col else f[h.index("empirical_FDR")] if "empirical_FDR" in h and f[h.index("empirical_FDR")] != "nan" else f[h.index("regular_FDR")]
            if q not in ("nan", "NA") and float(q) <= FDR and abs(float(f[h.index("usage_diff")])) >= MIN_DIFF: called.add(g)
        rec = lambda S: f"{len([g for g in S if g in called])}/{len(S)}"
        false = [g for g in called if cls.get(g, "null") == "null"]
        print(f"    {name}: recall {len([g for g in sw if g in called]) / len(sw):.3f}, false share {len(false) / max(len(called), 1):.3f} ({len(false)} of {len(called)}), "
              f"strong {rec([g for g in sw if cls[g] == 'strong'])}, weak {rec([g for g in sw if cls[g] == 'weak'])}, "
              f"two-sided {rec([g for g in sw if side[g] == 'two-sided'])}, one-sided {rec([g for g in sw if side[g] == 'one-sided'])}, "
              f"switched genes with a tested unit {len([g for g in sw if g in tested])}")


def check(a):
    """C0: the boundaries and junction edges of the real graph of single loci = the script's sites and introns"""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "pan_graph"))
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
    else: {"count": count, "table": table, "presence": presence, "sim": sim, "score": score, "check": check}[sys.argv[1]](sys.argv[2:])
